// SPDX-License-Identifier: MIT
#pragma once
#include "bit_coloring.hpp"
#include "order.hpp"

namespace GanakInt::labels::decoder {
// Disjoint positive row clauses and pairwise negative exclusions. Infer
// polarity by equality within each clause. A repeated occurrence cannot
// belong to a row. In ambiguous components guess, then verify every clause.
template <class Rows> struct Reader {
    const unsigned n;
    const Rows &input;
    circuit::Budget &budget;
    std::vector<uint8_t> positive;
    List owner;
    unsigned m = 0, q = 0;

    void orient() {
        budget.charge(6 * n);
        circuit::DisjointSets d(2 * n + 2);
        List freq(2 * n);
        unsigned covers = 0;
        auto link = [&](unsigned a, unsigned b) {
            d.join(a, b);
            d.join(a ^ 1, b ^ 1);
        };
        for (const auto &c : input) {
            check(c.size() && c.size() <= 1024);
            budget.charge(1 + c.size());
            unsigned first = index(c[0], n);
            if (c.size() != 2) {
                check(++covers <= 1024);
                link(first, 2 * n);
            }
            for (auto x : c) {
                unsigned v = index(x, n);
                if (v != first) link(first, v);
                if (++freq[v] == 2) link(v, 2 * n + 1);
            }
            check(d.find(2 * n) != d.find(2 * n + 1));
        }
        check(covers);
        positive.resize(2 * n);
        for (unsigned i = 0; i < 2 * n; ++i) {
            check(d.find(i) != d.find(i ^ 1));
            if (freq[i] && d.find(i) != d.find(2 * n) && d.find(i) != d.find(2 * n + 1)) link(i, 2 * n + 1);
        }
        for (unsigned i = 0; i < 2 * n; ++i) positive[i] = d.find(i) == d.find(2 * n);
        owner.assign(n, n);
        budget.charge(input.size() + n);
        for (const auto &c : input)
            if (positive[index(c[0], n)]) {
                check(m < 1024);
                for (auto x : c) {
                    unsigned v = index(x, n) / 2;
                    check(owner[v] == n);
                    owner[v] = m;
                }
                ++m;
            }
        check(m && n % m == 0);
        q = n / m;
        check(q >= 2 && q <= 1024);
    }

    template <class F> void conflicts(F emit) {
        budget.charge(input.size() * 2);
        for (const auto &c : input) {
            unsigned a = index(c[0], n);
            if (positive[a]) continue;
            check(c.size() == 2);
            unsigned b = index(c[1], n);
            check(!positive[b] && a / 2 != b / 2);
            emit(a / 2, b / 2);
        }
    }

    // Sole acceptance path. A signed bijection gives one bit per possible
    // exclusion. Deduplicate binary clauses before testing completeness.
    Problem verify(const List &cell) {
        budget.charge(4 * n + m * m);
        Problem p{q, std::vector<List>(m), std::vector(m, std::vector<uint8_t>(q)), std::vector<uint8_t>(m)};
        List row(m, m);
        std::vector<bool> used(n), assigned(m);
        for (unsigned v = 0; v < n; ++v) {
            auto k = cell[v];
            check(k < n && !used[k]);
            used[k] = true;
            if (owner[v] == n) continue;
            auto &target = row[owner[v]];
            if (target == m) {
                target = k / q;
                check(!assigned[target]);
                assigned[target] = true;
            }
            check(target == k / q);
            p.eligible[target][k % q] = 1;
        }
        // At most 2*n*1024 bits (64 MiB with the input cap).
        budget.charge(uint64_t(n) * (m + q) / 64);
        std::vector<bool> seen(size_t(n) * (m + q));
        List edge(m * m), within(m);
        conflicts([&](unsigned x, unsigned y) {
            unsigned a = cell[x], b = cell[y];
            if (a > b) std::swap(a, b);
            bool same = a / q == b / q;
            check(same || a % q == b % q);
            auto k = size_t(a) * (m + q) + (same ? m + b % q : b / q);
            if (!seen[k]) {
                seen[k] = true;
                ++(same ? within[a / q] : edge[a / q * m + b / q]);
            }
        });
        for (unsigned i = 0; i < m; ++i) {
            if (within[i]) {
                check(within[i] == q * (q - 1) / 2);
                p.tight[i] = true;
            }
            for (unsigned j = i + 1; j < m; ++j)
                if (edge[i * m + j]) {
                    check(edge[i * m + j] == q);
                    p.neighbors[i].push_back(j);
                    p.neighbors[j].push_back(i);
                }
        }
        return p;
    }

    // Infer renamings from connected label copies. The fullest copy
    // supplies row names. Match missing names by degree and adjacency to
    // already named vertices. Greedy ambiguity may cost a recognition,
    // never a certificate. Fully named components can reorder their
    // labels independently, even on disconnected graphs.
    List align() {
        circuit::DisjointSets copies(n);
        List degree(n);
        auto internal = [&](unsigned x, unsigned y) { return owner[x] != n && owner[x] == owner[y]; };
        conflicts([&](unsigned x, unsigned y) {
            if (internal(x, y)) return;
            copies.join(x, y);
            ++degree[x];
            ++degree[y];
        });
        budget.charge(8 * n);
        List cell(n, n), offset(n), filled(n), next(m);
        unsigned ref = n;
        std::vector<List> members(n);
        for (unsigned v = 0; v < n; ++v) {
            unsigned a = copies.find(v);
            check(members[a].size() < m);
            offset[v] = members[a].size();
            members[a].push_back(v);
            filled[a] += owner[v] != n;
            if (ref == n || filled[a] > filled[ref]) ref = a;
        }
        if (std::find(owner.begin(), owner.end(), n) == owner.end()) {
            for (const auto &part : members)
                if (!part.empty()) {
                    unsigned label = next[owner[part.front()]];
                    check(label < q);
                    for (auto v : part) {
                        check(next[owner[v]]++ == label);
                        cell[v] = owner[v] * q + label;
                    }
                }
            return cell;
        }
        check(filled[ref] == m);
        budget.charge(uint64_t(n) * m / 64);
        std::vector<bool> adj(size_t(n) * m);
        conflicts([&](unsigned x, unsigned y) {
            if (internal(x, y)) return;
            adj[size_t(x) * m + offset[y]] = true;
            adj[size_t(y) * m + offset[x]] = true;
        });
        auto linked = [&](unsigned a, unsigned b) { return adj[size_t(a) * m + offset[b]]; };
        List base(m, n);
        for (unsigned v : members[ref]) {
            check(base[owner[v]] == n);
            base[owner[v]] = v;
        }
        unsigned label = 0;
        for (const auto &part : members)
            if (!part.empty()) {
                check(part.size() == m && label < q);
                List bound(m, n);
                for (unsigned v : part)
                    if (owner[v] != n) {
                        check(bound[owner[v]] == n);
                        bound[owner[v]] = v;
                    }
                for (unsigned v : part)
                    if (owner[v] == n) {
                        budget.charge(m);
                        auto match = [&](unsigned i) {
                            if (bound[i] != n || degree[base[i]] != degree[v]) return false;
                            budget.charge(m);
                            for (unsigned j = 0; j < m; ++j)
                                if (bound[j] != n && linked(v, bound[j]) != linked(base[i], base[j]))
                                    return false;
                            return true;
                        };
                        unsigned i = 0;
                        while (i < m && !match(i)) ++i;
                        check(i < m);
                        bound[i] = v;
                    }
                for (unsigned i = 0; i < m; ++i) cell[bound[i]] = i * q + label;
                ++label;
            }
        return cell;
    }

    Problem run() {
        check(n && n <= 262144 && input.size() <= 64000000);
        orient();
        List cell(n);
        std::iota(cell.begin(), cell.end(), 0u);
        try {
            return verify(cell);
        } catch (const Miss &) {
        }
        for (unsigned v = 0; v < n; ++v) cell[v] = (v % m) * q + v / m;
        try {
            return verify(cell);
        } catch (const Miss &) {
        }
        return verify(align());
    }
};
} // namespace GanakInt::labels::decoder

namespace GanakInt::labels {
template <class Rows> std::optional<Problem> decode(unsigned n, const Rows &rows, circuit::Budget &budget) {
    try {
        return decoder::Reader<Rows>{n, rows, budget, {}, {}}.run();
    } catch (const decoder::Miss &) {
        return {};
    }
}

template <class Rows>
std::optional<mpz_class> count_raw(unsigned n, const Rows &rows, circuit::Budget &budget,
                                   std::string &detail) {
    detail = "no verified label decomposition";
    if (auto z = binary::count(n, rows, budget, detail)) return z;
    if (auto z = order::count(n, rows, budget, detail)) return z;
    auto p = decode(n, rows, budget);
    if (!p) return {};
    return count_decoded(*p, budget, detail);
}
} // namespace GanakInt::labels
