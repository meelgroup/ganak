// SPDX-License-Identifier: MIT
#pragma once

#include "problem.hpp"

#include <array>
#include <map>
#include <functional>

namespace GanakInt::relations::detail {

// Look for two transverse partitions into q-cliques. Each clique exhausts
// the labels and every row is therefore a permutation. A group of d rows
// is represented by a regular bipartite graph between columns and labels.
// Store a graph as one mask per column (or as its transpose).
struct Transfer {
    static constexpr unsigned limit = 9;
    using Matrix = std::array<unsigned, limit>;
    struct Group {
        unsigned d = 0;
        Matrix conflict{};
    };
    const Problem& p;
    Work& w;
    const unsigned q, all;
    std::array<Group, 3> groups{};
    Lists lines;
    std::vector<Matrix> symmetries;
    std::map<Matrix, uint64_t> decompositions;
    std::array<unsigned, limit+1> factorial{1};

    Transfer(const Problem& problem, Work& work)
        : p(problem), w(work), q(p.q), all(unsigned(full(q))) {
        require(q >= 3 && q <= limit && p.m == q*q);
        for (unsigned i = 1; i <= q; ++i) factorial[i] = i*factorial[i-1];
    }

    bool layout(const Lists& horizontal, const Lists& vertical) {
        w.pay(q*q*q*q);
        Matrix cells[limit]{}, links[limit][limit]{};
        List col(p.m);
        for (unsigned j = 0; j < q; ++j) for (auto x : vertical[j]) col[x] = j;
        for (unsigned i = 0; i < q; ++i) for (auto x : horizontal[i]) cells[i][col[x]] = x;
        // Every remaining conflict between rows in the same group must
        // come from the group's shared undirected graph on columns.
        for (unsigned i = 0; i < q; ++i) for (unsigned j = 0; j < i; ++j)
            for (unsigned a = 0; a < q; ++a) for (unsigned b = 0; b < a; ++b) {
                bool ab = p.edges[cells[i][a]][cells[j][b]];
                if (ab != bool(p.edges[cells[i][b]][cells[j][a]])) return false;
                if (ab) {
                    links[i][j][a] |= 1u<<b;
                    links[i][j][b] |= 1u<<a;
                    links[j][i] = links[i][j];
                }
            }
        groups = {};
        unsigned count = 0, singles = 0, done = 0;
        for (unsigned i = 0; i < q; ++i) if (!(done & (1u<<i))) {
            List component{i};
            for (size_t u = 0; u < component.size(); ++u) {
                for (unsigned j = 0; j < q; ++j) if (links[component[u]][j] != Matrix{} &&
                    std::find(component.begin(), component.end(), j) == component.end())
                    component.push_back(j);
            }
            if (component.size() == 1) { ++singles; continue; }
            if (component.size() > 4 || count == 3) return false;
            const auto& pattern = links[i][component[1]];
            for (auto j : component) {
                done |= 1u<<j;
                for (auto k : component) if (j != k && links[j][k] != pattern) return false;
            }
            groups[count++] = Group{unsigned(component.size()), pattern};
        }
        // Unrestricted rows can be grouped freely, subject to the same
        // maximum factor degree as the other groups.
        unsigned extra = singles ? (singles+3)/4 : 0;
        if (!count) extra = std::max(2u, extra);
        if (count + extra > 3) return false;
        while (extra) {
            unsigned d = (singles+extra-1)/extra;
            groups[count++].d = d;
            singles -= d;
            --extra;
        }
        std::stable_sort(groups.begin(), groups.end(), [](const auto& a, const auto& b) {
            return a.d > b.d;
        });
        return true;
    }

    // Enumerate cliques and partitions with exact incidence verification.
    void axes() {
        List active, candidates(p.m);
        std::iota(candidates.begin(), candidates.end(), 0u);
        auto cliques = [&](auto&& self, const List& todo) -> void {
            w.pay(1 + todo.size()*todo.size());
            if (active.size() == q) {
                require(lines.size() < 1024);
                lines.push_back(active);
                return;
            }
            for (size_t i = 0; i + q-active.size() <= todo.size(); ++i) {
                List next;
                for (size_t j = i+1; j < todo.size(); ++j)
                    if (p.edges[todo[i]][todo[j]]) next.push_back(todo[j]);
                active.push_back(todo[i]);
                self(self, next);
                active.pop_back();
            }
        };
        cliques(cliques, candidates);
        Lists partitions[2], through(p.m);
        for (unsigned i = 0; i < lines.size(); ++i) for (auto x : lines[i]) through[x].push_back(i);
        List owner[2]{List(p.m), List(p.m)};
        auto visit = [&](auto&& self, unsigned side) -> bool {
            auto& parts = partitions[side];
            if (parts.size() == q) return side ? layout(partitions[0], parts) : self(self, 1);
            w.pay(p.m);
            unsigned pivot = std::find(owner[side].begin(), owner[side].end(), 0u) - owner[side].begin();
            for (auto i : through[pivot]) {
                w.pay(q);
                unsigned cells = 0;
                if (side) for (auto v : lines[i]) cells |= 1u<<owner[0][v];
                if (side && std::popcount(cells) != int(q)) continue;
                if (std::any_of(lines[i].begin(), lines[i].end(), [&](auto v) { return owner[side][v]; }))
                    continue;
                parts.push_back(lines[i]);
                for (auto v : lines[i]) owner[side][v] = parts.size();
                if (self(self, side)) return true;
                for (auto v : lines[i]) owner[side][v] = 0;
                parts.pop_back();
            }
            return false;
        };
        require(visit(visit, 0));
    }

    // All column permutations preserving every group's extra conflicts.
    // Label permutations disappear by sorting the symbol neighborhoods.
    void automorphisms() {
        Matrix perm{};
        auto visit = [&](auto&& self, unsigned i, unsigned avail) -> void {
            w.pay(1 + std::popcount(avail));
            if (!avail) {
                require(symmetries.size() < 50000);
                symmetries.push_back(perm);
                return;
            }
            for (unsigned b = avail; b; b &= b-1) {
                unsigned v = std::countr_zero(b);
                bool ok = true;
                for (const auto& g : groups) for (unsigned j = 0; j < i; ++j)
                    if (((g.conflict[i]>>j) ^ (g.conflict[v]>>perm[j])) & 1u) ok = false;
                if (!ok) continue;
                perm[i] = v;
                self(self, i+1, avail^(1u<<v));
            }
        };
        visit(visit, 0, all);
    }

    Matrix transpose(const Matrix& g) const {
        Matrix h{};
        for (unsigned i = 0; i < q; ++i)
            for (unsigned t = g[i]; t; t &= t-1) h[std::countr_zero(t)] |= 1u<<i;
        return h;
    }

    // Number of ordered decompositions into d perfect matchings. A
    // degree-two graph is a union of alternating cycles with two choices
    // apiece. Larger degrees strip one matching and reuse smaller factors.
    // At most (d!)^q assignments, bounded by 24^9 < 2^42.
    uint64_t plain(const Matrix& g) {
        unsigned d = std::popcount(g[0]);
        for (unsigned j = 1; j < q; ++j) require(unsigned(std::popcount(g[j])) == d);
        if (d <= 1) return 1;
        if (d == 2) {
            unsigned todo = all, ways = 1;
            while (todo) {
                unsigned hit = g[std::countr_zero(todo)];
                require(hit != 0);
                ways *= 2;
                unsigned before;
                do {
                    before = todo;
                    for (auto b = todo; b; b &= b-1) if (auto t = g[std::countr_zero(b)]; t & hit) {
                        hit |= t;
                        todo ^= b&-b;
                    }
                } while (before != todo);
            }
            return ways;
        }
        Matrix key = transpose(g);
        std::sort(key.begin(), key.end(), std::greater<unsigned>());
        auto [it, fresh] = decompositions.emplace(key, 0);
        if (fresh) {
            require(decompositions.size() < 100000);
            Matrix rest{};
            auto remove = [&](auto&& self, unsigned i, unsigned avail) -> void {
                w.pay();
                if (!avail) { it->second += plain(rest); return; }
                for (unsigned t = g[i] & avail; t; t &= t-1) {
                    rest[i] = g[i] ^ (t&-t);
                    self(self, i+1, avail ^ (t&-t));
                }
            };
            remove(remove, 0, all);
        }
        return it->second;
    }

    // Split the complement across the two remaining groups. Saturated
    // symbol degrees forbid further occurrences. Equality follows from
    // the total number of edges. No column or label order is assumed.
    mpz_class complete(const Matrix& first) {
        const auto& b = groups[1];
        const auto& c = groups[2];
        Matrix left{}, right{};
        mpz_class total = 0;
        auto fill = [&](auto&& self, unsigned i, Matrix used) -> void {
            w.pay();
            if (i == q) {
                auto a = plain(left);
                auto z = plain(right);
                total += circuit::integer(a)*circuit::integer(z);
                return;
            }
            unsigned avail = all ^ first[i], ban = b.d ? used[b.d-1] : all, must = 0;
            for (unsigned j = 0; j < i; ++j) {
                if (b.conflict[i] & (1u<<j)) ban |= left[j];
                if (c.conflict[i] & (1u<<j)) must |= right[j];
            }
            unsigned pool = avail & ~ban;
            must &= avail;
            if ((must & ban) || std::popcount(pool) < int(b.d)) return;
            auto split = [&](unsigned s) {
                if ((s & must) != must || std::popcount(s) != int(b.d)) return;
                left[i] = s;
                right[i] = avail ^ s;
                Matrix next = used;
                for (unsigned j = 1; j < b.d; ++j) next[j] |= used[j-1] & s;
                next[0] |= s;
                self(self, i+1, next);
            };
            if (std::popcount(pool) == int(b.d)) { split(pool); return; }
            for (unsigned s = pool; s; s = (s-1)&pool) split(s);
        };
        fill(fill, 0, {});
        return total;
    }

    mpz_class count() {
        axes();
        // On a clique of restricted cells all injections of labels
        // occur equally often under global label permutations.
        List pinned;
        for (unsigned i = 0; i < p.m; ++i) if (p.eligible[i] != all) {
            for (auto j : pinned) require(p.edges[i][j]);
            pinned.push_back(i);
        }
        if (pinned.size() > q) return 0;
        List allowed(all+1);
        allowed[0] = 1;
        for (auto v : pinned) {
            w.pay((all+1)*q);
            List next(all+1);
            for (unsigned state = 0; state <= all; ++state) if (allowed[state])
                for (unsigned t = unsigned(p.eligible[v]) & ~state; t; t &= t-1)
                    next[state | (t&-t)] += allowed[state];
            allowed.swap(next);
        }
        unsigned valid = std::accumulate(allowed.begin(), allowed.end(), 0u);
        if (!valid) return 0;
        // Place mutually constraining columns near each other so that
        // exclusions in the complementary factors propagate immediately.
        Matrix order{};
        unsigned named = 0;
        for (unsigned j = 0; j < q; ++j) {
            unsigned best = 0;
            for (auto t = all ^ named; t; t &= t-1) {
                unsigned v = std::countr_zero(t), score = 1;
                for (auto& g : groups) score += std::popcount(g.conflict[v] & named);
                if (score > best) { best = score; order[j] = v; }
            }
            named |= 1u << order[j];
        }
        for (auto& g : groups) {
            auto original = g.conflict;
            g.conflict = {};
            for (unsigned i = 0; i < q; ++i) for (unsigned j = 0; j < q; ++j)
                if (original[order[i]] & (1u<<order[j])) g.conflict[i] |= 1u<<j;
        }
        automorphisms();
        auto& a = groups[0];
        Lists masks(q);
        for (unsigned bits = 1; bits <= all; ++bits) if (std::popcount(bits) == int(a.d)) {
            bool ok = true;
            for (auto t = bits; t; t &= t-1)
                if (a.conflict[std::countr_zero(t)] & bits) ok = false;
            if (ok) masks[std::countr_zero(bits)].push_back(bits);
        }
        mpz_class total = 0;
        Matrix symbols{}, degrees{};
        auto rename = [](unsigned mask, const Matrix& perm) {
            unsigned image = 0;
            for (auto t = mask; t; t &= t-1) image |= 1u << perm[std::countr_zero(t)];
            return image;
        };
        auto rank = [](unsigned mask) { return std::countr_zero(mask)*512u + mask; };
        auto visit = [&](auto&& self, unsigned i, unsigned saturated, const List& fixed) -> void {
            w.pay();
            if (i == q) {
                // One representative per orbit of the unordered symbol
                // neighborhoods. Count the full stabilizer, including
                // permutations that exchange whole neighborhoods.
                unsigned stabilizer = 0;
                for (const auto& perm : symmetries) {
                    w.pay(q);
                    Matrix moved{};
                    for (unsigned j = 0; j < q; ++j) moved[j] = rank(rename(symbols[j], perm));
                    std::sort(moved.begin(), moved.end(), std::greater<unsigned>());
                    for (unsigned j = 0; j < q; ++j) {
                        auto image = moved[q-1-j], original = rank(symbols[j]);
                        if (image < original) return;
                        if (image > original) break;
                        if (j+1 == q) ++stabilizer;
                    }
                }
                require(stabilizer && symmetries.size() % stabilizer == 0);
                unsigned orbit = symmetries.size() / stabilizer;
                unsigned names = factorial[q], repeat = 1;
                for (unsigned j = 1; j < q; ++j)
                    if (symbols[j] == symbols[j-1]) names /= ++repeat;
                    else repeat = 1;
                auto g = transpose(symbols);
                auto ways = plain(g);
                total += complete(g) * circuit::integer(ways) * names * orbit;
                return;
            }
            // In increasing order of least occupied column, then mask,
            // enumerate every possible symbol histogram exactly once.
            unsigned pivot = std::countr_zero(all ^ saturated);
            w.pay(masks[pivot].size());
            for (auto mask : masks[pivot]) {
                if (mask & saturated) continue;
                if (i && rank(mask) < rank(symbols[i-1])) continue;
                // Any permutation fixing the prefix and making this
                // mask smaller also improves the full sorted histogram.
                List next;
                for (auto j : fixed) {
                    w.pay();
                    auto image = rename(mask, symmetries[j]);
                    if (rank(image) < rank(mask)) { next.clear(); break; }
                    if (image == mask) next.push_back(j);
                }
                if (next.empty()) continue;
                symbols[i] = mask;
                unsigned fullcols = saturated;
                for (auto t = mask; t; t &= t-1)
                    if (++degrees[std::countr_zero(t)] == a.d) fullcols |= t&-t;
                self(self, i+1, fullcols, next);
                for (auto t = mask; t; t &= t-1) --degrees[std::countr_zero(t)];
            }
        };
        List initial(symmetries.size());
        std::iota(initial.begin(), initial.end(), 0u);
        visit(visit, 0, 0, initial);
        unsigned denominator = factorial[q]/factorial[q-pinned.size()];
        require(total % denominator == 0);
        return total / denominator * valid;
    }
};

} // namespace GanakInt::relations::detail
