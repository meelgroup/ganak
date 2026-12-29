// SPDX-License-Identifier: MIT
#pragma once
#include "priced/count.hpp"
#include <set>

#if defined(__SIZEOF_INT128__)
#include <bitset>
#include <bit>
#include <cmath>
#include <numeric>
#include <random>
#include <tuple>

namespace GanakInt::tensors {
using namespace circuit;
struct Decline {};
// A graph edge is a literal occurrence. Each leaf at a variable copies
// one Boolean value to all its edges. A clause leaf is the OR of the
// signed values. Contracting along shared edges sums over their values.
// Entries of a partial product count assignments to its variable leaves.
// Thus v variables need at most v+1 bits, even before the clauses prune.
using Legs = std::bitset<512>;
struct Node {
    int a = -1, b = -1, parent = -1, label = 0;
    unsigned vars = 0, rank = 0;
    Legs legs;
    uint32_t bad = 0;
    size_t bytes() const { return (vars >= 64 ? 16ULL : 8ULL) << rank; }
};
using Plan = std::vector<Node>;
struct Network {
    Plan nodes;
    std::vector<Clause> adj;
    void add(unsigned n, const Clauses &cs, const Clause &fix, Budget &budget) {
        budget.charge(n + cs.size());
        Clause idx(n + 1, -1);
        for (unsigned v = 1; v <= n; ++v)
            if (!fix[v]) {
                idx[v] = int(nodes.size());
                nodes.emplace_back().vars = 1;
                nodes.back().label = int(v);
            }
        adj.resize(nodes.size());
        size_t e = 0;
        int label = 0;
        for (const auto &row : cs) {
            --label;
            if (std::any_of(row.begin(), row.end(), [&](int x) { return x == fix[var_of(x)]; })) continue;
            const int c = int(nodes.size());
            nodes.emplace_back().label = label;
            adj.emplace_back();
            for (int x : row)
                if (!fix[var_of(x)]) {
                    int v = idx[var_of(x)];
                    if (e == Legs{}.size() || nodes[v].rank >= 26 || nodes.back().rank >= 26) throw Decline{};
                    if (x < 0) nodes[c].bad |= 1U << nodes[c].rank;
                    nodes[v].legs.set(e);
                    nodes[c].legs.set(e++);
                    nodes[v].rank++;
                    nodes[c].rank++;
                    adj[c].push_back(v);
                    adj[v].push_back(c);
                }
            if (!nodes[c].rank) {
                nodes.clear();
                return;
            }
        }
        if (nodes.empty()) throw Decline{};
    }
    // A refinement of the unsigned incidence graph makes the search
    // less sensitive to DIMACS ordering. It never certifies equality.
    void reorder(Budget &budget) {
        const size_t n = nodes.size();
        Clause order(n), col(n), next(n);
        std::iota(order.begin(), order.end(), 0);
        Clauses labels(n);
        for (size_t i = 0; i < n; ++i)
            col[i] = int(nodes[i].vars);
        for (size_t j = 0; j < n; ++j) {
            budget.charge(16 * n);
            for (size_t i = 0; i < n; ++i) {
                auto &key = labels[i];
                key.clear();
                key.push_back(col[i]);
                for (int v : adj[i])
                    key.push_back(col[v]);
                std::sort(key.begin() + 1, key.end());
            }
            std::sort(order.begin(), order.end(), [&](int a, int b) { return labels[a] < labels[b]; });
            int c = 0, prev = order[0];
            for (int v : order) {
                if (labels[v] != labels[prev]) ++c;
                next[v] = c;
                prev = v;
            }
            if (next == col || size_t(c + 1) == n) break;
            col.swap(next);
        }
        Plan tmp;
        for (int v : order)
            tmp.push_back(nodes[v]);
        nodes.swap(tmp);
    }
};
struct Planner {
    Plan t, best;
    int n;
    std::mt19937 gen{0};
    Budget &budget;
    double score = 1e200;
    Planner(const Plan &leaves, Budget &b) : t(leaves), n(int(leaves.size())), budget(b) {
        t.resize(2 * n - 1);
    }
    int join(int i) const {
        const Node &u = t[i];
        return int((u.rank + t[u.a].rank + t[u.b].rank) / 2);
    }
    void initial() {
        Clause live(n);
        std::iota(live.begin(), live.end(), 0);
        for (int i = n; i < 2 * n - 1; ++i) {
            size_t x = 0, y = 1;
            unsigned low = UINT32_MAX;
            budget.charge(live.size() * (live.size() - 1) / 2);
            for (size_t j = 0; j < live.size(); ++j)
                for (size_t k = j + 1; k < live.size(); ++k) {
                    auto &a = t[live[j]], &b = t[live[k]];
                    if ((a.legs & b.legs).none()) continue;
                    unsigned v =
                        unsigned((a.legs ^ b.legs).count()) * 256 + 192 * (a.rank + b.rank) + (gen() % 1024);
                    if (v < low) {
                        low = v;
                        x = j;
                        y = k;
                    }
                }
            Node &u = t[i];
            u.a = live[x];
            u.b = live[y];
            t[u.a].parent = t[u.b].parent = i;
            u.legs = t[u.a].legs ^ t[u.b].legs;
            u.rank = unsigned(u.legs.count());
            live[x] = i;
            live[y] = live.back();
            live.pop_back();
        }
    }
    void record() {
        double cost = 0.;
        for (int i = n; i < 2 * n - 1; ++i) {
            cost += std::ldexp(1., join(i)) + std::ldexp(1., int(t[i].rank) + 4);
            if (cost >= score) return;
        }
        score = cost;
        best = t;
    }
    // Rotate adjacent binary joins. Only their two work exponents
    // change. Floating-point arithmetic is confined to order selection.
    void refine(double start) {
        constexpr int rounds = 128;
        const int trials = 12 * n;
        double penalty[520];
        for (int j = 0; j < rounds; ++j) {
            budget.charge(trials + 2 * n + 520);
            const double q = double(j) / rounds, temp = start * std::pow(0.00015, q),
                         slope = .16 + .5 * q * q;
            int mx = 0;
            for (int i = n; i < 2 * n - 1; ++i)
                mx = std::max(mx, join(i));
            for (int i = 0; i < 520; ++i)
                penalty[i] = std::exp((i - mx) * slope);
            auto energy = [&](int w, unsigned p) { return penalty[w] + 1.5 * penalty[p + 3]; };
            double d = 0;
            for (int i = n; i < 2 * n - 1; ++i)
                d += energy(join(i), t[i].rank);
            for (int it = 0; it < trials; ++it) {
                uint32_t r = gen();
                int x = n + int((r >> 2) % (n - 2)), y = t[x].parent;
                auto &u = t[x], &v = t[y];
                int a = u.a, b = u.b, c = v.a == x ? v.b : v.a;
                if (r & 1) std::swap(a, b);
                auto mask = t[a].legs ^ t[c].legs;
                unsigned rank = unsigned(mask.count());
                unsigned wx = (t[a].rank + t[c].rank + rank) / 2, wy = (t[b].rank + v.rank + rank) / 2;
                double diff =
                    energy(int(wx), rank) + penalty[wy] - energy(join(x), u.rank) - penalty[join(y)];
                if (diff <= 0 || gen() < std::exp(-diff / (temp * d)) * 4294967296.0) {
                    u.a = a;
                    u.b = c;
                    v.a = x;
                    v.b = b;
                    u.legs = mask;
                    u.rank = rank;
                    t[c].parent = x;
                    t[b].parent = y;
                    d += diff;
                }
            }
            record();
        }
    }
    Plan run() {
        if (n == 1) return t;
        initial();
        record();
        if (n > 2 && score > 1e6) {
            for (int r = 0; r < 48 && score > 1e9; ++r) {
                if (r && r % 6 == 0)
                    initial();
                else
                    t = best;
                refine(r % 6 == 0 ? .02 : .004);
                if (r == 2 && score > 1e15) throw Decline{};
            }
        }
        return best;
    }
};
// A contraction tree is undirected. Move the final scalar product to
// a balanced edge so most partial sums fit in a single machine word.
// Suppress the old degree-two root, then orient away from the new root.
inline void balance(Plan &p, Budget &b) {
    if (p.size() < 5) return;
    const int root = int(p.size()) - 1, n = (root + 2) / 2;
    b.charge(6 * p.size());
    std::vector<Clause> adj(root);
    auto link = [&](int i, int j) {
        adj[i].push_back(j);
        adj[j].push_back(i);
    };
    for (int i = n; i < root; ++i) {
        link(i, p[i].a);
        link(i, p[i].b);
    }
    link(p[root].a, p[root].b);
    int total = 0;
    for (int i = 0; i < n; ++i)
        total += int(p[i].vars);
    std::tuple<int, int, int, int> best{INT32_MAX, 0, 0, 0};
    auto search = [&](auto &self, int i, int previous) -> int {
        int size = int(p[i].vars);
        for (int j : adj[i])
            if (j != previous) size += self(self, j, i);
        if (previous >= 0)
            best = std::min(best, std::make_tuple(std::max(size, total - size), int(p[i].rank), i, previous));
        return size;
    };
    search(search, 0, -1);
    auto orient = [&](auto &self, int i, int previous) -> void {
        if (i < n) return;
        auto &u = p[i];
        u.legs.reset();
        u.a = -1;
        for (int j : adj[i])
            if (j != previous) {
                self(self, j, i);
                if (u.a == -1)
                    u.a = j;
                else
                    u.b = j;
                u.legs ^= p[j].legs;
            }
        u.rank = unsigned(u.legs.count());
    };
    int x = std::get<2>(best), y = std::get<3>(best);
    p[root].a = x;
    p[root].b = y;
    orient(orient, x, y);
    orient(orient, y, x);
}
// Preflight the complete tree, maximum storage and number of product
// terms before we allocate a single tensor. Make the smaller factor
// contiguous by transposing its legs. Both input arrays are then live.
inline size_t prepare(Plan &t, int i, Budget &budget) {
    auto &u = t[i];
    if (u.rank > 27) throw Decline{};
    if (u.a < 0) {
        budget.charge(1ULL << u.rank);
        return u.bytes();
    }
    size_t p = prepare(t, u.a, budget), q = prepare(t, u.b, budget);
    if (t[u.a].rank < t[u.b].rank) {
        std::swap(u.a, u.b);
        std::swap(p, q);
    }
    auto &a = t[u.a], &b = t[u.b];
    u.vars = a.vars + b.vars;
    if (u.vars >= 128) throw Decline{};
    unsigned join = (u.rank + a.rank + b.rank) / 2;
    budget.charge((1ULL << join) + (1ULL << a.rank) + (1ULL << b.rank) + (1ULL << u.rank));
    return std::max(
        {p, a.bytes() + q, a.bytes() + b.bytes() + (u.rank ? std::max(b.bytes(), u.bytes()) : u.bytes())});
}
inline unsigned power(size_t rank) {
    return 1u << rank;
}
struct Offset {
    std::vector<unsigned> base[2];
    Offset(Legs selected, Legs all) {
        unsigned i = 0, j = 0;
        unsigned size = unsigned(selected.count());
        base[0].resize(1u << std::min(size, 14u));
        base[1].resize(1u << (size > 14 ? size - 14 : 0));
        for (unsigned k = 0; k < all.size(); ++k)
            if (all[k]) {
                if (selected[k]) {
                    auto &map = base[i / 14];
                    unsigned step = 1u << (i % 14);
                    for (unsigned x = 0; x < step; ++x)
                        map[x + step] = map[x] | (1u << j);
                    ++i;
                }
                ++j;
            }
    }
    unsigned operator()(unsigned x) const { return base[0][x & 16383] | base[1][x >> 14]; }
};
using Wide = __uint128_t;
struct Tensor {
    std::vector<uint64_t> lo;
    std::vector<Wide> hi;
    template <class T> std::vector<T> &data() {
        if constexpr (sizeof(T) == 8)
            return lo;
        else
            return hi;
    }
};
// A is indexed by (i,k), B by (k,j). Retain edge identities in
// ascending order when scattering the free indices of the output.
template <class T, class U, class V>
void product(const Node &a, const Node &b, const Node &u, const std::vector<T> &A, std::vector<U> &B,
             std::vector<V> &C) {
    if (!u.rank) {
        V dot = 0;
        for (size_t k = 0; k < A.size(); ++k)
            dot += V(A[k]) * B[k];
        C.push_back(dot);
        return;
    }
    Legs im = a.legs & ~b.legs, jm = b.legs & ~a.legs, km = a.legs & b.legs;
    unsigned M = power(im.count()), N = power(jm.count()), K = power(km.count());
    Offset ai(im, a.legs), ak(km, a.legs), bj(jm, b.legs), bk(km, b.legs), ci(im, u.legs), cj(jm, u.legs);
    std::vector<U> buf(B.size());
    for (unsigned k = 0; k < K; ++k) {
        auto x = bk(k);
        for (unsigned j = 0; j < N; ++j)
            buf[k * N + j] = B[x | bj(j)];
    }
    std::vector<U>().swap(B);
    C.resize(M * N);
    std::vector<V> row(N);
    for (unsigned i = 0; i < M; ++i) {
        std::fill(row.begin(), row.end(), V(0));
        auto x = ai(i);
        for (unsigned k = 0; k < K; ++k) {
            V t = A[x | ak(k)];
            if (!t) continue;
            const U *brow = buf.data() + k * N;
            for (unsigned j = 0; j < N; ++j)
                row[j] += t * brow[j];
        }
        auto y = ci(i);
        for (unsigned j = 0; j < N; ++j)
            C[y | cj(j)] = row[j];
    }
}
inline Tensor eval(const Plan &t, int i) {
    const Node &u = t[i];
    Tensor z;
    if (u.a < 0) {
        z.lo.resize(power(u.rank), u.vars ? 0 : 1);
        if (u.vars) {
            ++z.lo.front();
            ++z.lo.back();
        } else
            z.lo[u.bad] = 0;
        return z;
    }
    Tensor x = eval(t, u.a), y = eval(t, u.b);
    auto &a = t[u.a], &b = t[u.b];
    if (u.vars < 64)
        product(a, b, u, x.lo, y.lo, z.lo);
    else if (a.vars >= 64)
        product(a, b, u, x.hi, y.lo, z.hi);
    else if (b.vars >= 64)
        product(a, b, u, x.lo, y.hi, z.hi);
    else
        product(a, b, u, x.lo, y.lo, z.hi);
    return z;
}
inline Wide exact(const Plan &t) {
    if (t.empty()) return 0;
    Tensor z = eval(t, int(t.size()) - 1);
    return z.lo.empty() ? z.hi.at(0) : z.lo.at(0);
}

struct Proof {
    virtual ~Proof() = default;
    virtual void tree(const Plan &p) = 0;
};
using Weights = std::vector<std::array<mpq_class, 2>>;
// Each binary equivalence gives a signed substitution with a unique
// extension. Multiply both prices in the representative's orientation.
// Clause simplification below is exact even when a row becomes empty.
inline void aliases(unsigned &n, Clauses &cs, Weights &w, Budget &budget) {
    std::set<std::pair<int, int>> pairs;
    Clause to(n + 1);
    std::iota(to.begin(), to.end(), 0);
    for (const auto &row : cs)
        if (row.size() == 2) {
            auto [x, y] = std::minmax(row[0], row[1]);
            if (pairs.contains({-y, -x})) {
                int u = to[var_of(x)] * (x > 0 ? 1 : -1);
                int v = to[var_of(y)] * (y < 0 ? 1 : -1);
                if (u == -v) throw Decline{};
                if (u == v) continue;
                budget.charge(n);
                for (auto &a : to)
                    if (var_of(a) == var_of(u)) a = (a == u ? v : -v);
            }
            pairs.emplace(x, y);
        }
    if (pairs.empty()) return;
    Clause compact(n + 1);
    unsigned next = 0;
    for (unsigned i = 1; i <= n; ++i) {
        auto &v = compact[var_of(to[i])];
        if (!v) v = int(++next);
        to[i] = to[i] < 0 ? -v : v;
    }
    Weights collapsed(next + 1, {1, 1});
    for (unsigned v = 1; v <= n; ++v)
        for (unsigned j = 0; j < 2; ++j)
            collapsed[var_of(to[v])][j ^ (to[v] < 0)] *= w[v][j];
    w.swap(collapsed);
    n = next;
    Clauses result;
    Clause marks(n + 1);
    for (auto &row : cs) {
        for (auto &x : row)
            x = (x > 0 ? 1 : -1) * to[var_of(x)];
        if (normalize_clause(row, marks, false)) result.push_back(std::move(row));
    }
    cs.swap(result);
}
// Enumerate asymmetric prices first. Once fixed, the remaining circuit
// has nonnegative integer entries. Feasibility is accumulated before
// multiplying by prices, including zero and opposite-signed prices.
inline std::optional<priced::Answer> count(unsigned n, const Clauses &input, const Projection &visible,
                                           const priced::Prices &prices, Budget &budget,
                                           Proof *proof = nullptr) try {
    budget.charge();
    if (!n || n > 2 * Legs{}.size() || input.size() > 2 * Legs{}.size() || prices.size() != n + 1 ||
        visible.size() != n + 1)
        return {};
    size_t size = 0;
    for (auto &c : input) {
        if ((size += c.size()) > 8 * Legs{}.size()) return {};
        for (int x : c)
            if (!x || x > int(n) || x < -int(n)) return {};
    }
    budget.charge(n + size);
    Weights w(n + 1);
    for (unsigned v = 1; v <= n; ++v) {
        if (!visible[v]) return {};
        for (int bit = 0; bit < 2; ++bit) {
            if (prices[v][bit].imag != 0) return {};
            w[v][bit] = prices[v][bit].real;
        }
    }
    Clauses cs = input;
    if (!proof) aliases(n, cs, w, budget);
    mpq_class shared = 1;
    Clause paid;
    for (unsigned v = 1; v <= n; ++v) {
        if (w[v][0] == w[v][1])
            shared *= w[v][0];
        else
            paid.push_back(int(v));
    }
    // At most 256 trees of <=1024 leaves. More cofactor plans alone
    // would dominate search. Larger integer tables need extra limbs.
    if (paid.size() > 8 || n - paid.size() >= 128 || n == paid.size()) return {};
    uint64_t planning = 0;
    std::vector<Plan> plans;
    std::vector<mpq_class> prices_by_mask;
    for (unsigned mask = 0; mask < power(paid.size()); ++mask) {
        Clause fix(n + 1);
        mpq_class price = shared;
        for (unsigned j = 0; j < paid.size(); ++j) {
            int v = paid[j], bit = int(mask >> j & 1);
            fix[v] = bit ? v : -v;
            price *= w[v][bit];
        }
        prices_by_mask.push_back(price);
        Network g;
        g.add(n, cs, fix, budget);
        if (g.nodes.empty()) {
            plans.emplace_back();
            continue;
        }
        auto before = budget.used();
        Plan p = budget.limited((1ULL << 29) - planning, [&](Budget &) {
            g.reorder(budget);
            return Planner(g.nodes, budget).run();
        });
        planning += budget.used() - before;
        // A balanced root shortens large integer paths. Keep the
        // original orientation if the second copy of the balanced
        // separator would raise peak live storage beyond the limit.
        // Leave 768 MiB for Ganak, allocation overhead and scratch.
        Plan balanced = p;
        balance(balanced, budget);
        Budget cost(UINT64_MAX);
        size_t peak = prepare(balanced, int(p.size()) - 1, cost);
        constexpr uint64_t cap = uint64_t(11) << 28;
        budget.charge(2 * p.size());
        if (peak <= cap) {
            budget.charge(cost.used());
            p.swap(balanced);
        } else if (prepare(p, int(p.size()) - 1, budget) > cap) return {};
        plans.push_back(std::move(p));
    }
    if (proof) {
        for (auto &p : plans)
            proof->tree(p);
        return {};
    }
    priced::Answer result{{0, 0}, false};
    for (size_t i = 0; i < plans.size(); ++i) {
        Wide z = exact(plans[i]);
        if (!z) continue;
        result.feasible = true;
        mpz_class terms;
        mpz_import(terms.get_mpz_t(), 1, 1, sizeof(z), 0, 0, &z);
        result.total.real += prices_by_mask[i] * terms;
    }
    return result;
} catch (const Decline &) {
    return {};
} catch (const OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::tensors
#endif
