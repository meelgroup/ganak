// SPDX-License-Identifier: MIT
#pragma once
#include "weighted_data.hpp"
#include <chrono>
#include <string>
namespace Petri::row_elimination {
using namespace GanakInt::setcover;
inline int take(Mask& m) {
    const int v = std::countr_zero(m);
    m &= m - 1;
    return v;
}

// All q members of a conflict clique of size q must use a singleton
// label, even in a set-valued model. No particular label is fixed.
struct ConflictGraph {
    std::array<Mask, 64> adj{};
    Mask tight = 0;
    // A surviving common neighbor after selecting q rows witnesses a
    // (q+1)-clique. Such a component has no Boolean extension.
    bool feasible(Mask candidates, Mask chosen, int left, Budget& budget) {
        budget.pay();
        if (!left) {
            tight |= chosen;
            return !candidates;
        }
        while (std::popcount(candidates) >= left) {
            const int v = take(candidates);
            if (!feasible(candidates & adj[v], chosen | bit(v), left - 1, budget)) return false;
        }
        return true;
    }
};

using Clock = std::chrono::steady_clock;
using State = std::array<uint8_t, 64>;
struct Entry {
    State key{};
    mpz_class value;
};
struct Rows {
    const Problem& p;
    const Weights& weights;
    const ConflictGraph& graph;
    Clock::time_point end;
    int tern[256]{};
    std::vector<std::vector<mpz_class>> table;
    std::vector<Entry> memo;
    uint64_t nodes = 0, hits = 0, stores = 0;
    Rows(const Problem& problem, const Weights& ws, const ConflictGraph& engine,
         Clock::time_point deadline)
        : p(problem), weights(ws), graph(engine), end(deadline), table(p.n) {
        int width = 1;
        for (int i = 0; i < p.q; ++i) {
            for (int j = 0; j < (1 << i); ++j) tern[(1 << i) + j] = tern[j] + width;
            width *= 3;
        }
        check(weights.total_bits <= 16384);
        // Trit 0 is inactive, 1 active, 2 unspecified. A star is the
        // sum of its two binary cofactors, including both literal weights.
        for (int u = 0; u < p.n; ++u) {
            check(Clock::now() < end);
            table[u].resize(width);
            for (int i = 0; i < width; ++i) {
                int code = i, x = 0;
                for (int j = 0; j < p.q; ++j, code /= 3) {
                    if (code % 3 == 2) {
                        int q = tern[1 << j];
                        table[u][i] = table[u][i - q] + table[u][i - 2 * q];
                        x = -1;
                        break;
                    }
                    x |= (code % 3) << j;
                }
                if (x < 0 || !(x & p.eligible[u]) ||
                    ((graph.tight & bit(u)) && !std::has_single_bit(unsigned(x))))
                    continue;
                mpz_class a = 1;
                for (int j = 0; j < p.q; ++j) a *= weights.w[u * p.q + j][(x >> j) & 1];
                table[u][i] = std::move(a);
            }
        }
        check_time(end);
        const size_t limit = size_t(1) << (p.n < 16 ? 12 : 18);
        memo.reserve(limit);
        while (memo.size() < limit) {
            check_time(end);
            memo.resize(std::min(memo.size() + 4096, limit));
        }
    }
    const mpz_class& weight(int u, int on, int free) const {
        return table[u][tern[on] + 2 * tern[free]];
    }
    // If only one eligible label remains, that label is compulsory.
    // Other noneligible bits may still be selected in the same row.
    bool reduce(Mask live, State& d, Mask queue) const {
        while (queue) {
            int u = take(queue);
            int req = d[u] & p.eligible[u];
            if (!req) return false;
            if (req & (req - 1)) continue;
            for (Mask r = graph.adj[u] & live; r;) {
                int v = take(r);
                if (d[v] & req) {
                    d[v] ^= req;
                    queue |= bit(v);
                }
            }
        }
        return true;
    }
    mpz_class search(Mask live, State d, Mask queue) {
        if ((++nodes & 4095) == 0) check_time(end);
        if (!reduce(live, d, queue)) return 0;
        mpz_class peeled = 1;
        int choice = -1, interacting = 0;
        int best_degree = 0, best_cost = 1;
        Mask connected[64]{};
        for (Mask a = live; a;) {
            int u = take(a), shared = 0;
            for (Mask b = graph.adj[u] & live; b;) {
                int v = take(b);
                if (d[u] & d[v]) {
                    shared |= d[u] & d[v];
                    connected[u] |= bit(v);
                }
            }
            if (!shared) {
                peeled *= weight(u, 0, d[u]);
                if (!peeled) return 0;
                d[u] = 0;
                live ^= bit(u);
            } else {
                int k = std::popcount(unsigned(shared));
                const int degree = 1 + std::popcount(connected[u]);
                const int cost = (graph.tight & bit(u)) ? k : (1 << k);
                if (degree * best_cost > best_degree * cost) {
                    best_degree = degree;
                    best_cost = cost;
                    choice = u;
                    interacting = shared;
                }
            }
        }
        if (!live) return peeled;
        // The entire nonempty live domain vector is the cache key.
        // Components omitted here have already contributed to peeled.
        uint64_t h = live;
        for (Mask s = live; s;) {
            int u = take(s);
            h = (h ^ (uint64_t(d[u]) + (u << 8))) * 0x9e3779b97f4a7c15ULL;
        }
        h ^= h >> 32;
        Entry& e = memo[h & (memo.size() - 1)];
        if (e.key == d) {
            ++hits;
            return peeled * e.value;
        }
        Mask part = 0, todo = bit(choice);
        while (todo) {
            int u = take(todo);
            part |= bit(u);
            todo |= connected[u] & ~part;
        }
        mpz_class z = 0;
        if (part != live) {
            State a{}, b{};
            for (Mask s = part; s;) {
                int u = take(s);
                a[u] = d[u];
            }
            for (Mask s = live ^ part; s;) {
                int u = take(s);
                b[u] = d[u];
            }
            z = search(part, a, 0);
            if (z != 0) z *= search(live ^ part, b, 0);
        } else {
            // Private labels affect no neighbor. Sum their two states
            // inside the row table while branching on the other labels.
            int free = d[choice] & ~interacting;
            Mask rest = live ^ bit(choice);
            for (int x = interacting;; x = (x - 1) & interacting) {
                const mpz_class& w = weight(choice, x, free);
                if (w != 0) {
                    State child = d;
                    child[choice] = 0;
                    Mask changed = 0;
                    for (Mask s = connected[choice]; s;) {
                        int u = take(s);
                        if (child[u] & x) {
                            child[u] &= ~x;
                            changed |= bit(u);
                        }
                    }
                    auto value = search(rest, child, changed);
                    mpz_addmul(z.get_mpz_t(), w.get_mpz_t(), value.get_mpz_t());
                }
                if (!x) break;
            }
        }
        ++stores;
        e.key = d;
        e.value = z;
        return peeled * z;
    }
    mpq_class run() {
        State d{};
        for (int u = 0; u < p.n; ++u) d[u] = (graph.tight & bit(u)) ? p.eligible[u] : mask(p.q);
        mpz_class num = search(mask(p.n), d, mask(p.n));
        return mpq_class(weights.scale * num);
    }
};
inline std::optional<mpq_class> solve(const Instance& in, std::string& detail,
                                      Clock::time_point end) try {
    check_time(end);
    const auto& p = in.p;
    check(p.n > 0 && p.n <= 64 && p.q >= 2 && p.q <= 8);
    auto adj = conflicts<64>(p);
    Budget budget{.end = end};
    ConflictGraph engine;
    for (int u = 0; u < p.n; ++u) engine.adj[u] = adj[u].to_ullong();
    Weights weights(in, end);
    if (!engine.feasible(mask(p.n), 0, p.q, budget)) {
        detail = "row-elimination overfull clique";
        return mpq_class(0);
    }
    check(engine.tight);
    check_time(end);
    if (weights.scale == 0) return mpq_class(0);
    mpq_class result;
    {
        Rows rows(p, weights, engine, end);
        result = rows.run();
        detail = "row-elimination nodes " + std::to_string(rows.nodes) + " hits " +
                 std::to_string(rows.hits) + " stores " + std::to_string(rows.stores);
    }
    // GMP table disposal can take a material share of a short time slice.
    check_time(end);
    return result;
} catch (const Decline&) {
    return {};
} catch (const std::bad_alloc&) {
    return {};
}
} // namespace Petri::row_elimination
