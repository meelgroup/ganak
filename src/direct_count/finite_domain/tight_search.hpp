// SPDX-License-Identifier: MIT
#pragma once
#include "subtotal.hpp"

#if !defined(GANAK_DISABLE_AVX2) && (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
#include <immintrin.h>
#define GANAK_TIGHT_AVX2
#endif

namespace GanakInt::finite_domain {

// Some dense tables are so restrictive that nearly all branches fail
// with many domains still open. In that case avoid scanning every live
// pair at every node. The fixed masks affect only branching, never the
// semantics of a constraint.
struct TightSearch {
    using State = std::array<uint32_t, 64>;
    Budget &budget;
    std::array<Word, 64> adj{}, heavy{}, thick{};
    std::vector<std::array<State, 32>> forb;
    Word decisions = 0, conflicts = 0;

    static bool applies(const Problem &g, Budget &work) {
        if (g.n < 4 || g.n > 64) return false;
        for (int u = 0; u < g.n; ++u)
            if (g.domain[u] > UINT32_MAX || std::popcount(g.domain[u]) <= 8 ||
                int(g.adj[u].size()) < std::max(3, g.n / 8)) return false;
        work.charge(32 * g.n * g.n);
        Word reached = 0, pending = bit(0);
        while (pending) {
            int u = take(pending);
            reached |= bit(u);
            for (int v : g.adj[u]) pending |= bit(v) & ~reached;
        }
        if (reached != low(g.n)) return false;
        // First moment under independent pair restrictions. This is
        // only a selection heuristic. Compute the comparison exactly.
        mpz_class assignments = 1, denominator = 1 << 20;
        for (int u = 0; u < g.n; ++u) {
            unsigned k = std::popcount(g.domain[u]);
            assignments *= k;
            for (int v : g.adj[u]) {
                if (u >= v) continue;
                unsigned pairs = k * std::popcount(g.domain[v]);
                unsigned allowed = pairs;
                for (Word z = g.domain[u]; z;)
                    allowed -= std::popcount(g.row[u][v][take(z)] & g.domain[v]);
                assignments *= allowed;
                denominator *= pairs;
            }
        }
        return assignments <= denominator;
    }

    TightSearch(const Problem &g, Budget &work) : budget(work), forb(g.n) {
        for (int u = 0; u < g.n; ++u) {
            for (int v : g.adj[u]) {
                int pairs = std::popcount(g.domain[u]) * std::popcount(g.domain[v]);
                int banned = 0;
                for (Word z = g.domain[u]; z;) {
                    int a = take(z);
                    auto mask = uint32_t(g.row[u][v][a] & g.domain[v]);
                    forb[u][a][v] = mask;
                    banned += std::popcount(mask);
                }
                adj[u] |= bit(v);
                if (8 * banned > 3 * pairs) heavy[u] |= bit(v);
                if (2 * banned > pairs) thick[u] |= bit(v);
            }
        }
    }

    static bool avx2_available() {
#ifdef GANAK_TIGHT_AVX2
        return __builtin_cpu_supports("avx2");
#else
        return false;
#endif
    }

#ifdef GANAK_TIGHT_AVX2
    // Neighbours occupy adjacent 32-bit lanes. Nonedges have an empty
    // forbidden mask. Padding and already propagated singletons have an
    // empty state, so neither kind of inactive lane can change.
    __attribute__((target("avx2")))
    static Word restrict_lanes(State &s, const State &a, const State &b) {
        const auto minus_one = _mm256_set1_epi32(-1);
        const auto zero = _mm256_setzero_si256();
        Word pending = 0;
        for (int i = 0; i < 64; i += 8) {
            auto *dst = reinterpret_cast<__m256i *>(s.data() + i);
            auto old = _mm256_loadu_si256(dst);
            auto x = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(a.data() + i));
            auto y = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(b.data() + i));
            auto left = _mm256_andnot_si256(_mm256_and_si256(x, y), old);
            _mm256_storeu_si256(dst, left);

            // Removing the two lowest bits leaves zero precisely for
            // conflicts, units and pairs. Queue those lanes only on change.
            auto once = _mm256_and_si256(left, _mm256_add_epi32(left, minus_one));
            auto twice = _mm256_and_si256(once, _mm256_add_epi32(once, minus_one));
            auto small = _mm256_cmpeq_epi32(twice, zero);
            auto todo = _mm256_andnot_si256(_mm256_cmpeq_epi32(old, left), small);
            pending |= Word(_mm256_movemask_ps(_mm256_castsi256_ps(todo))) << i;
        }
        return pending;
    }
#endif

    // Propagate singletons first, then pairs. A label at a neighbor
    // can be removed only when all remaining values here forbid it.
    template<bool Vector>
    bool propagate(State &s, Word &active, Word units, unsigned &visits) const {
        Word pairs = 0;
        while (units || pairs) {
            int u = units ? take(units) : take(pairs);
            pairs &= ~bit(u);
            Word labels = s[u];
            if (!labels) return false;
            const auto &a = forb[u][take(labels)];
            const auto &b = labels ? forb[u][std::countr_zero(labels)] : a;
            if (!labels) active &= ~bit(u);
            Word neighbors = adj[u] & active;
            visits += std::popcount(neighbors);
#ifdef GANAK_TIGHT_AVX2
            if constexpr (Vector) {
                if (!labels) s[u] = 0;
                for (Word changed = restrict_lanes(s, a, b); changed;) {
                    int v = take(changed);
                    if (!s[v]) return false;
                    if (std::has_single_bit(s[v])) units |= bit(v);
                    else pairs |= bit(v);
                }
                continue;
            }
#endif
            while (neighbors) {
                int v = take(neighbors);
                uint32_t old = s[v], left = old & ~(a[v] & b[v]);
                if (!left) return false;
                s[v] = left;
                if (left != old && std::popcount(left) <= 2) {
                    if (std::has_single_bit(left)) units |= bit(v);
                    else pairs |= bit(v);
                }
            }
        }
        return true;
    }

    // A restriction on a short domain is more likely to produce a unit or
    // a conflict. Record these domains while scoring, then reuse the mask
    // across siblings. Each child can lose labels but cannot gain any.
    // A newly short domain waits one level for its bonus, saving a second
    // scan of the active set. This mask only chooses the branching order.
    int choose(const State &s, Word active, Word narrow, Word &next) const {
        int choice = -1, high = 0, width = 1;
        narrow &= active;
        next = 0;
        for (Word remaining = active; remaining;) {
            const int u = take(remaining);
            const int count = std::popcount(s[u]);
            next |= Word(count <= 6) << u;
            const int d = std::popcount(adj[u] & active) + std::popcount(heavy[u] & active) +
                          std::popcount(thick[u] & active) + std::popcount(adj[u] & narrow) +
                          std::popcount(heavy[u] & narrow);
            // At most 5 * 63 votes and 32 labels. The products fit in int.
            const int score = d * d * d + 1;
            if (score * width > high * count) {
                choice = u;
                high = score;
                width = count;
            }
        }
        return choice;
    }

    template<bool Vector>
    Subtotal solve(State &s, Word active, Word units, Word narrow = 0) {
        unsigned visits = 0;
        bool ok = propagate<Vector>(s, active, units, visits);
        // Cheap 32-bit mask visits, charged in groups of three.
        budget.charge(1 + (visits + (ok ? std::popcount(active) : 0) + 2) / 3);
        if (!ok) {
            ++conflicts;
            return 0;
        }
        if (!active) return 1;
        ++decisions;
        Word next;
        const int choice = choose(s, active, narrow, next);
        Subtotal total;
        for (Word labels = s[choice]; labels;) {
            State child = s;
            child[choice] = uint32_t{1} << take(labels);
            auto count = solve<Vector>(child, active, bit(choice), next);
            if (!count.zero()) total.add(count);
        }
        return total;
    }

    mpz_class run(const Problem &g, bool allow_avx2 = true) {
        State state{};
        for (int i = 0; i < g.n; ++i) state[i] = uint32_t(g.domain[i]);
        if (allow_avx2 && avx2_available())
            return solve<true>(state, low(g.n), 0).integer();
        return solve<false>(state, low(g.n), 0).integer();
    }
};

} // namespace GanakInt::finite_domain

#undef GANAK_TIGHT_AVX2
