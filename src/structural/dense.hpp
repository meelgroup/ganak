// SPDX-License-Identifier: MIT
#pragma once
#include "bit_sets.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
namespace Structural::dense {
using bits::Budget;
using bits::Stop;
using bits::Word;

// A forbidden set sorted v_0<...<v_{k-1} takes effect when the next
// selected vertex is v_{k-2} and all its predecessors were selected.
// Index the table of (k-1)-subsets by combinatorial number system rank.
template <unsigned W, unsigned Width> class Counter {
    using M = bits::Set<W>;
    std::array<std::array<unsigned, Width>, 64 * W + 1> rank{};
    std::vector<M> tab[Width];
    unsigned selected[64 * W]{};
    Budget budget;
    Word nodes = 0;
    template <unsigned Q, unsigned K> inline void higher(M& bad, unsigned depth, unsigned offset) const {
        for (unsigned i = K - 1; i < depth; ++i) {
            unsigned next = offset + rank[selected[i]][K];
            if constexpr (K == 1)
                bad |= tab[Q][next];
            else
                higher<Q, K - 1>(bad, i, next);
        }
    }
    Word count(M pool, unsigned depth) {
        if (((++nodes) & 1023) == 0) budget.check();
        // Count empty and singleton continuations immediately. A branch
        // selects the first element and contributes only larger sets.
        unsigned left = pool.size();
        Word total = 1 + left;
        while (left > 1) {
            --left;
            if constexpr (Width >= 5)
                if (depth >= 24) budget.check();
            unsigned v = pool.take();
            selected[depth] = v;
            M bad = tab[1][v];
            if constexpr (Width >= 3) higher<2, 1>(bad, depth, rank[v][2]);
            if constexpr (Width >= 4) higher<3, 2>(bad, depth, rank[v][3]);
            if constexpr (Width >= 5) higher<4, 3>(bad, depth, rank[v][4]);
            if constexpr (Width >= 6) higher<5, 4>(bad, depth, rank[v][5]);
            M next = pool - bad;
            unsigned sz = next.size();
            Word term = sz <= 1 ? sz : count(next, depth + 1) - 1;
            bits::checked_add(total, term);
        }
        return total;
    }

public:
    Word run(unsigned n, const Clauses& edges, Deadline dl, std::string& detail) {
        budget.end = dl;
        budget.check();
        for (unsigned i = 0; i <= n; ++i) {
            rank[i][0] = 1;
            if (i)
                for (unsigned j = 1; j < Width; ++j) {
                    rank[i][j] = rank[i - 1][j] + rank[i - 1][j - 1];
                    if (rank[i][j] > 8000000) throw Stop{};
                }
        }
        for (unsigned j = 1; j < Width; ++j) tab[j].resize(rank[n][j]);
        for (const auto& edge : edges) {
            unsigned k = unsigned(edge.size() - 1), index = 0;
            for (unsigned j = 0; j < k; ++j) index += rank[edge[j]][j + 1];
            tab[k][index].add(unsigned(edge.back()));
        }
        M pool;
        for (unsigned i = 0; i < n; ++i) pool.add(i);
        try {
            Word z = count(pool, 0);
            detail =
                "independent sets " + std::to_string(n) + " active " + std::to_string(nodes) + " nodes";
            return z;
        } catch (Stop&) {
            detail = "stopped after " + std::to_string(nodes) + " nodes";
            throw;
        }
    }
};

// Full ordinary counts only. Under a consistent per-variable sign, a
// selected vertex means that its sole literal is false. The selected set
// may contain no entire clause. Every omitted, nonforced variable is free.
inline Result solve(unsigned n, const Clauses& cs, Deadline end, std::string& detail) try {
    if (n > 4096 || cs.size() > 400000 || std::chrono::steady_clock::now() >= end) return {};
    std::vector<int> sign(n + 1), forced(n + 1);
    for (const auto& c : cs) {
        if (c.empty()) return mpz_class(0);
        if (c.size() > 6) return {};
        for (int x : c) {
            if (!x || x > int(n) || x < -int(n)) return {};
            unsigned i = unsigned(std::abs(x));
            if (sign[i] && sign[i] != x) return {};
            sign[i] = x;
            if (c.size() == 1) forced[i] = 1;
        }
    }
    std::vector<unsigned> score(n + 1), ord(n + 1), label(n + 1);
    Clauses edges;
    unsigned width = 2;
    for (const auto& c : cs) {
        if (std::any_of(c.begin(), c.end(), [&](int x) { return forced[std::abs(x)]; })) continue;
        auto& e = edges.emplace_back();
        for (int x : c) {
            e.push_back(std::abs(x));
            score[e.back()] += 1u << (2 * (6 - c.size()));
        }
        width = std::max(width, unsigned(c.size()));
    }
    std::iota(ord.begin(), ord.end(), 0);
    std::stable_sort(ord.begin(), ord.end(),
                     [&](unsigned a, unsigned b) { return score[a] > score[b]; });
    unsigned m = 0;
    for (unsigned i : ord)
        if (score[i]) label[i] = m++;
    unsigned free = n - m - unsigned(std::accumulate(forced.begin(), forced.end(), 0));
    if (!m) return mpz_class(mpz_class(1) << free);
    for (auto& e : edges) {
        for (int& x : e) x = int(label[x]);
        std::sort(e.begin(), e.end());
        if (std::adjacent_find(e.begin(), e.end()) != e.end()) return {};
    }
    if (std::chrono::steady_clock::now() >= end) return {};
    // Limits are on memory and representation, never on a claimed count.
    Word ans = 0;
    try {
        if (width <= 3 && m <= 128)
            ans = Counter<2, 3>().run(m, edges, end, detail);
        else if (width <= 3 && m <= 256)
            ans = Counter<4, 3>().run(m, edges, end, detail);
        else if (width <= 4 && m <= 128)
            ans = Counter<2, 4>().run(m, edges, end, detail);
        else if (m <= 64)
            ans = Counter<1, 6>().run(m, edges, end, detail);
        else
            return {};
    } catch (Stop&) {
        return {};
    }
    mpz_class z = bits::as_integer(ans);
    z <<= free;
    if (std::chrono::steady_clock::now() >= end) return {};
    return z;
} catch (const std::bad_alloc&) {
    return {};
}
} // namespace Structural::dense
