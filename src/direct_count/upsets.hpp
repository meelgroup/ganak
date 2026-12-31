// SPDX-License-Identifier: MIT
#pragma once
#include "circuit/formula.hpp"
#include <bit>
#include <bitset>
#include <numeric>
#include <unordered_map>

namespace GanakInt::upsets {
using circuit::Budget;
using Mask = uint32_t;
using Order = std::vector<std::bitset<256>>;

// A signed implication system is a poset after taking transitive closure.
// The two choices of orientation of a connected system give dual posets.
template<class Rows> Order closure(unsigned n, const Rows &rows, Budget &budget) {
    struct Link { unsigned v; bool parity; };
    std::vector<std::vector<Link>> links(n);
    for (const auto &row : rows) {
        budget.charge();
        if (row.size() != 2) return {};
        auto a = row[0], b = row[1];
        if (a.var() >= n || b.var() >= n || a.var() == b.var()) return {};
        bool parity = a.sign() == b.sign();
        links[a.var()].push_back({b.var(), parity});
        links[b.var()].push_back({a.var(), parity});
    }
    std::vector<int> flip(n, -1);
    flip[0] = 0;
    std::vector<unsigned> queue{0};
    for (size_t j = 0; j < queue.size(); ++j) {
        unsigned i = queue[j];
        budget.charge(links[i].size());
        for (auto [v,p] : links[i]) {
            if (flip[v] < 0) {
                flip[v] = flip[i] ^ p;
                queue.push_back(v);
            } else if (flip[v] != (flip[i] ^ p)) return {};
        }
    }
    if (queue.size() != n) return {};
    budget.charge(rows.size() + 6ULL * n * n);
    Order le(n);
    for (unsigned i = 0; i < n; ++i) le[i].set(i);
    for (const auto &row : rows) {
        auto a = row[0], b = row[1];
        if (a.sign() == flip[a.var()]) std::swap(a,b);
        le[a.var()].set(b.var());
    }
    for (unsigned k = 0; k < n; ++k)
        for (unsigned i = 0; i < n; ++i)
            if (le[i][k]) le[i] |= le[k];
    for (unsigned i = 0; i < n; ++i)
        for (unsigned j = 0; j < i; ++j)
            if (le[i][j] && le[j][i]) return {};
    // The splitter expects a least element. Try the dual if necessary.
    if (std::none_of(le.begin(), le.end(), [n](const auto &row){ return row.count() == n; })) {
        Order dual(n);
        for (unsigned i = 0; i < n; ++i)
            for (unsigned j = 0; j < n; ++j) dual[j][i] = le[i][j];
        return dual;
    }
    return le;
}

// Peel off a two-chain factor. The upper copy starts at an atom. For a
// lower vertex, its partner is the least upper-copy vertex above it.
// Verify the entire product relation before dropping the upper half.
inline bool split(Order &le, Budget &budget) {
    unsigned n = le.size();
    if (n % 2) return false;
    for (unsigned a = 0; a < n; ++a) {
        if (le[a].count() != n / 2) continue;
        budget.charge(4ULL * n * n);
        std::vector<unsigned> lo, hi;
        for (unsigned i = 0; i < n; ++i) if (!le[a][i]) {
            lo.push_back(i);
            auto wanted = le[a] & le[i];
            for (unsigned j = 0; j < n; ++j)
                if (le[j] == wanted) { hi.push_back(j); break; }
        }
        if (hi.size() != lo.size()) continue;
        Order next(lo.size());
        bool ok = true;
        for (size_t i = 0; i < lo.size(); ++i)
            for (size_t j = 0; j < lo.size(); ++j) {
                bool e = le[lo[i]][lo[j]];
                if (le[hi[i]][hi[j]] != e || le[lo[i]][hi[j]] != e || le[hi[i]][lo[j]]) ok = false;
                next[i][j] = e;
            }
        if (ok) { le = std::move(next); return true; }
    }
    return false;
}

struct Pair { uint16_t lo, hi; };
struct Table {
    // At most 128 MiB of dense 16-bit intervals, 64 MiB of incidence
    // indices and 256 MiB of logical cover edges (before vector growth).
    static constexpr unsigned max_filters = 1u << 13;
    static constexpr unsigned max_pairs = 1u << 24;
    static constexpr unsigned max_edges = 1u << 26;
    std::vector<Mask> sets{0};
    std::vector<std::vector<uint16_t>> up, down;
    std::vector<std::vector<Pair>> edges;
    std::vector<uint16_t> widths;
    std::unordered_map<Mask, uint16_t> index;
    unsigned base = 0, bits = 0;

    // Enumerate the upsets of Q, where the full order is Q times three
    // two-chains. Keep any extra two-chain factors in standard bit order
    // for the coordinate permutations used below.
    bool prepare(Order le, Budget &budget) {
        bits = le.size() / 8;
        unsigned dimensions = 0;
        while (split(le, budget)) ++dimensions;
        if (dimensions < 3) return false;
        base = le.size();
        std::vector<unsigned> order(base);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](auto i, auto j){ return le[i].count() < le[j].count(); });
        for (unsigned i = 0; i < base; ++i) {
            Mask need = 0;
            for (unsigned j = 0; j < i; ++j) if (le[order[i]][order[j]]) need |= Mask(1) << j;
            size_t end = sets.size();
            budget.charge(end);
            for (size_t j = 0; j < end; ++j) if ((sets[j] & need) == need) {
                if (sets.size() == max_filters) return false;
                sets.push_back(sets[j] | (Mask(1) << i));
            }
        }
        for (unsigned d = base; d < bits; d *= 2) {
            std::vector<Mask> next;
            budget.charge(sets.size() * sets.size());
            for (Mask hi : sets) for (Mask lo : sets) if ((lo & hi) == lo) {
                if (next.size() == max_filters) return false;
                next.push_back((hi << d) | lo);
            }
            sets.swap(next);
        }
        unsigned n = sets.size();
        budget.charge(2ULL * n * n);
        up.resize(n);
        down.resize(n);
        edges.resize(n);
        widths.resize(n * n);
        for (unsigned i = 0; i < n; ++i) index.emplace(sets[i], i);
        unsigned pairs = 0, edge_count = 0;
        for (uint16_t i = 0; i < n; ++i) for (uint16_t j = i; j < n; ++j)
            if ((sets[i] & sets[j]) == sets[i]) {
                if (++pairs > max_pairs) return false;
                up[i].push_back(j);
                down[j].push_back(i);
                widths[j * n + i] = 1;
            }

        // Zeta transform in the upset lattice. Add maximal elements
        // first (larger two-chain coordinates first, then the order of
        // the base). Thus each comparable pair has exactly one sorted
        // path, adding its difference one element at a time.
        for (unsigned block = bits; block; block -= base)
            for (unsigned k = block - base; k < block; ++k)
                for (uint16_t i = 0; i < n; ++i) {
                    Mask t = sets[i] | (Mask(1) << k);
                    if (t == sets[i]) continue;
                    auto it = index.find(t);
                    if (it == index.end()) continue;
                    uint16_t j = it->second;
                    budget.charge(up[j].size());
                    edge_count += up[j].size();
                    if (edge_count > max_edges) return false;
                    for (auto b : up[j]) edges[b].push_back({i,j});
                }
        // Reverse zeta on each principal ideal gives widths[b,t] = |[t,b]|.
        for (size_t b = 0; b < n; ++b) {
            auto *v = widths.data() + b * n;
            budget.charge(edges[b].size());
            for (auto it = edges[b].rbegin(); it != edges[b].rend(); ++it) v[it->lo] += v[it->hi];
        }
        return true;
    }

    // F=(x,y) and G=(a,b) are upsets of Q times a two-chain. An
    // intermediate upset (t,u) needs x <= t <= a and t union y <= u <= b.
    // For a fixed b, zeta-transform the number of choices of u over t.
    // All values fit in 24 bits by max_pairs. A sum of at most 2^13
    // squares fits in 61 bits. Accumulate different b's with GMP.
    mpz_class squares(unsigned x, unsigned y, Budget &budget) const {
        unsigned n = sets.size();
        std::vector<uint32_t> v(n);
        std::vector<uint16_t> join(n);
        budget.charge(2 * n);
        for (auto t : up[x]) join[t] = index.at(sets[t] | sets[y]);
        mpz_class sum = 0;
        for (auto b : up[y]) {
            budget.charge(2 * down[b].size() + edges[b].size());
            auto *w = widths.data() + b * n;
            for (auto t : down[b]) v[t] = (sets[t] & sets[x]) == sets[x] ? w[join[t]] : 0;
            for (auto [i,j] : edges[b]) v[j] += v[i];
            uint64_t subtotal = 0;
            for (auto a : down[b]) subtotal += uint64_t(v[a]) * v[a];
            sum += circuit::integer(subtotal);
        }
        return sum;
    }

    // A model has four slices F,A,B,G over the last two axes. For
    // fixed F and G, A and B are independently in [F,G]. Coordinate
    // swaps generate orbits of F with identical sums over all G.
    mpz_class run(Budget &budget) const {
        unsigned n = sets.size();
        std::vector<bool> seen(n * n);
        std::vector<Pair> orbit;
        mpz_class total = 0;
        for (uint16_t y = 0; y < n; ++y) for (auto x : down[y]) {
            if (seen[y * n + x]) continue;
            seen[y * n + x] = true;
            orbit.clear();
            orbit.push_back({x,y});
            Pair best{x,y};
            for (size_t i = 0; i < orbit.size(); ++i) {
                auto p = orbit[i];
                if (up[p.hi].size() < up[best.hi].size()) best = p;
                budget.charge(1 + 8 * std::bit_width(bits / base));
                for (unsigned d = base; d < bits; d *= 2) {
                    // Exchange the final coordinate with the one of stride d.
                    Mask high = 0;
                    for (unsigned k = d; k < bits; k += 2*d) high |= ((Mask(1) << d) - 1) << k;
                    Mask a = sets[p.lo], b = sets[p.hi];
                    Mask diff = (a ^ (b << d)) & high;
                    auto lo = index.at(a ^ diff), hi = index.at(b ^ (diff >> d));
                    if (!seen[hi * n + lo]) {
                        seen[hi * n + lo] = true;
                        orbit.push_back({lo,hi});
                    }
                }
            }
            total += squares(best.lo, best.hi, budget) * static_cast<unsigned long>(orbit.size());
        }
        return total;
    }
};

template<class Rows>
std::optional<mpz_class> count(unsigned n, const Rows &rows, Budget &budget) try {
    budget.charge();
    // Three two-chain factors and a 32-bit representation of the remaining order.
    if (!n || n % 8 || n > 8 * 32 || rows.size() < n - 1 || rows.size() > size_t(n) * n) return {};
    auto le = closure(n, rows, budget);
    Table table;
    if (le.empty() || !table.prepare(std::move(le), budget)) return {};
    return table.run(budget);
} catch (const circuit::OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::upsets
