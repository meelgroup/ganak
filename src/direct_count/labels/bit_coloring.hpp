// SPDX-License-Identifier: MIT
#pragma once

#include "incidence.hpp"
#include <array>
#include <bit>
#include <map>

namespace GanakInt::labels::binary {

// Exact four-coloring on vertices encoded by pairs of Boolean variables.
// Use three words per set to propagate all neighbors in one operation.
constexpr unsigned capacity = 192;
struct Bits {
    uint64_t a[3]{};
    void set(unsigned i) { a[i / 64] |= uint64_t(1) << (i % 64); }
    void reset(unsigned i) { a[i / 64] &= ~(uint64_t(1) << (i % 64)); }
    bool has(unsigned i) const { return a[i / 64] & (uint64_t(1) << (i % 64)); }
    unsigned count() const { return std::popcount(a[0]) + std::popcount(a[1]) + std::popcount(a[2]); }
    bool any() const { return a[0] | a[1] | a[2]; }
    unsigned first() const {
        if (a[0]) return std::countr_zero(a[0]);
        if (a[1]) return 64 + std::countr_zero(a[1]);
        return 128 + std::countr_zero(a[2]);
    }
    Bits operator|(Bits b) const { return {{a[0] | b.a[0], a[1] | b.a[1], a[2] | b.a[2]}}; }
    Bits operator&(Bits b) const { return {{a[0] & b.a[0], a[1] & b.a[1], a[2] & b.a[2]}}; }
    Bits operator~() const { return {{~a[0], ~a[1], ~a[2]}}; }
};

using Graph = std::array<Bits, capacity>;

struct Domains {
    Bits d[4], live;
    bool assign(unsigned i, unsigned c, const Graph &edges) {
        Bits todo;
        for (;;) {
            live.reset(i);
            Bits lost = live & d[c] & edges[i];
            d[c] = d[c] & ~lost;
            // Affected neighbors need one of the three other colors.
            Bits x = d[c ^ 1], y = d[c ^ 2], z = d[c ^ 3];
            if ((lost & ~(x | y | z)).any()) return false;
            todo = todo | (lost & ~((x & y) | ((x | y) & z)));
            if (!todo.any()) return true;
            i = todo.first();
            todo.reset(i);
            c = d[0].has(i) ? 0 : d[1].has(i) ? 1 : d[2].has(i) ? 2 : 3;
        }
    }

    unsigned best(const Graph &edges) const {
        Bits s = d[0] & d[1], t = d[2] & d[3], u = d[0] | d[1], v = d[2] | d[3];
        Bits pairs = live & ~((s & v) | (t & u)), restricted = live & ~(s & t);
        Bits candidates = pairs.any() ? pairs : restricted;
        if (!candidates.any()) return live.first();
        unsigned pick = 0, score = 0;
        for (unsigned k = 0; k < 3; ++k)
            for (uint64_t a = candidates.a[k]; a; a &= a - 1) {
                unsigned i = std::countr_zero(a) + 64 * k;
                unsigned sc = 1 + (edges[i] & pairs).count() * 3 + (edges[i] & restricted).count();
                if (sc > score) {
                    score = sc;
                    pick = i;
                }
            }
        return pick;
    }
};

struct Counter {
    const Graph &edges;
    circuit::Budget &budget;
    uint64_t nodes = 0, leaves = 0;

    // Always use colors in order of first appearance. Forced moves can
    // introduce only the fourth color, when all permutations are fixed.
    // The local node cap also proves the leaf accumulator fits uint64_t.
    void visit(const Domains &state, unsigned used) {
        decoder::check(++nodes <= 16000000000ULL);
        budget.charge();
        if (!state.live.any()) {
            leaves += used >= 3 ? 24 : used == 2 ? 12 : 4;
            return;
        }
        unsigned v = state.best(edges);
        for (unsigned c = 0; c <= used && c < 4; ++c)
            if (state.d[c].has(v)) {
                Domains child = state;
                if (child.assign(v, c, edges)) visit(child, std::max(used, c + 1));
            }
    }
};

// Group variables by identical clause incidence. Each row pair must forbid
// precisely four assignments. Their four column patterns tell us which
// bits are equal (or inverted) when the endpoint colors coincide.
template <class Rows>
std::optional<mpz_class> count(unsigned n, const Rows &input, circuit::Budget &budget, std::string &detail) {
    using decoder::check;
    if (!n || n % 2 || n > 2 * capacity || input.empty() || input.size() > 200000) return {};
    try {
        std::vector<decoder::List> occurrences(n);
        unsigned serial = 0;
        for (const auto &c : input) {
            budget.charge(8);
            check(c.size() == 4);
            ++serial;
            for (auto x : c) {
                auto &v = occurrences[decoder::index(x, n) / 2];
                check(v.empty() || v.back() != serial);
                v.push_back(serial);
            }
        }
        budget.charge(8 * n + input.size() * 36);
        std::map<decoder::List, decoder::List> groups;
        for (unsigned v = 0; v < n; ++v)
            if (!occurrences[v].empty()) groups[occurrences[v]].push_back(v);
        std::vector<std::array<unsigned, 2>> pairs;
        decoder::List owner(n, n);
        for (const auto &[pattern, vars] : groups) {
            check(vars.size() == 2);
            for (auto v : vars) owner[v] = pairs.size();
            pairs.push_back({vars[0], vars[1]});
        }
        std::map<std::pair<unsigned, unsigned>, unsigned> forbidden;
        for (const auto &c : input) {
            unsigned i = owner[decoder::index(c[0], n) / 2], j = i;
            for (auto x : c) {
                unsigned v = owner[decoder::index(x, n) / 2];
                if (v != i) j = v;
            }
            check(i != j);
            if (i > j) std::swap(i, j);
            unsigned assignment = 0;
            for (auto x : c) {
                unsigned lit = decoder::index(x, n), v = lit / 2, u = owner[v];
                check(u == i || u == j);
                unsigned bit = 2 * (u == j) + (pairs[u][1] == v);
                assignment |= (lit & 1) << bit;
            }
            forbidden[{i, j}] |= 1u << assignment;
        }
        Graph edges{};
        circuit::DisjointSets signs(2 * n);
        for (auto [edge, mask] : forbidden) {
            auto [i, j] = edge;
            check(std::popcount(mask) == 4);
            unsigned columns[4]{};
            for (unsigned a = mask; a; a &= a - 1) {
                unsigned f = std::countr_zero(a);
                for (unsigned k = 0; k < 4; ++k) columns[k] = columns[k] * 2 + ((f >> k) & 1);
            }
            for (unsigned k = 0; k < 4; ++k) {
                check(std::popcount(columns[k]) == 2);
                check(columns[k] != columns[k ^ 1] && (columns[k] ^ columns[k ^ 1]) != 15);
            }
            for (unsigned k = 0; k < 2; ++k) {
                unsigned t = 0;
                while (t < 2 && columns[k] != columns[t + 2] && (columns[k] ^ columns[t + 2]) != 15) ++t;
                check(t < 2);
                unsigned x = 2 * pairs[i][k], y = 2 * pairs[j][t] + (columns[k] != columns[t + 2]);
                signs.join(x, y);
                signs.join(x ^ 1, y ^ 1);
            }
            edges[i].set(j);
            edges[j].set(i);
        }
        // In each connected component the two signed bit classes must
        // stay independent and consistent along every cycle.
        Bits remaining;
        for (unsigned i = 0; i < pairs.size(); ++i) {
            unsigned x = 2 * pairs[i][0], y = 2 * pairs[i][1];
            check(signs.find(x) != signs.find(x ^ 1) && signs.find(y) != signs.find(y ^ 1));
            check(signs.find(x) != signs.find(y) && signs.find(x) != signs.find(y ^ 1));
            remaining.set(i);
        }
        mpz_class answer = mpz_class(1) << (n - 2 * pairs.size());
        Counter counter{edges, budget};
        while (remaining.any()) {
            Domains state;
            Bits todo;
            todo.set(remaining.first());
            while (todo.any()) {
                unsigned i = todo.first();
                remaining.reset(i);
                todo.reset(i);
                state.live.set(i);
                todo = todo | (edges[i] & remaining);
            }
            for (auto &mask : state.d) mask = state.live;
            counter.leaves = 0;
            counter.visit(state, 0);
            answer *= circuit::integer(counter.leaves);
            if (!answer) break;
        }
        detail = "binary coloring nodes=" + std::to_string(counter.nodes);
        return answer;
    } catch (const decoder::Miss &) {
        return {};
    }
}

} // namespace GanakInt::labels::binary
