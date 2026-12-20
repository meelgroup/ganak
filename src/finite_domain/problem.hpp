// SPDX-License-Identifier: MIT
#pragma once

#include "count.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>

namespace GanakInt::finite_domain {

using Word = uint64_t;
constexpr int max_domains = 256;
// A domain stores its labels as the bits of one Word.
constexpr int max_labels = 64;
using Domains = std::array<Word, max_domains>;
using Set = std::bitset<max_domains>;
struct Unsupported {};
struct BudgetExceeded {};

inline void require(bool condition) {
    if (!condition)
        throw Unsupported{};
}

inline Word bit(int index) { return Word{1} << index; }

inline Word low(int count) { return count == 64 ? ~Word{0} : bit(count) - 1; }

// Requires a nonempty mask.
inline int take(Word &mask) {
    const int first = std::countr_zero(mask);
    mask &= mask - 1;
    return first;
}

// A work budget, not a clock: every step charges a cost roughly
// proportional to its running time, so the same input and limit always give
// the same outcome, on any machine and under any load.
struct Budget {
    uint64_t limit;
    uint64_t used = 0;

    void tick(uint64_t amount = 1) {
        if (amount > limit - used) {
            used = limit;
            throw BudgetExceeded{};
        }
        used += amount;
    }

    void visit(uint64_t &nodes, uint64_t cost) {
        ++nodes;
        tick(cost);
    }

    // Allow at most this much further work.
    void cap(uint64_t remaining) { limit = used + std::min(limit - used, remaining); }
};

inline mpz_class as_integer(Word value) {
    // GMP unsigned long can be narrower than a domain mask.
    mpz_class result;
    mpz_import(result.get_mpz_t(), 1, 1, sizeof(value), 0, 0, &value);
    return result;
}

// Rows store forbidden labels, one mask per possible source value.
struct Problem {
    int n = 0, free_vars = 0;
    Domains domain{};
    std::vector<std::vector<std::vector<Word>>> row;
    std::vector<std::vector<int>> adj;
    void init(int size) {
        require(size > 0 && size <= max_domains);
        n = size;
        row.assign(n, std::vector<std::vector<Word>>(n));
        adj.resize(n);
    }
    void exclude(int u, Word a, int v, Word b) {
        if (u == v) {
            domain[u] &= ~(a & b);
            return;
        }
        if (!a || !b)
            return;
        auto &f = row[u][v];
        auto &r = row[v][u];
        if (f.empty()) {
            f.resize(64);
            r.resize(64);
            adj[u].push_back(v);
            adj[v].push_back(u);
        }
        for (Word s = a; s;)
            f[take(s)] |= b;
        for (Word s = b; s;)
            r[take(s)] |= a;
    }
};

Problem lift(unsigned variables, const Clauses &clauses, Budget &budget, std::string &detail);
mpz_class order_orbits(Problem &problem, Budget &budget, std::string &detail);
mpz_class count_small_domains(const Problem &problem, Budget &budget, std::string &detail);

} // namespace GanakInt::finite_domain
