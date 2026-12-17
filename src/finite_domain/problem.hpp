// SPDX-License-Identifier: MIT
#pragma once

#include "count.hpp"

#include <array>
#include <bit>
#include <bitset>

namespace GanakInt::finite_domain {

using Word = uint64_t;
constexpr int max_domains = 256;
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

struct Budget {
    Deadline end;
    std::optional<uint64_t> node_limit;
    unsigned work = 0;

    void check() const {
        if (std::chrono::steady_clock::now() >= end)
            throw BudgetExceeded{};
    }

    void tick(unsigned amount = 1) {
        work += amount;
        if (work >= 8192) {
            work = 0;
            check();
        }
    }

    void visit(uint64_t &nodes) {
        if (node_limit) {
            if (*node_limit == 0)
                throw BudgetExceeded{};
            --*node_limit;
        }
        if ((++nodes & 255) == 0)
            check();
    }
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
