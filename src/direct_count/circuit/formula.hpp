// SPDX-License-Identifier: MIT
#pragma once

#include "count.hpp"

#include <algorithm>
#include <cstdint>
#include <new>

namespace GanakInt::circuit {

inline int var_of(int literal) {
    return literal < 0 ? -literal : literal;
}

// For range-checked DIMACS input. Reuse an initially zero n+1 scratch
// vector. Keep empty clauses (contradictions), discard only tautologies.
inline bool normalize_clause(Clause &row, std::vector<int> &marks, bool sort = true) {
    size_t kept = 0;
    bool tautology = false;
    for (int lit : row) {
        int &marked = marks[var_of(lit)];
        if (marked == -lit) {
            tautology = true;
            break;
        }
        if (!marked) {
            marked = lit;
            row[kept++] = lit;
        }
    }
    row.resize(kept);
    for (int lit : row) marks[var_of(lit)] = 0;
    if (tautology) return false;
    if (sort) std::sort(row.begin(), row.end(), [](int a, int b) { return var_of(a) < var_of(b); });
    return true;
}

// Clauses over the variables 1..n. Every variable counts, so the model
// count of a formula without clauses is 2^n.
struct Formula {
    unsigned n = 0;
    Clauses clauses;
};

// Integer weights of the two literals of each variable, one-based. The
// weighted count of a formula is the sum over its models of the product
// of the weights of their literals. A plain variable has the weights 1
// and 1. Any weight may be zero or negative.
struct Weights {
    std::vector<mpz_class> pos, neg;
    std::vector<uint8_t> weighted; // not plain

    Weights() = default;
    explicit Weights(unsigned n) : pos(n + 1, 1), neg(n + 1, 1), weighted(n + 1, 0) {}
    void set(unsigned v, mpz_class positive, mpz_class negative) {
        pos[v] = std::move(positive);
        neg[v] = std::move(negative);
        weighted[v] = pos[v] != 1 || neg[v] != 1;
    }
    bool any() const { return std::find(weighted.begin(), weighted.end(), 1) != weighted.end(); }
};

inline mpz_class integer(uint64_t value) {
    mpz_class out;
    mpz_import(out.get_mpz_t(), 1, 1, sizeof(value), 0, 0, &value);
    return out;
}

// Thrown when the budget is spent. The whole attempt is then discarded.
struct OutOfBudget {};

// Every route and retry charges one shared allowance. Subtract first
// to detect an overrun even at the largest uint64_t limit.
class Budget {
    uint64_t limit, spent = 0;

  public:
    explicit Budget(uint64_t units) : limit(units) {}
    Budget(const Budget &) = delete;
    Budget &operator=(const Budget &) = delete;
    uint64_t used() const { return spent; }
    uint64_t remaining() const { return limit - spent; }
    void cap(uint64_t units) { limit = spent + std::min(units, remaining()); }
    // Narrow the limit for one attempt. Nesting and exceptions restore
    // only the ceiling. All work, including a failed trial, stays charged.
    template <class F> auto limited(uint64_t units, F attempt) {
        struct Restore {
            uint64_t &limit;
            const uint64_t saved;
            ~Restore() { limit = saved; }
        } restore{limit, limit};
        cap(units);
        return attempt(*this);
    }
    void charge(uint64_t units = 1) {
        if (units > limit - spent) {
            spent = limit;
            throw OutOfBudget{};
        }
        spent += units;
    }
};

// Stand-alone entry points translate exhausted work into a decline. Nested
// calls take a Budget& directly, so callers can share and limit retries.
template <class F>
std::optional<mpz_class> with_budget(uint64_t limit, std::string &detail, uint64_t *work_used, F run) {
    Budget budget(limit);
    std::optional<mpz_class> result;
    detail.clear();
    try {
        result = run(budget);
    } catch (const OutOfBudget &) {
        detail = "work limit";
    } catch (const std::bad_alloc &) {
        detail.clear();
    }
    if (work_used) *work_used = budget.used();
    return result;
}

} // namespace GanakInt::circuit
