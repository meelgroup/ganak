// SPDX-License-Identifier: MIT
#pragma once

#include "count.hpp"

#include <cstdint>

namespace GanakInt::circuit {

inline int var_of(int literal) { return literal < 0 ? -literal : literal; }

// Clauses over the variables 1..n. Every variable counts, so the model
// count of a formula without clauses is 2^n.
struct Formula {
    unsigned n = 0;
    Clauses clauses;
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
    void charge(uint64_t units = 1) {
        if (units > limit - spent) {
            spent = limit;
            throw OutOfBudget{};
        }
        spent += units;
    }
};

} // namespace GanakInt::circuit
