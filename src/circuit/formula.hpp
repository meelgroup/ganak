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

// Thrown when the budget is spent. The whole attempt is then discarded.
struct OutOfBudget {};

// A work budget, not a clock: callers charge roughly one unit per
// elementary step, so the same input and limit always give the same
// outcome, on any machine and under any load.
class Budget {
    uint64_t limit, spent = 0;

public:
    explicit Budget(uint64_t units) : limit(units) {}
    uint64_t used() const { return spent; }
    void charge(uint64_t units = 1) {
        spent += units;
        if (spent > limit)
            throw OutOfBudget{};
    }
};

} // namespace GanakInt::circuit
