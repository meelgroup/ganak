// SPDX-License-Identifier: MIT
#pragma once

#include "formula.hpp"

namespace GanakInt::circuit {

// Each method counts one connected, simplified formula, or declines with
// nullopt. `detail` describes what was recognized. A method may throw
// OutOfBudget.

// Complete parity families become equations over GF(2). The remaining
// clauses are counted over the solution space of those equations.
std::optional<mpz_class> count_affine(const Formula &formula, Budget &budget, std::string &detail);

// Recovers gates whose clauses define their output, and counts the leaf
// assignments that satisfy the remaining clauses. The limits bound memory
// and the work spent before trying the next approach; tests shrink them.
struct CircuitLimits {
    size_t bdd_nodes = size_t(1) << 21;     // per BDD
    uint64_t total_nodes = 6000000; // all BDDs of one formula, which bounds a decline
    uint64_t enumerated = 1 << 21;  // X models enumerated per cut
    uint64_t sum_work = 4000000000; // frontier groups times coupling BDD nodes
    uint64_t group_bytes = uint64_t(1) << 29;
    int cut_sizes = 3; // support sizes tried as cut thresholds
    size_t max_leaves = 1024;
};
std::optional<mpz_class> count_circuit(const Formula &formula, Budget &budget, std::string &detail,
                                       const CircuitLimits &limits = {});

// Whole, unprojected formula before simplification, including any units.
std::optional<mpz_class> count_conditioned(const Formula &formula, Budget &budget,
                                           std::string &detail, CircuitLimits limits = {});

} // namespace GanakInt::circuit
