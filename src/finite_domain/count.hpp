// SPDX-License-Identifier: MIT
#pragma once

#include <chrono>
#include <gmpxx.h>
#include <optional>
#include <string>
#include <vector>

namespace GanakInt::color {
struct Coloring;
}

namespace GanakInt::finite_domain {

using Clauses = std::vector<std::vector<int>>;
using Deadline = std::chrono::steady_clock::time_point;
using Result = std::optional<mpz_class>;

// Larger inputs are declined before any work. Works for any container of
// clauses that have size(), so callers can check before converting.
template <class ClauseList> bool within_limits(unsigned variables, const ClauseList &clauses) {
    constexpr unsigned max_variables = 32768, max_clauses = 1000000, max_width = 128;
    constexpr size_t max_literals = 3000000;
    if (variables > max_variables || clauses.size() > max_clauses)
        return false;
    size_t literals = 0;
    for (const auto &clause : clauses) {
        literals += clause.size();
        if (clause.size() > max_width || literals > max_literals)
            return false;
    }
    return true;
}

// Every Boolean variable, including unconstrained ones, contributes to the
// count. Literals are signed and one-based. Declining leaves the input intact.
Result count_cnf(unsigned variables, Clauses clauses, Deadline deadline, std::string &detail);

// The coloring decoder has already proved that Boolean assignments
// correspond bijectively to labelled colorings of this graph.
Result count_coloring(const color::Coloring &coloring, Deadline deadline);

} // namespace GanakInt::finite_domain
