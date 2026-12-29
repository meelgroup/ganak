// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/count.hpp"

namespace GanakInt::finite_domain {

using circuit::Clauses;
using Result = std::optional<mpz_class>;

// Larger inputs are declined before any work. Works for any container of
// clauses that have size(), so callers can check before converting.
template <class ClauseList> bool within_limits(unsigned variables, const ClauseList &clauses,
                                               unsigned max_width = 128) {
    constexpr unsigned max_variables = 32768, max_clauses = 1000000;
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

Result count_cnf(unsigned variables, Clauses clauses, circuit::Budget &budget, std::string &detail);

// Every Boolean variable, including unconstrained ones, contributes to the
// count. Literals are signed and one-based. Declining leaves the input intact.
// work_limit bounds the work in deterministic units (about 10 ns each, see
// README.md), so whether an input is counted does not depend on the machine.
Result count_cnf(unsigned variables, Clauses clauses, uint64_t work_limit, std::string &detail,
                 uint64_t *work_used = nullptr);

} // namespace GanakInt::finite_domain
