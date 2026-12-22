// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"

#include <cstddef>

namespace GanakInt::relations {

inline constexpr bool within_limits(unsigned n, std::size_t num_clauses) {
    return n >= 4 && n <= 4096 && num_clauses <= 100000;
}

// Whole-formula, ordinary unweighted counting. All variables must be present.
// A decline makes no change to the caller's CNF.
std::optional<mpz_class> count(unsigned n, const circuit::Clauses& rows,
                               circuit::Budget& budget, std::string& detail);

} // namespace GanakInt::relations
