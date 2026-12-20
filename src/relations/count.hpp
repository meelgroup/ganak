// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"

namespace GanakInt::relations {

// Whole-formula, ordinary unweighted counting. All variables must be present.
// A decline makes no change to the caller's CNF.
std::optional<mpz_class> count(unsigned n, const circuit::Clauses& rows,
                               circuit::Budget& budget, std::string& detail);

} // namespace GanakInt::relations
