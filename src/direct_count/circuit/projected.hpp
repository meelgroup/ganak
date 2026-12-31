// SPDX-License-Identifier: MIT
#pragma once

#include "formula.hpp"

namespace GanakInt::circuit {

// Counts assignments to the one-based marked variables that have at least
// one extension. A decline leaves the input untouched for ordinary search.
std::optional<mpz_class> count_projected(unsigned variables, const Clauses &clauses,
                                         const Projection &visible, Budget &budget, std::string &detail);

// A second variable order for a single factor with few hidden roots.
std::optional<mpz_class> count_grouped_projection(unsigned variables, const Clauses &clauses,
                                                 const Projection &visible, Budget &budget, std::string &detail);

} // namespace GanakInt::circuit
