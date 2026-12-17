// SPDX-License-Identifier: MIT
#pragma once

#include "simplify.hpp"

namespace GanakInt::circuit {

// Counts assignments to the one-based marked variables that have at least
// one extension. A decline leaves the input untouched for ordinary search.
std::optional<mpz_class> count_projected(unsigned variables, const Clauses &clauses,
                                         const Projection &visible, Budget &budget, std::string &detail);

} // namespace GanakInt::circuit
