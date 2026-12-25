// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include "problem.hpp"

namespace GanakInt::labels {

// Exact unweighted counts, no projection. Nullopt declines. As with other
// nested routes, exhaustion of the shared budget propagates OutOfBudget.
std::optional<mpz_class> count_decoded(const Problem &, circuit::Budget &, std::string &detail);
std::optional<mpz_class> count(unsigned n, const circuit::Clauses &, circuit::Budget &, std::string &detail);

} // namespace GanakInt::labels
