// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/formula.hpp"

namespace GanakInt::elimination {

// Ordinary unweighted #SAT. All declared variables count, including absent ones.
std::optional<mpz_class> count(unsigned n, const circuit::Clauses &rows, circuit::Budget &budget,
                               std::string &detail);

} // namespace GanakInt::elimination
