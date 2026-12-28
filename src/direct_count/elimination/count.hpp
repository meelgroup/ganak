// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/formula.hpp"

namespace GanakInt::elimination {

enum class Branching { incidence, reduction };

// Ordinary unweighted #SAT. All declared variables count, including absent ones.
std::optional<mpz_class> count(unsigned n, const circuit::Clauses &rows, circuit::Budget &budget,
                               std::string &detail, Branching order = Branching::incidence);

} // namespace GanakInt::elimination
