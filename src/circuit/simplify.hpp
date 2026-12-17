// SPDX-License-Identifier: MIT
#pragma once

#include "formula.hpp"

namespace GanakInt::circuit {

// The formula with unit clauses propagated, literals on cycles of binary
// implications merged and duplicate clauses removed, renumbered so that every variable occurs.
// Its model count times 2^free equals that of the input. The steps are
// bijections on models, apart from the free variables, which no longer
// occur, and the fixed ones, which have one value in every model.
struct Simplified {
    Formula formula;
    unsigned free = 0;
    bool unsatisfiable = false;
};
Simplified simplify(const Formula &input, Budget &budget);

// The connected components of a formula, each renumbered densely, ordered
// by decreasing size. A formula is the product of its components times
// 2^n for its n variables that occur in no clause.
std::vector<Formula> components(const Formula &formula, unsigned &unused);

} // namespace GanakInt::circuit
