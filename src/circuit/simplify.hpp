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
// With a projection, keep visible definitions, remap visible roots in place and
// count only unused visible roots in free. Indices in the mask are one-based.
Simplified simplify(const Formula &input, Budget &budget, Projection *visible = nullptr);

// Split a validated formula with nonempty clauses. On a clause cut, pins
// are the units falsifying that component's fragment of the removed clause.
struct Component : Formula {
    Clause pins;
};
std::vector<Component> partition(unsigned variables, const Clauses &clauses, unsigned &unused,
                                 Budget &budget, std::optional<unsigned> cut = {});

// Count large components first to detect unsupported structure early.
std::vector<Component> components(const Formula &formula, unsigned &unused, Budget &budget);

} // namespace GanakInt::circuit
