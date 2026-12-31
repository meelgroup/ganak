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
// With a projection and a successful simplification, image maps each
// variable to its signed new representative or zero if it disappeared.
Simplified simplify(const Formula &input, Budget &budget, Projection *visible = nullptr, Clause *image = nullptr);

// Keep the original visible names and signs, including fixed and aliased
// coordinates. Suitable for unioning several projected relations.
Simplified simplify_preserving_projection(unsigned n, Clauses rows, const Projection &visible, Budget &budget);

// Collapse signed copies certified by complementary binary clauses.
// Retain all other constraints, including units, and one counted bit
// per equivalence class, even a class that disappears from all clauses.
// Returns no formula if there is no useful, consistent contraction.
std::optional<Formula> coalesce_aliases(unsigned n, const Clauses &rows, Budget &budget);

// Split a validated formula with nonempty clauses. On a clause cut, pins
// are the units falsifying that component's fragment of the removed clause.
struct Component : Formula {
    Clause pins;
};
// If requested, sources[block][local] gives the input variable for each
// one-based local index. Unused variables appear in no block.
using ComponentSources = std::vector<std::vector<unsigned>>;
std::vector<Component> partition(unsigned variables, const Clauses &clauses, unsigned &unused,
                                 Budget &budget, std::optional<unsigned> cut = {},
                                 ComponentSources *sources = nullptr);

// Count large components first to detect unsupported structure early.
std::vector<Component> components(const Formula &formula, unsigned &unused, Budget &budget);

} // namespace GanakInt::circuit
