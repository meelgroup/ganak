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
    // With weights: those of the variables of `formula`, and the factor of the
    // fixed and the free weighted variables. `free` then counts the plain ones.
    Weights weights;
    mpz_class factor = 1;
};
// With a projection, keep visible definitions, remap visible roots in place and
// count only unused visible roots in free. Indices in the mask are one-based.
// With weights, the weighted count of the input is that of `formula` times
// 2^free times `factor`. A merged literal gives its weights to the literal
// that stays, and a weighted variable is never removed as a definition.
Simplified simplify(const Formula &input, Budget &budget, Projection *visible = nullptr,
                    const Weights *weights = nullptr);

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
