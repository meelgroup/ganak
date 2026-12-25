// SPDX-License-Identifier: MIT
#pragma once
#include "formula.hpp"

namespace GanakInt::circuit {

// Collapse nested definitions in disjoint rounds. Each round sees only
// the output of the previous one. A visible output is never substituted.
std::optional<Formula> inline_disjunction_tree(unsigned n, const Clauses &clauses, Budget &budget,
                                               Projection *visible = nullptr);

} // namespace GanakInt::circuit
