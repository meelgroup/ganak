// SPDX-License-Identifier: MIT
#pragma once
#include "formula.hpp"

namespace GanakInt::circuit {

// On raw DIMACS literals, before propagation or SCCs can obscure gate clauses.
// The result still counts every surviving variable, even absent variables.
// Returns nullopt if no such definition is found.
std::optional<Formula> inline_disjunctions(unsigned n, const Clauses &clauses, Budget &budget,
                                           std::vector<uint8_t> *visible = nullptr);

// Collapse nested definitions in disjoint rounds. Each round sees only
// the output of the previous one. A visible output is never substituted.
std::optional<Formula> inline_disjunction_tree(unsigned n, const Clauses &clauses, Budget &budget,
                                               Projection *visible = nullptr);

} // namespace GanakInt::circuit
