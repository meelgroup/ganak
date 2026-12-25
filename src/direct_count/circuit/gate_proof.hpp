// SPDX-License-Identifier: MIT

// Removes gates whose output nothing uses, with a proof line for it: the interface of gate_proof.cpp.
// A step that circuit provers start with, not a prover of its own.

#pragma once
#include "../count_proof/problem.hpp"
#include "affine_forms.hpp"
#include "formula.hpp"

namespace GanakInt::circuit {

// What the checker's rules work on: variables to count over
// and constraints, in the checker's order. Constraints are normalized: no constant
// form, no form twice or with its flip, ascending variables.
using Problem = count_proof::ProblemOf<Disjunction>;

// Removes the variables that the others determine and that occur in their
// definition only, until none is left. The count stays the same. Appends the proof
// line, if there are any, to `text`, and returns their number. If the budget runs
// out, it throws, and `text` and `problem` are to be discarded.
size_t remove_unused(Problem &problem, Budget &budget, std::string &text);

} // namespace GanakInt::circuit
