// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/affine_proof.hpp"

namespace GanakInt::finite_domain {

// Counts by branching on groups of variables of which one is true (the label of a vertex, a cell,
// ..), and proves it. Subproblems that are the same up to a permutation of variables and signs
// are one lemma. The clauses are those of the file.
std::optional<circuit::CountProof> prove_labels(const circuit::Formula &formula, circuit::Budget &budget,
                                                std::string &detail);

} // namespace GanakInt::finite_domain
