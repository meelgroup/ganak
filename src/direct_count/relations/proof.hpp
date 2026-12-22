// SPDX-License-Identifier: MIT

// Count proofs for label systems, rows that choose labels with conflicts between equal labels: the interface
// of proof.cpp, one of the provers that `ganak --certify` tries without --compile.

#pragma once
#include "../circuit/affine_proof.hpp"

namespace GanakInt::relations {

// The clauses are those of the file, in order.
std::optional<circuit::CountProof> prove_relations(const circuit::Formula &formula, circuit::Budget &budget,
                                                   std::string &detail);

} // namespace GanakInt::relations
