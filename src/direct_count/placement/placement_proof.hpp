// SPDX-License-Identifier: MIT

// Count proofs for labeled exact covers, such as Latin squares: the interface of placement_proof.cpp,
// one of the provers that `ganak --certify` tries without --compile.

#pragma once
#include "../circuit/affine_proof.hpp"

namespace GanakInt::placement {

// The clauses are those of the file, in order.
std::optional<circuit::CountProof> prove_placement(const circuit::Formula &formula, circuit::Budget &budget,
                                                   std::string &detail);

} // namespace GanakInt::placement
