// SPDX-License-Identifier: MIT
#pragma once
#include "circuit/affine_proof.hpp"

namespace GanakInt::placement {

// Counts a labeled exact cover (placement_count.hpp) and proves it by
// branching on variables, with one lemma per residual problem that recurs, up
// to renaming. Declines what placement::decode() declines and proofs of more
// than about 1 GB.
std::optional<circuit::CountProof> prove_placement(const circuit::Formula &formula, circuit::Budget &budget,
                                                   std::string &detail);

} // namespace GanakInt::placement
