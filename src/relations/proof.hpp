// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/affine_proof.hpp"

namespace GanakInt::relations {

// Counts label systems (rows that choose labels, conflicts between equal labels)
// by branching on how many of a row's interchangeable labels it has, and proves it.
std::optional<circuit::CountProof> prove_relations(const circuit::Formula &formula, circuit::Budget &budget,
                                                   std::string &detail);

} // namespace GanakInt::relations
