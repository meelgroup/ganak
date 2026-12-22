// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/affine_proof.hpp"

namespace GanakInt::count_proof {

// Counts by conditioning with reuse of components, sums out tables where that is cheap, and
// proves it. For any CNF, but declines when the budget or the space is used up.
std::optional<circuit::CountProof> prove_search(const circuit::Formula &formula, circuit::Budget &budget,
                                                std::string &detail);

} // namespace GanakInt::count_proof
