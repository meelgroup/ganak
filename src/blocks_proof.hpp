// SPDX-License-Identifier: MIT
#pragma once
#include "circuit/affine_proof.hpp"

namespace GanakInt::selector {

// Counts blocks of variables that share only a few clauses of selectors, and proves it (line `i`).
std::optional<circuit::CountProof> prove_blocks(const circuit::Formula &formula, circuit::Budget &budget,
                                                std::string &detail);

} // namespace GanakInt::selector
