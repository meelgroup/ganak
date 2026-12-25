// SPDX-License-Identifier: MIT

// Count proofs for blocks of variables that share only a few clauses: the interface of
// blocks_proof.cpp, one of the provers that `ganak --certify` tries without --compile.

#pragma once
#include "../circuit/affine_proof.hpp"

namespace GanakInt::selector {

// The clauses are those of the file, in order.
std::optional<circuit::CountProof> prove_blocks(const circuit::Formula &formula, circuit::Budget &budget,
                                                std::string &detail);

} // namespace GanakInt::selector
