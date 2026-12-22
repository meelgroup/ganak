// SPDX-License-Identifier: MIT

// Count proofs for circuits with few inputs: the interface of forward_proof.cpp,
// one of the provers that `ganak --certify` tries without --compile.

#pragma once
#include "affine_proof.hpp"

namespace GanakInt::circuit {

// The clauses are those of the file, in order.
std::optional<CountProof> prove_forward(const Formula &formula, Budget &budget, std::string &detail);

} // namespace GanakInt::circuit
