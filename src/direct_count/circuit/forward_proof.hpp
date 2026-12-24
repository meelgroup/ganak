// SPDX-License-Identifier: MIT

// Count proofs for circuits: the interface of forward_proof.cpp, for few inputs, and join_proof.cpp, for more,
// two of the provers that `ganak --certify` tries without --compile.

#pragma once
#include "affine_proof.hpp"

namespace GanakInt::circuit {

// The clauses are those of the file, in order.
std::optional<CountProof> prove_forward(const Formula &formula, Budget &budget, std::string &detail);
// The variables in `inputs`, if given, are inputs of the circuit.
std::optional<CountProof> prove_join(const Formula &formula, const Projection *inputs, Budget &budget, std::string &detail);

} // namespace GanakInt::circuit
