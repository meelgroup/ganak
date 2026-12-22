// SPDX-License-Identifier: MIT

// Count proofs for problems that give each vertex or cell one label: the interface of proof.cpp,
// one of the provers that `ganak --certify` tries without --compile.

#pragma once
#include "../circuit/affine_proof.hpp"

namespace GanakInt::finite_domain {

// The clauses are those of the file, in order.
std::optional<circuit::CountProof> prove_labels(const circuit::Formula &formula, circuit::Budget &budget,
                                                std::string &detail);

} // namespace GanakInt::finite_domain
