// SPDX-License-Identifier: MIT

// Count proofs for systems of parity equations: the interface of affine_proof.cpp, one of the provers that
// `ganak --certify` tries without --compile. Also has CountProof, which all of these provers return.

#pragma once
#include "formula.hpp"

namespace GanakInt::circuit {

struct CountProof {
    mpz_class count; // computed from the proof's own tree
    std::string text; // spec-count-proof.md
};

// Counts by parity equations and proves it. The clauses are those of the file,
// in order: tautologies and repeated literals are fine.
std::optional<CountProof> prove_affine(const Formula &formula, Budget &budget, std::string &detail);

} // namespace GanakInt::circuit
