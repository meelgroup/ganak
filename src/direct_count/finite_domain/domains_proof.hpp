// SPDX-License-Identifier: MIT

// Count proofs for one-hot domains with pairs of values that exclude each other: the interface of
// domains_proof.cpp, one of the provers that `ganak --certify` tries without --compile.

#pragma once
#include "../circuit/affine_proof.hpp"

namespace GanakInt::finite_domain {

// count 2 DW. Leave out unchanged if the original rows do not directly
// encode disjoint signed one-hot domains and pairwise exclusions.
void write_one_hot(unsigned n, const circuit::Clauses &rows, std::string &out);

// The clauses are those of the file, in order.
std::optional<circuit::CountProof> prove_domains(const circuit::Formula &formula, circuit::Budget &budget,
                                                 std::string &detail);

} // namespace GanakInt::finite_domain
