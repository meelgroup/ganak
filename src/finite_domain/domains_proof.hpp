// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/affine_proof.hpp"

namespace GanakInt::finite_domain {

// Counts one-hot domains with pairs of values that exclude each other. The proof only names the
// domains (line `D`, or `K` for the colorings of a graph): the checker does the same search. Declines all other CNFs.
std::optional<circuit::CountProof> prove_domains(const circuit::Formula &formula, circuit::Budget &budget,
                                                 std::string &detail);

} // namespace GanakInt::finite_domain
