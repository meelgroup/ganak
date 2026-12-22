// SPDX-License-Identifier: MIT
#pragma once
#include "affine_proof.hpp"

namespace GanakInt::circuit {

// Counts a circuit by trying all values of its inputs, many at a time, as forward.cpp does, and
// proves it. The clauses are those of the file, in order.
std::optional<CountProof> prove_forward(const Formula &formula, Budget &budget, std::string &detail);

} // namespace GanakInt::circuit
