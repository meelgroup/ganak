// SPDX-License-Identifier: MIT
#pragma once
#include "affine_proof.hpp"

namespace GanakInt::circuit {

// Counts circuits and proves it: removes unused definitions, substitutes equations, and sweeps
// over the parts that are left, gate outputs right after their inputs. The clauses are those of
// the file, in order.
std::optional<CountProof> prove_circuit(const Formula &formula, Budget &budget, std::string &detail);

} // namespace GanakInt::circuit
