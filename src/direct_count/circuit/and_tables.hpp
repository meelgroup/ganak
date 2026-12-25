// SPDX-License-Identifier: MIT
#pragma once
#include "formula.hpp"

namespace GanakInt::circuit {
// Compress complete truth tables of signed conjunctions. No variables
// are removed, so weights and the projection set are unchanged.
std::optional<Clauses> compress_and_tables(const Clauses &clauses, Budget &budget);
} // namespace GanakInt::circuit
