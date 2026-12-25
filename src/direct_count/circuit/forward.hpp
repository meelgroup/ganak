// SPDX-License-Identifier: MIT
#pragma once
#include "formula.hpp"
namespace GanakInt::circuit {
std::optional<mpz_class> count_forward(const Formula &, Budget &, std::string &);

// Ordinary unweighted counting only. The caller supplies the elimination
// budget separately from count_forward. Exhaustion propagates to the caller.
std::optional<mpz_class> count_forward_join(unsigned n, const Clauses &rows, Budget &budget,
                                            std::string &detail);
}
