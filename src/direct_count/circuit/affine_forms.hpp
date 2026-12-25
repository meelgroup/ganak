// SPDX-License-Identifier: MIT
#pragma once
#include "formula.hpp"

namespace GanakInt::circuit {
struct Form {
    std::vector<int> vars; // sorted, unique
    bool constant = false;
    auto operator<=>(const Form &) const = default;
};
using Disjunction = std::vector<Form>;

// All equations have right-hand side zero. Each disjunction requires at
// least one of its forms to evaluate to one.
std::optional<mpz_class> count_affine_forms(unsigned n, const std::vector<Form> &equations,
                                            const std::vector<Disjunction> &clauses, Budget &budget);
} // namespace GanakInt::circuit
