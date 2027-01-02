// SPDX-License-Identifier: MIT
#pragma once

#include "formula.hpp"

namespace GanakInt::circuit {

std::optional<mpz_class> count_projection_sweep(unsigned n, const Clauses &rows, const Projection &visible,
                                                Budget &budget, std::string &detail);

} // namespace GanakInt::circuit
