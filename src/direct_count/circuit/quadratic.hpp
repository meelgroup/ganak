// SPDX-License-Identifier: MIT
#pragma once
#include "gates.hpp"

namespace GanakInt::circuit {
std::optional<mpz_class> count_quadratic(const Circuit &c, Budget &budget, std::string &detail);
} // namespace GanakInt::circuit
