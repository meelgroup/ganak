// SPDX-License-Identifier: MIT
#pragma once
#include "formula.hpp"
namespace GanakInt::circuit {
std::optional<mpz_class> count_forward(const Formula &, Budget &, std::string &);
}
