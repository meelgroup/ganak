// SPDX-License-Identifier: MIT
#pragma once
#include "simplify.hpp"

namespace GanakInt::circuit {

// Counts distinct assignments of visible variables. The mask is indexed
// 1..n. Includes the special case where all variables count.
std::optional<mpz_class> count_image(const Formula &input, const Projection &visible, Budget &budget,
                                     std::string &detail);
} // namespace GanakInt::circuit
