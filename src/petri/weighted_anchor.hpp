// SPDX-License-Identifier: MIT
#pragma once

#include "instance.hpp"

namespace Petri {
// Certified whole formulas only. A missing value means structural mismatch
// or a resource cap. Both require fallback, including on weighted input.
std::optional<mpq_class> weighted_anchor(const Instance& in,
                                     Deadline end=Deadline::max());
}
