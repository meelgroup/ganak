// SPDX-License-Identifier: MIT
#pragma once

#include "formula.hpp"
#include "../priced/count.hpp"

namespace GanakInt::circuit {

// Counts a projection if all hidden bits can be recovered as functions
// of the visible ones and signed factorizations leave tractable terms.
// Optional prices must be strictly positive real and unit on hidden bits.
// A missing result leaves the source formula unchanged.
std::optional<mpq_class> count_products(unsigned n, const Clauses &rows, const Projection &visible,
                                        const priced::Prices *prices, Budget &work, std::string &detail);
}
