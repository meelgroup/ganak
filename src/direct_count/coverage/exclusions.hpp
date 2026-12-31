// SPDX-License-Identifier: MIT
#pragma once

#include <arjun/arjun.h>
#include <optional>

namespace GanakInt::coverage {

// Positive requirements over components of a pairwise exclusion graph.
// The caller handles the CNF multiplier.
std::optional<mpq_class> exclusions(const ArjunNS::SimplifiedCNF &f, bool weighted,
                                    uint64_t limit, uint64_t &used, unsigned &rows);

} // namespace GanakInt::coverage
