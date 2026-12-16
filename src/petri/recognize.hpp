#pragma once

#include "instance.hpp"
#include <cstdint>
#include <optional>
#include <vector>

namespace Petri {

// Whole CNF, signed DIMACS literals, no terminating zeros. The caller must
// reject projection and preserve the original literal weights. A missing
// result means normal Ganak counting, never a proof of unsatisfiability.
std::optional<Encoding> recognize(uint32_t nv, const std::vector<std::vector<int>>& clauses,
                                     Deadline end=Deadline::max());

} // namespace Petri
