// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <cadical.hpp>
#include <climits>

namespace GanakInt::project_sat {

// CaDiCaL resets these per-call limits after solving. Stop the search at
// the remaining work allowance and still debit the actual tick increment
// afterwards, including any overrun between checks.
inline bool limits(CaDiCaL::Solver &solver, const circuit::Budget &budget,
                   int decisions, int conflicts) {
    return budget.remaining() != 0 &&
           solver.limit("ticks", int(std::min<uint64_t>(INT_MAX, budget.remaining()))) &&
           solver.limit("decisions", decisions) && solver.limit("conflicts", conflicts);
}

} // namespace GanakInt::project_sat
