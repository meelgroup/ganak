// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <cadical.hpp>
#include <climits>

namespace GanakInt::project_sat {

// Price a full bank of witnesses at one operation per hidden value.
// Small projections with few hidden bits get a smaller allowance. Cap
// even a large bank at 2^27, shared between both input representations.
inline constexpr uint64_t max_witnesses = 1U << 18;
inline constexpr uint64_t attempt_limit(uint64_t hidden) {
    return std::min<uint64_t>(1U << 27, hidden * max_witnesses);
}
inline uint64_t attempt_limit(const circuit::Projection &visible) {
    if (visible.empty()) return 0;
    return attempt_limit(std::count(visible.begin() + 1, visible.end(), uint8_t(0)));
}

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
