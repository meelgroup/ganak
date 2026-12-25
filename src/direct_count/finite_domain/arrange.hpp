// SPDX-License-Identifier: MIT

// The order in which prove_labels() branches.

#pragma once
#include "../circuit/formula.hpp"

#include <vector>

namespace GanakInt::finite_domain {

// An order of the variables, groups together, in which few groups are open at any time.
std::vector<int> arrange(const circuit::Formula &f, circuit::Budget &budget);

} // namespace GanakInt::finite_domain
