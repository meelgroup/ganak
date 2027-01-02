// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <array>

namespace GanakInt::finite_domain::flat_ternary {

constexpr int max_variables = 96, max_rows = 320;
using Prices = std::vector<std::array<mpq_class, 2>>;

// Positive rational prices on a fully observed regular 3-CNF.
// The caller retains the external multiplier.
std::optional<mpq_class> count(int n, const circuit::Clauses &rows,
                               const circuit::Projection &visible, const Prices &prices,
                               circuit::Budget &work, bool alternate, std::string &detail);
}
