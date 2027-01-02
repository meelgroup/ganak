// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"

namespace GanakInt::cliques {

// Unweighted, unprojected CNF only. Decline unless the entire formula
// encodes uniformly repeated soft monochromatic cliques of a complete graph.
std::optional<mpz_class> count(unsigned variables, const circuit::Clauses &rows,
                               circuit::Budget &work, std::string &detail);

} // namespace GanakInt::cliques
