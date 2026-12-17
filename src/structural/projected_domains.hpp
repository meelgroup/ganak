// SPDX-License-Identifier: MIT
#pragma once
#include "api.hpp"
namespace ArjunNS { class SimplifiedCNF; }
namespace Structural::projected_domains {
// Complete original formulas, projected integer or rational modes only.
// The caller applies the original global multiplier.
std::optional<mpq_class> solve(const ArjunNS::SimplifiedCNF& cnf, Deadline end, std::string& detail);
}
