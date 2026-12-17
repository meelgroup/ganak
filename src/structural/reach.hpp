// SPDX-License-Identifier: MIT
#pragma once
#include "api.hpp"
namespace ArjunNS { class SimplifiedCNF; }
namespace Structural::reach {
// Called on the complete original input, before external simplification.
// The caller owns global scaling and restricts use to integer/rational MC.
std::optional<mpq_class> solve(const ArjunNS::SimplifiedCNF& cnf, Deadline end, std::string& detail);
}
