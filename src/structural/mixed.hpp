// SPDX-License-Identifier: MIT
#pragma once
#include "dispatch.hpp"
namespace ArjunNS { class SimplifiedCNF; }
namespace Structural {
// The stored numerator and imaginary part exclude the input multiplier.
struct ExactPair { mpq_class real, imag; };
std::optional<ExactPair> mixed(const ArjunNS::SimplifiedCNF&, const RootFormula&,
                             const Options&, int mode, Deadline, std::string&, Deadline extended={});
}
