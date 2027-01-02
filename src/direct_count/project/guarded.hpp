// SPDX-License-Identifier: MIT
#pragma once

#include <arjun/arjun.h>
#include <gmpxx.h>
#include <optional>
#include <string>

namespace GanakInt::guarded {
// Counts distinct assignments of all visible variables. No input mutation.
std::optional<mpz_class> count(const ArjunNS::SimplifiedCNF &, bool projected, bool reverse, std::string &detail);
}
