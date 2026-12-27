// SPDX-License-Identifier: MIT
#pragma once

#include <arjun/arjun.h>
#include <optional>
#include <string>

namespace GanakInt::guarded {
// Counts distinct assignments of all visible variables. No input mutation.
std::optional<uint64_t> count(const ArjunNS::SimplifiedCNF &, bool reverse, std::string &detail);
}
