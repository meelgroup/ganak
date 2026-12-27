// SPDX-License-Identifier: MIT
#pragma once

#include "../guarded.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <climits>
#include <iterator>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <unordered_map>
#include <vector>

namespace GanakInt::guarded::detail {
using Row = std::vector<int>;
using Clauses = std::vector<Row>;
using Mask = std::bitset<256>;
using Domain = uint32_t;
struct Decline {};
inline void require(bool ok) {
    if (!ok) throw Decline{};
}
inline int sign(int x) { return x < 0 ? -1 : 1; }
inline CMSat::Lit lit(int x) { return CMSat::Lit(unsigned(abs(x) - 1), x < 0); }
} // namespace GanakInt::guarded::detail
