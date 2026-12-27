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
constexpr size_t max_words = 24;
using Mask = std::bitset<256>;
using Domain = uint32_t;
struct Decline { const char *reason = nullptr; };
inline void require(bool ok, const char *reason = nullptr) {
    if (!ok) throw Decline{reason};
}

// Count work even when recognition exits through an exception. These
// are deterministic operation counts, not a time estimate.
struct Metrics {
    bool count_all = false;
    uint64_t proof = 0;
    uint64_t scan = 0, simplify = 0, cut = 0, table = 0;
    uint64_t wiring = 0, bdd = 0, transitions = 0;
    uint64_t prefix = 0, resolution = 0, queries = 0, probes = 0, propagations = 0;
    std::string decline(const char *reason) const {
        std::ostringstream s;
        s << "decline reason=" << (reason ? reason : "unverified")
          << " work=" << proof + scan + simplify + cut + table + wiring + bdd + transitions
                        + prefix + resolution + queries + probes + propagations
          << " proof=" << proof << " scan=" << scan << " simplify=" << simplify << " cut=" << cut
          << " table=" << table << " wiring=" << wiring << " bdd=" << bdd
          << " transitions=" << transitions << " prefix=" << prefix
          << " resolution=" << resolution << " queries=" << queries
          << " probes=" << probes << " propagations=" << propagations;
        return s.str();
    }
};
inline int sign(int x) { return x < 0 ? -1 : 1; }
inline CMSat::Lit lit(int x) { return CMSat::Lit(unsigned(abs(x) - 1), x < 0); }
} // namespace GanakInt::guarded::detail
