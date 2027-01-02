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
struct Exhausted {};
struct Metrics {
    // One allowance per count(), including abandoned source guesses,
    // all fixed examples and any subsequent SAT search. Bulk operations
    // are billed in blocks, carrying partial blocks across calls. A
    // unit is one recognition step / SAT propagation, four DP steps
    // or suffix visits, or 64 word probes in the witness index.
    // SAT propagations are billed after each solve() returns, so the
    // total can exceed the limit by at most one SAT call.
    static constexpr uint64_t limit = 256'000'000;
    uint64_t spent = 0;
    template<unsigned block = 1>
    void charge(uint64_t &counter, uint64_t n = 1) {
        uint64_t before = counter / block;
        if (n > UINT64_MAX - counter) throw Exhausted{};
        uint64_t cost = (counter + n) / block - before;
        if (cost > limit - spent) throw Exhausted{};
        counter += n;
        spent += cost;
    }

    bool count_all = false;
    uint64_t proof = 0;
    uint64_t scan = 0, simplify = 0, cut = 0, table = 0;
    uint64_t wiring = 0, bdd = 0, transitions = 0;
    uint64_t suffix = 0, prefix = 0, resolution = 0, queries = 0, probes = 0, propagations = 0;
    std::string decline(const char *reason) const {
        std::ostringstream s;
        s << "decline reason=" << (reason ? reason : "unverified")
          << " work=" << spent << " limit=" << limit
          << " proof=" << proof << " scan=" << scan << " simplify=" << simplify << " cut=" << cut
          << " table=" << table << " wiring=" << wiring << " bdd=" << bdd
          << " transitions=" << transitions << " prefix=" << prefix
          << " suffix=" << suffix << " resolution=" << resolution << " queries=" << queries
          << " probes=" << probes << " propagations=" << propagations;
        return s.str();
    }
};
inline int sign(int x) { return x < 0 ? -1 : 1; }
inline CMSat::Lit lit(int x) { return CMSat::Lit(unsigned(abs(x) - 1), x < 0); }
} // namespace GanakInt::guarded::detail
