// SPDX-License-Identifier: MIT
#pragma once

#include "count.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <numeric>
#include <vector>

namespace GanakInt::relations::detail {

using Mask = uint64_t;
using List = std::vector<unsigned>;
using Lists = std::vector<List>;
using Graph = std::vector<std::vector<uint8_t>>;
inline Mask bit(unsigned i) { return Mask(1) << i; }
inline Mask full(unsigned n) { return n == 64 ? ~Mask(0) : bit(n) - 1; }

struct Miss {};
inline void require(bool test) { if (!test) throw Miss{}; }

// Bound unproductive trials independently, and debit every trial to the
// caller, even if another representation is needed later.
struct Work {
    circuit::Budget& budget;
    uint64_t left;
    void pay(uint64_t amount = 1) {
        require(amount <= left);
        budget.charge(amount);
        left -= amount;
    }
};

// For each row v select a subset of q labels. The subset must intersect
// eligible[v]. Other selected bits are legal and contribute to the count.
// Adjacent rows select disjoint sets. "exact" proves one bit per row.
struct Problem {
    unsigned m, q;
    Graph edges;
    Lists adj;
    std::vector<Mask> eligible;
    List requires_singleton; // unit restrictions folded into eligibility
    bool exact;

    Problem(unsigned size, unsigned labels, bool single)
        : m(size), q(labels), edges(m, std::vector<uint8_t>(m)), adj(m),
          eligible(m, single ? full(q) : 0), exact(single) {}

    void connect(unsigned i, unsigned j) {
        if (edges[i][j]) return;
        edges[i][j] = edges[j][i] = 1;
        adj[i].push_back(j);
        adj[j].push_back(i);
    }
};

} // namespace GanakInt::relations::detail
