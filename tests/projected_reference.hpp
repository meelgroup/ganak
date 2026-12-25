// SPDX-License-Identifier: MIT
#pragma once

#include "src/direct_count/circuit/count.hpp"

#include <algorithm>
#include <cstdlib>
#include <numeric>
#include <random>
#include <set>

namespace projected_test {
using GanakInt::circuit::Clause;
using GanakInt::circuit::Clauses;
using GanakInt::circuit::Projection;

// Only for small formulas. Collapse witnesses by inserting the visible
// bits into a set, independently of any circuit or separator algorithm.
inline unsigned brute(const Clauses &cs, const Projection &visible) {
    unsigned mask = 0;
    for (unsigned v = 1; v < visible.size(); ++v)
        mask |= unsigned(visible[v]) << (v - 1);
    std::set<unsigned> accepted;
    for (unsigned bits = 0; bits < (1u << (visible.size() - 1)); ++bits) {
        auto satisfied = [bits](const Clause &c) {
            for (int l : c)
                if (bool(bits & (1u << (std::abs(l) - 1))) == (l > 0))
                    return true;
            return false;
        };
        if (std::all_of(cs.begin(), cs.end(), satisfied))
            accepted.insert(bits & mask);
    }
    return accepted.size();
}

inline void scramble(Clauses &rows, Projection &mask, std::mt19937 &rng) {
    std::vector<int> name(mask.size());
    std::iota(name.begin(), name.end(), 0);
    std::shuffle(name.begin() + 1, name.end(), rng);
    Projection renamed(mask.size());
    for (unsigned v = 1; v < mask.size(); ++v) {
        renamed[name[v]] = mask[v];
        if (rng() & 1)
            name[v] = -name[v];
    }
    mask.swap(renamed);
    for (auto &row : rows) {
        for (int &l : row)
            l = l > 0 ? name[l] : -name[-l];
        std::shuffle(row.begin(), row.end(), rng);
    }
    std::shuffle(rows.begin(), rows.end(), rng);
}

} // namespace projected_test
