// SPDX-License-Identifier: MIT
#pragma once

#include <cstdint>
#include <vector>

namespace GanakInt::labels {

// Row i chooses a subset of q named labels that hits eligible[i]. Labels
// outside the list remain optional. Tight rows choose one label in total.
// Neighbors must choose disjoint subsets.
struct Problem {
    unsigned q;
    std::vector<std::vector<unsigned>> neighbors;
    std::vector<std::vector<uint8_t>> eligible;
    std::vector<uint8_t> tight;
};

} // namespace GanakInt::labels
