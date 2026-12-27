// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <array>

namespace GanakInt::placement { struct Structure; }

namespace GanakInt::priced {

struct Price {
    mpq_class real, imag;
};
using Prices = std::vector<std::array<Price, 2>>;

struct Answer {
    Price total;
    // A satisfiable formula can have zero total, including by cancellation.
    bool feasible;
};

inline constexpr unsigned max_variables = 32768, max_clauses = 120000;
inline constexpr size_t max_literals = 500000;
inline constexpr uint64_t default_work = 100'000'000;

// One-based signed DIMACS. Both arrays have n+1 entries, visible[0] = 0. Prices are
// indexed by the variable and its Boolean value. A hidden variable must
// have unit prices. Sum the products over distinct extendible visible
// assignments. The caller retains its external multiplier.
std::optional<Answer> count(unsigned n, const circuit::Clauses &rows, const circuit::Projection &visible,
                            const Prices &prices, circuit::Budget &budget, std::string &detail);

// Full visibility only. Structure comes from placement::decode on the
// very same variables, with a zero-based back-map to the input literals.
std::optional<Answer> count_placements(const placement::Structure &s, const circuit::Projection &visible,
                                       const Prices &prices, uint64_t max_domain,
                                       circuit::Budget &budget, std::string &detail);

} // namespace GanakInt::priced
