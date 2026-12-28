// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <array>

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
inline constexpr unsigned transform_variables = 90000, transform_clauses = 600000;
inline constexpr size_t max_literals = 500000;
inline constexpr uint64_t default_work = 100'000'000;
inline constexpr uint64_t default_slice_work = 2'000'000'000'000ULL;
// Per Walsh attempt, within the slice allowance. The largest Walsh solve
// on the quantum set used 3.7e9 units (about 6 s).
inline constexpr uint64_t walsh_work = 40'000'000'000ULL;

// One-based signed DIMACS. Both arrays have n+1 entries, visible[0] = 0. Prices are
// indexed by the variable and its Boolean value. A hidden variable must
// have unit prices. Sum the products over distinct extendible visible
// assignments. The caller retains its external multiplier.
std::optional<Answer> count(unsigned n, const circuit::Clauses &rows, const circuit::Projection &visible,
                            const Prices &prices, circuit::Budget &budget, std::string &detail,
                            circuit::Budget *slices = nullptr);

} // namespace GanakInt::priced
