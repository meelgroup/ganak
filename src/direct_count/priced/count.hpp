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
inline constexpr size_t max_literals = 500000;
inline constexpr uint64_t default_work = 100'000'000;

// One-based signed DIMACS. Both arrays have n+1 entries, visible[0] = 0. Prices are
// indexed by the variable and its Boolean value. A hidden variable must
// have unit prices. Sum the products over distinct extendible visible
// assignments. The caller retains its external multiplier.
std::optional<Answer> count(unsigned n, const circuit::Clauses &rows, const circuit::Projection &visible,
                            const Prices &prices, circuit::Budget &budget, std::string &detail);

// An independent retry on fully visible affine formulas. The first budget
// pays for the structural test, the second for exact integer arithmetic.
inline constexpr unsigned affine_max_variables = 100000, affine_max_clauses = 360000;
inline constexpr uint64_t default_affine_work = 200'000'000'000;
std::optional<Answer> count_affine(unsigned n, const circuit::Clauses &rows,
                                   const circuit::Projection &visible, const Prices &prices,
                                   circuit::Budget &structure, circuit::Budget &arithmetic,
                                   std::string &detail);

} // namespace GanakInt::priced
