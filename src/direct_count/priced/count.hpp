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
// Measured 0.8 to 1.7 ns per unit on a loaded machine.
inline constexpr uint64_t simplified_work = 3'000'000'000'000;

// Caps of one elimination plan: live neighbors of a vertex, table cells
// in the whole plan and the estimate for tables alive at one time.
struct Limits {
    unsigned width = 18;
    uint64_t cells = 8'000'000;
    uint64_t bytes = 96ull << 20;
    // Residues modulo primes in place of exact numbers in the tables.
    bool modular = false;
    // A modular plan estimated above this many work units is not evaluated.
    uint64_t start = UINT64_MAX;
};
// Below this the greedy order is used without looking for a better one.
inline constexpr uint64_t simplified_quick = 2'000'000'000;
inline constexpr Limits simplified_limits{27, 1ull << 31, 1536ull << 20, true};
// FlowCutter's cuts are tried if the min-degree decomposition has at most
// this width. They brought 31 down to 25 and never 37 or more under 31.
inline constexpr unsigned cut_width = 36;
// Work of the lower bound of the width that decides whether the orders of a
// tree decomposition are computed at all. A wide formula of 729 variables
// and 10543 clauses took a million units, where the orders took 37 s.
inline constexpr uint64_t bound_work = 200'000'000;
// A plan after Arjun above this is evaluated only after the general counter
// had a head start: as many of its work units as the plan has, at most
// simplified_head. Its unit is about a CPU cycle, so that is a quarter to
// three quarters of the time of the plan and at most about five minutes.
inline constexpr uint64_t simplified_first = 30'000'000'000;
inline constexpr uint64_t simplified_head = 1'000'000'000'000;
inline constexpr uint64_t default_slice_work = 2'000'000'000'000ULL;
// Per Walsh attempt, within the slice allowance. The largest Walsh solve
// on the quantum set used 3.7e9 units (about 6 s).
inline constexpr uint64_t walsh_work = 40'000'000'000ULL;

// One-based signed DIMACS. Both arrays have n+1 entries, visible[0] = 0. Prices are
// indexed by the variable and its Boolean value. A hidden variable must
// have unit prices. Sum the products over distinct extendible visible
// assignments. The caller retains its external multiplier. An optional
// hint gives each variable its position in an elimination order to try
// next to the greedy one. A plan left for later by `limits.start` is a
// decline that reports its work in `postponed`.
std::optional<Answer> count(unsigned n, const circuit::Clauses &rows, const circuit::Projection &visible,
                            const Prices &prices, circuit::Budget &budget, std::string &detail,
                            const Limits &limits = {}, const std::vector<unsigned> *hint = nullptr,
                            uint64_t *postponed = nullptr, circuit::Budget *slices = nullptr);

// An independent retry on fully visible affine formulas. The first budget
// pays for the structural test, the second for exact integer arithmetic.
inline constexpr unsigned affine_max_variables = 100000, affine_max_clauses = 360000;
inline constexpr uint64_t default_affine_work = 200'000'000'000;
std::optional<Answer> count_affine(unsigned n, const circuit::Clauses &rows,
                                   const circuit::Projection &visible, const Prices &prices,
                                   circuit::Budget &structure, circuit::Budget &arithmetic,
                                   std::string &detail);

// True if every elimination order of these clauses has a vertex with more
// than `width` live neighbors, by a lower bound of the treewidth: then no
// order is worth computing. False also at the end of the budget.
bool too_wide(unsigned n, const circuit::Clauses &rows, unsigned width, circuit::Budget &budget);

} // namespace GanakInt::priced
