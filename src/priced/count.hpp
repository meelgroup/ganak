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
// About 0.8 ns per unit: 40 minutes of the hour for a plan that fits.
inline constexpr uint64_t simplified_work = 3'000'000'000'000;

// Caps of one elimination plan: live neighbors of a vertex, table cells
// in the whole plan and the estimate for tables alive at one time.
struct Limits {
    unsigned width = 18;
    uint64_t cells = 8'000'000;
    uint64_t bytes = 96ull << 20;
    // Residues modulo primes in place of exact numbers in the tables.
    bool modular = false;
};
// Below this the greedy order is used without looking for a better one.
inline constexpr uint64_t simplified_quick = 2'000'000'000;
inline constexpr Limits simplified_limits{27, 1ull << 31, 1536ull << 20, true};

// One-based signed DIMACS. Both arrays have n+1 entries, visible[0] = 0. Prices are
// indexed by the variable and its Boolean value. A hidden variable must
// have unit prices. Sum the products over distinct extendible visible
// assignments. The caller retains its external multiplier. An optional
// hint gives each variable its position in an elimination order to try
// next to the greedy one.
std::optional<Answer> count(unsigned n, const circuit::Clauses &rows, const circuit::Projection &visible,
                            const Prices &prices, circuit::Budget &budget, std::string &detail,
                            const Limits &limits = {}, const std::vector<unsigned> *hint = nullptr);

} // namespace GanakInt::priced
