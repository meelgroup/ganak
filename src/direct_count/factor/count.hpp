// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"

#include <functional>

namespace GanakInt::factor {

// The input as it is stored, read in place: a formula of this route can have
// millions of clauses, and a copy would not fit next to it.
struct Source {
    unsigned variables = 0;
    size_t clauses = 0;
    std::function<size_t(size_t)> size;                 // literals of clause i
    std::function<void(size_t, circuit::Clause &)> row; // clause i, signed and one-based
    std::function<const mpq_class *(int)> weight;       // of a literal; null: 1
    const circuit::Projection *visible = nullptr;       // null: every variable is
};

struct Limits {
    // One stored table and all stored tables together, in cells of 8 bytes.
    uint64_t table_cells = uint64_t(1) << 27;
    uint64_t live_cells = uint64_t(1) << 27;
    // Only plan the elimination, to report what it would cost.
    bool plan_only = false;
};

// For the tables and the elimination, in table cells: a second or two. Finding
// the gates is not in it: that has an allowance of its own, by input size.
inline constexpr uint64_t default_work = uint64_t(1) << 28;

// Filled as far as the attempt got, also on a decline.
struct Stats {
    uint64_t gates = 0, weighted_gates = 0; // private gate outputs summed out
    uint64_t groups = 0, domains = 0;       // exactly-one groups, and all domains
    uint64_t tables = 0, table_cells = 0;   // factors before elimination
    uint64_t values = 0;                    // distinct rationals in them
    uint64_t primes = 0;
    double pass_log2 = 0;   // cell operations of the first elimination pass (or of the plan)
    double widest_log2 = 0; // cells of its largest joint table
    uint64_t peak_cells = 0;
    uint64_t eliminated = 0; // domains it got through
    uint64_t read_work = 0;  // charged for finding gates and groups, outside the budget
};

struct Answer {
    mpq_class total;
    bool feasible;
};

// The weighted count, over distinct visible assignments that have an
// extension, of a CNF in which some weighted variables are private gate
// outputs: `y <-> l1 & ... & lk` with y in no other clause. Each of them is
// summed out into a factor over its inputs, exactly-one groups of literals
// become finite domains, and the domains are eliminated one by one on tables
// of residues modulo enough primes to recover the exact rational.
// Declines (empty result, `detail` says why) without such an output, when the
// tables or the work do not fit, and when the total is zero.
std::optional<Answer> count(const Source &source, const Limits &limits, circuit::Budget &budget,
                            std::string &detail, Stats *stats = nullptr);

} // namespace GanakInt::factor
