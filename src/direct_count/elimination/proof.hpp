// SPDX-License-Identifier: MIT

// Proof line for counting by variable elimination over tables (rule `b`): the interface of proof.cpp.
// Other provers use it for the parts of a problem that are left.

#pragma once
#include "../circuit/formula.hpp"

namespace GanakInt::elimination {

// Rule `b` of spec-count-proof.md. The checker computes the tables itself.
struct TableProof {
    unsigned cut = 0;            // 0, or the longest clause that is not cut
    std::vector<unsigned> order; // the variables to sum out, with those of the cuts
    unsigned width = 0;          // variables of the widest new table
    uint64_t cells = 0;          // of all tables
    std::string line() const;
};

struct TableLimits {
    unsigned width = 18; // the checker accepts at most 20
    uint64_t cells = 1ULL << 26;
};

// `vars` and `rows` have to be the variables and constraints that the checker has at this
// leaf, with the same order of the rows and of their literals.
std::optional<TableProof> prove_tables(const std::vector<unsigned> &vars, const circuit::Clauses &rows,
                                       circuit::Budget &budget, const TableLimits &limits = {});

} // namespace GanakInt::elimination
