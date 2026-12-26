// SPDX-License-Identifier: MIT
#pragma once

#include <cstdint>
#include <gmpxx.h>
#include <optional>
#include <string>
#include <vector>

// Projected counting of polarity (one-sided) encodings.
//
// A hidden variable y that is only ever forced one way, say by clauses
// (y | rest), can be set to the least value those clauses allow. If every
// clause forces at most one hidden variable and the forcing is acyclic, the
// hidden part is a Horn formula once the visible variables are fixed, and
// its least model decides satisfiability. Each connected group of hidden
// variables then is one Boolean function of the visible variables (PBLib
// encodes a pseudo-Boolean constraint this way), built here as a BDD. The
// visible assignments satisfying all functions are counted by a layered
// sweep over the tuples of BDD nodes, in a variable order that keeps few
// functions open at a time.
namespace GanakInt::polarity {

struct Stats {
    uint32_t visible = 0;   // visible variables in the functions
    uint32_t functions = 0; // factors of the product
    uint32_t gates = 0;     // hidden variables evaluated
    uint64_t nodes = 0;     // BDD nodes of the functions
    uint64_t peak = 0;      // widest layer of the sweep
    uint64_t states = 0;    // states of all layers
    uint64_t work = 0;
};

// One clause per row, literals as signed one-based integers. visible[v] for
// v in 1..n. Returns the number of visible assignments that extend to a
// model, or nothing: wrong shape, or over the work or memory limit.
std::optional<mpz_class> count(uint32_t n, const std::vector<std::vector<int>> &clauses,
                               const std::vector<char> &visible, uint64_t work_limit, Stats &stats,
                               std::string &detail);

} // namespace GanakInt::polarity
