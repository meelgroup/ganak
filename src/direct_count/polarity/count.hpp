// SPDX-License-Identifier: MIT
#pragma once

#include <cstdint>
#include <array>
#include <map>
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
// functions open at a time. A layer that would not fit in memory is not
// built: the layer before it is cut into slices that are swept one by one.
//
// Units are propagated first. A clause that holds in the least model by
// itself is left out: the other direction of a gate that is defined both
// ways (y -> a | b next to a -> y, b -> y). Gates defined both ways from
// the visible variables have one value in every model, so a clause with
// several of them in the forced sign is a plain test (a sorter with a lower
// and an upper bound).
//
// The circuit counter's projected witness pass counts the same formulas when
// few functions share few variables, and is tried first. This counter does
// not enumerate the shared variables, so it reaches further.
namespace GanakInt::polarity {

using Prices = std::map<uint32_t, std::array<mpz_class, 2>>;
struct Stats {
    uint32_t shared = 0;    // shared prefix length when using private ranges
    uint32_t visible = 0;   // visible variables in the functions
    uint32_t functions = 0; // factors of the product
    uint32_t gates = 0;     // hidden variables evaluated
    uint64_t nodes = 0;     // BDD nodes of the functions
    uint64_t peak = 0;      // widest layer of the sweep
    uint64_t states = 0;    // states of all layers
    uint64_t work = 0;
    uint64_t build_work = 0; // of it, building the functions
    uint64_t slices = 0;    // layers cut for lack of memory
    bool polynomial = false;
    // Work spent before starting a sweep, including a failed join if any.
    // Record this even when the sweep itself runs out of budget.
    std::optional<uint64_t> before_sweep;
    bool fallback = false;  // the split or polynomial counter declined before the sweep
    bool shape = false;     // the formula has the shape; a decline is then for work or memory
};

// A prediction is future work. Plan and sweep events report work spent.
enum class Stage { Plan, Prediction, Sweep };
using PlanObserver = void (*)(Stage, const char *, uint64_t);

// One clause per row, literals as signed one-based integers. visible[v] for
// v in 1..n. Returns the number of visible assignments that extend to a
// model, or nothing: wrong shape, or over the work or memory limit. With
// prices, sum positive integer weights on the visible variables instead.
// Prices use one-based variable indices. The two entries are false then true.
std::optional<mpz_class> count(uint32_t n, const std::vector<std::vector<int>> &clauses,
                               const std::vector<char> &visible, uint64_t work_limit, Stats &stats,
                               std::string &detail, const Prices *prices = nullptr,
                               PlanObserver on_plan = nullptr, uint64_t join_limit = UINT64_MAX);

// For a proof of the count that does not follow the counter (proof/dd_cert.hpp): how the counter reads the formula.
// Nothing: the formula does not have the shape, or this takes more than the work limit.
struct Order {
    std::vector<uint32_t> position; // of a visible variable in the diagrams; UINT32_MAX: in no function
    // Of a hidden variable: larger than that of the hidden variables that the clauses forcing it read. Those that unit
    // propagation fixes have the largest ones, the first one fixed the largest of all.
    std::vector<uint32_t> rank;
    std::vector<uint32_t> cone;     // of a hidden variable: the last position of a visible variable that it depends on; UINT32_MAX: none
    std::vector<int> fixed;         // the literal of a variable that unit propagation makes true, or 0
    std::vector<int> forced;        // of a hidden variable: the literal that clauses force, in the input
};
std::optional<Order> order(uint32_t n, const std::vector<std::vector<int>> &clauses, const std::vector<char> &visible,
                           uint64_t work_limit, uint64_t &work);

} // namespace GanakInt::polarity
