// SPDX-License-Identifier: MIT
#pragma once

#include "common.hpp"
#include "counter_config.hpp"
#include <arjun/arjun.h>
#include <gmpxx.h>
#include <optional>
#include <string>

// Projected counts that are close to 2^|show|: count the visible assignments
// with no extension instead. See README.md.
namespace GanakInt::complement {

// One unit is a propagation of a SAT call (plus one per assumption).
inline constexpr uint64_t default_work = 20'000'000'000;

struct Options {
    uint64_t work = default_work; // 0 = off
    uint32_t samples = 64;        // random visible assignments of the gate
    uint32_t puura = 1;           // simplify before the functions are searched
    uint64_t cover_ticks = 100'000'000; // of Arjun's model covering, for functions that interpolation does not give
    int32_t repairs = 400;        // of Arjun's counterexample-guided repair, 0 = off
    std::string cert;             // write the cube cover to this file
};

struct Result {
    enum class Kind { declined, counted, replaced } kind = Kind::declined;
    // counted: the number of visible assignments with an extension.
    // replaced: add this to the count of the new CNF (all its variables are visible).
    mpz_class value = 0;
};

// Mode 0, a strict show set, no weights. On `replaced` the clauses of `cnf`
// are the negations of the cubes of visible assignments with no extension.
Result rewrite(ArjunNS::SimplifiedCNF &cnf, const Options &options, const CounterConfiguration &conf);

} // namespace GanakInt::complement
