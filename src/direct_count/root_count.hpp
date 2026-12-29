// SPDX-License-Identifier: MIT
#pragma once

#include "common.hpp"
#include "circuit/affine_proof.hpp"
#include "composition/count.hpp"
#include "counter_config.hpp"
#include "coverage/count.hpp"
#include "priced/count.hpp"
#include <arjun/arjun.h>

namespace GanakInt::root {

struct Options {
    composition::Limits limits{
        .finite = 100'000'000'000,
        .circuit = circuit::default_work_limit,
        .coverage = coverage::default_work,
        .relations = 400'000'000,
        .labels = 2'000'000'000,
        .control = 2'000'000'000,
        .elimination = 1'200'000'000,
    };
    uint64_t condition_work = 180'000'000'000;
    uint64_t compose_work = composition::default_work;
    uint64_t project_work = 0;
    // On a formula without the structure, the Hamming counter stops after
    // its copy and the threshold counter within its limit, about a second.
    uint64_t hamming_work = 20'000'000'000;
    uint64_t threshold_work = 100'000'000;
    // A quick 100M-unit search, then 30B after the other routes decline.
    // Both attempts charge the same allowance, including repeated work.
    uint64_t projected_csp_work = 30'100'000'000;
    uint64_t witness_work = 6'000'000'000;
    uint64_t exclusion_work = 60'000'000;
    uint64_t priced_work = priced::default_work;
    uint64_t comparison_work = 600'000'000'000;
    int placement = 1;
    uint64_t placement_budget = 30'000'000'000;
    uint64_t placement_max_domain = 200'000;
    std::string prover; // of the count proof; empty: all in turn
    std::string temp_file; // for prove()
    std::string *cert_text = nullptr; // count 2 certificate, only set on a successful route
};

// The total includes the input multiplier. Zero mass can still be feasible.
struct Answer {
    FF total;
    bool feasible;
};

// Before preprocessing, try the routes compatible with the original
// sampling set. A decline leaves an equivalent CNF and multiplier.
std::optional<Answer> count(ArjunNS::SimplifiedCNF &cnf, int mode, const Options &options,
                            const CounterConfiguration &conf);

// Counts the clauses exactly as given and proves the count. A decline is reported at verbosity 1.
// `visible`: null if all variables are.
std::optional<circuit::CountProof> prove(const circuit::Formula &formula, const circuit::Projection *visible, const Options &options,
                                         const CounterConfiguration &conf);

} // namespace GanakInt::root
