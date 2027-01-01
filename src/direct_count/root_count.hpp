// SPDX-License-Identifier: MIT
#pragma once

#include "common.hpp"
#include "circuit/affine_proof.hpp"
#include "composition/count.hpp"
#include "counter_config.hpp"
#include "coverage/count.hpp"
#include "priced/count.hpp"
#include "proof/cover_cert.hpp"
#include "proof/witness_record.hpp"
#include "proof/table_cert.hpp"
#include "proof/unicert.hpp"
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
    uint64_t normalize_work = 1ULL << 28;
    // What the direct counters may spend in total on the normalized view,
    // beyond the witness searches whose ceilings both views share. The view
    // is speculative: after a decline every counter runs again on the input.
    uint64_t view_work = 1ULL << 24;
    uint64_t compose_work = composition::default_work;
    uint64_t project_work = 0;
    // On a formula without the structure, the Hamming counter stops after
    // its copy and the threshold counter within its limit, about a second.
    uint64_t hamming_work = 20'000'000'000;
    uint64_t threshold_work = 100'000'000;
    // Projected polarity encodings (pseudo-Boolean constraints): BDD steps and
    // sweep states. A formula of another shape costs one pass over its clauses.
    // The first attempt is short, so that a formula the search counts in
    // seconds stays there. The long one runs only after the search has made
    // polarity_decisions decisions without finishing.
    uint64_t polarity_work = 2'500'000'000;
    // Polynomial units are several times slower than sweep units. Limit
    // the forecast separately on the short attempt, without spending it
    // on a decline. The long attempt still has its full work budget.
    uint64_t polarity_join_work = 0; // 0: no cap beyond the remaining budget
    uint64_t polarity_later_work = 10'000'000'000;
    uint64_t polarity_decisions = 200'000;
    // A quick 100M-unit search, then 30B after the other routes decline.
    // Both attempts charge the same allowance, including repeated work.
    uint64_t projected_csp_work = 30'100'000'000;
    uint64_t witness_work = 6'000'000'000;
    uint64_t exclusion_work = 60'000'000;
    uint64_t priced_work = priced::default_work;
    uint64_t simplified_work = priced::simplified_work;
    uint64_t simplified_quick = priced::simplified_quick;
    uint64_t simplified_first = priced::simplified_first;
    uint64_t simplified_head = priced::simplified_head;
    uint64_t affine_price_work = priced::default_affine_work;
    uint64_t priced_slice_work = priced::default_slice_work;
    uint64_t tensor_work = 1ULL << 37;
    uint64_t comparison_work = 600'000'000'000;
    int guarded = 1;
    int guarded_reverse = 0;
    int placement = 1;
    uint64_t placement_budget = 30'000'000'000;
    uint64_t placement_max_domain = 200'000;
    std::string prover; // of the count proof; empty: all in turn
    std::string temp_file; // for prove()
    std::string *cert_text = nullptr; // count 2 certificate, only set on a successful route
    // --unicert: where the proof of the count of a route goes. There are two proofs for all routes: by tables, if
    // the problem that the route counts is narrow enough (table_cert.hpp), and by a witness cover, if it is projected and
    // almost every way to set the shown variables is part of a model (cover_cert.hpp). Without it, a route counts without a proof,
    // or with `strict` does not run
    RouteCert *unicert = nullptr;
    table_cert::Limits tables;
    cover_cert::Limits cover;
    WitnessRecord *witnesses = nullptr; // where a route that counts the input itself leaves its witnesses, for the proof
};

// The total includes the input multiplier. Zero mass can still be feasible.
struct Answer {
    FF total;
    bool feasible;
};

// A formula of the polarity shape that the short attempt did not finish.
struct Later {
    uint32_t n;
    std::vector<std::vector<int>> rows;
    std::vector<char> visible;
    FF multiplier;
};

// Before preprocessing, try the routes compatible with the original
// sampling set. A decline leaves an equivalent CNF and multiplier.
// `later`, if given, is set when count_later() could still count the formula.
std::optional<Answer> count(ArjunNS::SimplifiedCNF &cnf, int mode, const Options &options,
                            const CounterConfiguration &conf, std::unique_ptr<Later> *later = nullptr);

// The long attempt of the polarity counter.
std::optional<Answer> count_later(const Later &later, const Options &options, const CounterConfiguration &conf);

// After preprocessing: exact elimination on the simplified formula if its
// width is small. The total includes the multiplier of the formula.
// With `later`, a plan over `options.simplified_first` units is not evaluated
// but kept there with its work, for count_postponed.
struct SimplifiedPlan {
    circuit::Clauses rows;
    circuit::Projection visible;
    std::optional<std::vector<unsigned>> order;
    uint64_t estimate = 0; // of a postponed plan, otherwise 0
};
std::optional<Answer> count_simplified(const ArjunNS::SimplifiedCNF &cnf, int mode, const Options &options,
                                       const CounterConfiguration &conf, SimplifiedPlan *later = nullptr);
std::optional<Answer> count_postponed(const ArjunNS::SimplifiedCNF &cnf, int mode, const Options &options,
                                      const CounterConfiguration &conf, SimplifiedPlan &plan);

// Counts the clauses exactly as given and proves the count. A decline is reported at verbosity 1.
// `visible`: null if all variables are.
std::optional<circuit::CountProof> prove(const circuit::Formula &formula, const circuit::Projection *visible, const Options &options,
                                         const CounterConfiguration &conf);

} // namespace GanakInt::root
