// SPDX-License-Identifier: MIT
#include "root_count.hpp"
#include "projected_forcing.hpp"
#include "queued_projection.hpp"
#include "symbolic_projection.hpp"
#include "projected_csp.hpp"
#include "coverage/exclusions.hpp"
#include "control/choices.hpp"
#include "circuit/forward.hpp"
#include "project/project_canonical.hpp"
#include "project/project_hamming.hpp"
#include "project/project_threshold.hpp"
#include "frontier/grouped_sweep.hpp"
#include "placement/placement_count.hpp"
#include "placement/placement_proof.hpp"
#include "selector/selector_sweep.hpp"
#include "selector/blocks_proof.hpp"
#include "circuit/circuit_proof.hpp"
#include "circuit/forward_proof.hpp"
#include "circuit/methods.hpp"
#include "circuit/products.hpp"
#include "finite_domain/domains_proof.hpp"
#include "finite_domain/proof.hpp"
#include "finite_domain/color_projection.hpp"
#include "finite_domain/flat_ternary.hpp"
#include "relations/proof.hpp"
#include "labels/comparisons.hpp"
#include "labels/decode.hpp"
#include "count_proof/hide.hpp"
#include "count_proof/problem.hpp"
#include "proof/sat_proof.hpp"
#ifdef GANAK_CONTROL_CADICAL
#include "control/enumerate.hpp"
#include "control/prefix.hpp"
#endif

#include <cryptominisat5/cryptominisat.h>

#include <algorithm>
#include <functional>
#include <numeric>
#include <sstream>
#include <unordered_map>

namespace GanakInt::root {
namespace {
using ArjunNS::SimplifiedCNF;
using Result = std::optional<mpz_class>;

enum class Route { Threshold, Hamming, Search };

// The routes share one canonical copy of the clauses, built on first use.
std::optional<Answer> enumerate(const SimplifiedCNF &f, int mode, uint64_t limit, Route route,
                                std::optional<project_enum::CanonicalFormula> &canonical,
                                const CounterConfiguration &conf) try {
    const auto &show = f.get_sampl_vars();
    if (show.size() > project_enum::max_show || f.get_weights().size() > show.size())
        return {};
    // Do not copy a formula that the route would refuse.
    if (route != Route::Search && !project_enum::eligible_network(f))
        return {};
    std::vector<project_enum::Price> prices;
    for (const auto &[v, w] : f.get_weights()) {
        // A price on a hidden optional variable needs different semantics.
        if (mode != 1 || std::find(show.begin(), show.end(), v) == show.end())
            return {};
        auto *pos = dynamic_cast<const ArjunNS::FMpq *>(w.pos.get());
        auto *neg = dynamic_cast<const ArjunNS::FMpq *>(w.neg.get());
        if (!pos || !neg)
            return {};
        prices.push_back({v, &pos->val, &neg->val});
    }
    circuit::Budget work(limit);
    project_enum::HammingStats stats;
    project_enum::threshold::Stats cut;
    std::optional<project_enum::Result> result;
    const char *method = "[project]";
    // Every route pays for the copy, so its result does not depend on
    // which other routes are enabled.
    const uint64_t copying = project_enum::CanonicalFormula::cost(f);
    if (copying > work.remaining())
        return {};
    work.charge(copying);
    if (!canonical)
        canonical.emplace(f);
    switch (route) {
    case Route::Threshold:
        method = "[threshold]";
        result = project_enum::threshold::count(*canonical, prices, work, cut);
        break;
    case Route::Hamming:
        method = "[hamming]";
        result = project_enum::count_hamming(*canonical, prices, work, stats);
        break;
    case Route::Search:
        result = project_enum::Search(canonical->get_clauses(), show, prices, work).count(f.nVars());
        break;
    }
    if (!result) {
        verb_print(2, method << " declined | work " << work.used());
        return {};
    }
    if (route == Route::Threshold) {
        verb_print(1, "[threshold] outputs " << cut.outputs << " peak states " << cut.peak
                                             << " residual queries " << cut.queries);
    }
    if (route == Route::Hamming) {
        verb_print(1, "[hamming] distances " << stats.lo << ".." << stats.hi << " candidates "
                                             << stats.candidates << " scalar " << stats.scalar
                                             << " variables " << stats.variables << " thresholds "
                                             << stats.thresholds);
    }
    verb_print(1, method << " counted " << result->models << " models | work " << work.used());
    auto total = f.get_multiplier_weight()->dup();
    if (mode == 0)
        *total *= ArjunNS::FMpz(result->models);
    else
        *total *= ArjunNS::FMpq(result->mass);
    return Answer{std::move(total), result->models != 0};
} catch (const std::bad_alloc &) {
    return {};
}

// Make all eligibility checks before replacing any sampling set or weight.
void compact_unused(SimplifiedCNF &f, int mode, circuit::Budget &budget) {
    const unsigned n = f.nVars();
    if (n < 4096 || f.get_clauses().empty() || !budget.remaining()) return;
    uint64_t cost = 6ULL * n + f.get_clauses().size();
    for (const auto &c : f.get_clauses()) cost += 2 * c.size();
    if (cost > budget.remaining()) return;
    budget.charge(cost);
    std::vector<uint32_t> remap(n, UINT32_MAX);
    for (const auto &c : f.get_clauses())
        for (auto x : c) remap[x.var()] = 0;
    uint32_t used = 0;
    for (auto &x : remap)
        if (x == 0) x = used++;
    if (!used || n - used < n / 16) return;
    std::vector<uint32_t> visible, optional, erase;
    visible.reserve(std::min<size_t>(used, f.get_sampl_vars().size()));
    uint32_t unpriced = 0;
    auto extra = f.get_multiplier_weight()->dup();
    const auto &weights = f.get_weights();
    for (uint32_t v : f.get_sampl_vars()) {
        if (remap[v] != UINT32_MAX) {
            visible.push_back(v);
            continue;
        }
        // A visible free variable contributes the sum of its literal prices.
        // A hidden free variable has a witness for either value and costs 1.
        const auto it = weights.find(v);
        if (it == weights.end()) {
            ++unpriced;
            continue;
        }
        auto sum = it->second.pos->dup();
        *sum += *it->second.neg;
        *extra *= *sum;
        erase.push_back(v);
    }
    for (uint32_t v : f.get_opt_sampl_vars())
        if (remap[v] != UINT32_MAX) optional.push_back(v);
    // A separately priced optional variable has a different contract.
    size_t unused_weights = 0;
    for (const auto &w : weights) unused_weights += remap[w.first] == UINT32_MAX;
    if (unused_weights != erase.size()) return;
    if (unpriced) {
        mpz_class power = mpz_class(1) << unpriced;
        if (mode == 0)
            *extra *= ArjunNS::FMpz(power);
        else if (mode == 1)
            *extra *= ArjunNS::FMpq(power);
        else
            *extra *= ArjunNS::FComplex(mpq_class(power), mpq_class(0));
    }
    for (auto v : erase) f.unset_var_weight(v);
    f.set_sampl_vars(visible, true);
    f.set_opt_sampl_vars(optional);
    f.renumber_vars(remap, used);
    f.set_multiplier_weight(extra);
}

void install_remainder(SimplifiedCNF &f, const composition::Remainder &r) {
    SimplifiedCNF fresh(f.fg);
    fresh.new_vars(r.formula.n);
    std::vector<uint32_t> vars(r.formula.n);
    std::iota(vars.begin(), vars.end(), 0);
    fresh.set_sampl_vars(vars);
    std::vector<CMSat::Lit> row;
    for (const auto &c : r.formula.clauses) {
        row.clear();
        for (int x : c) row.emplace_back(circuit::var_of(x) - 1, x < 0);
        fresh.add_clause(row);
    }
    auto factor = f.get_multiplier_weight()->dup();
    *factor *= ArjunNS::FMpz(r.multiplier);
    fresh.set_multiplier_weight(factor);
    fresh.check_cnf_sampl_sanity();
    f = std::move(fresh);
}

std::optional<priced::Prices> read_prices(const SimplifiedCNF &f, int mode, const circuit::Projection &visible) {
    const priced::Price unit{1, 0};
    priced::Prices prices(f.nVars() + 1, {unit, unit});
    for (const auto &[v, w] : f.get_weights()) {
        if (v >= f.nVars() || !visible[v + 1]) return {};
        for (unsigned bit = 0; bit < 2; ++bit) {
            const auto *weight = bit ? w.pos.get() : w.neg.get();
            auto &price = prices[v + 1][bit];
            if (mode == 1) {
                auto *q = dynamic_cast<const ArjunNS::FMpq *>(weight);
                if (!q) return {};
                price.real = q->val;
            } else {
                auto *z = dynamic_cast<const ArjunNS::FComplex *>(weight);
                if (!z) return {};
                price = {z->real, z->imag};
            }
        }
    }
    return prices;
}

std::optional<Answer> finite_mass(const SimplifiedCNF &f, int mode, const circuit::Clauses &rows,
                                   const circuit::Projection &visible, uint64_t limit,
                                   const CounterConfiguration &conf, std::string *cert_text) {
    namespace color = finite_domain::color_projection;
    color::Prices prices(f.nVars() + 1, {1, 1});
    for (const auto &[v, w] : f.get_weights()) {
        auto *pos = dynamic_cast<const ArjunNS::FMpq *>(w.pos.get());
        auto *neg = dynamic_cast<const ArjunNS::FMpq *>(w.neg.get());
        if (mode != 1 || !pos || !neg || v >= f.nVars()) return {};
        if (!visible[v + 1] && (pos->val != 1 || neg->val != 1)) return {};
        prices[v + 1] = {neg->val, pos->val};
    }
    circuit::Budget budget(limit);
    std::string detail;
    namespace flat = finite_domain::flat_ternary;
    if (mode == 1 && f.nVars() <= flat::max_variables && rows.size() <= flat::max_rows &&
        std::all_of(rows.begin(), rows.end(), [](const auto &row) { return row.size() == 3; })) {
        auto z = flat::count(f.nVars(), rows, visible, prices, budget, conf.seed & 1, detail);
        if (!detail.empty())
            verb_print(1, "[flat-ternary] " << (z ? "counted " : "declined ") << detail
                                             << " | work " << budget.used());
        else
            verb_print(2, "[flat-ternary] declined | work " << budget.used());
        if (!z) return {};
        if (cert_text) *cert_text = "count 2\nTW\n";
        auto total = f.get_multiplier_weight()->dup();
        *total *= ArjunNS::FMpq(*z);
        return Answer{std::move(total), *z != 0}; // strictly positive literal prices
    }
    auto answer = color::count(f.nVars(), rows, visible, prices, budget, conf.seed & 1, detail, cert_text);
    if (!detail.empty())
        verb_print(1, "[color-projection] " << (answer ? "counted " : "declined ") << detail
                                            << " | work " << budget.used());
    else
        verb_print(2, "[color-projection] declined | work " << budget.used());
    if (!answer) return {};
    auto total = f.get_multiplier_weight()->dup();
    if (mode == 0) *total *= ArjunNS::FMpz(answer->models);
    else *total *= ArjunNS::FMpq(answer->mass);
    return Answer{std::move(total), answer->models != 0};
}

Result placements(const SimplifiedCNF &f, const Options &options, const CounterConfiguration &conf) {
    auto p = placement::decode(f.nVars(), f.get_clauses());
    if (!p) {
        verb_print(2, "[placement] not a labeled exact cover");
        return {};
    }
    placement::Stats st;
    auto answer = placement::count(*p, options.placement_budget, options.placement_max_domain, st);
    if (conf.verb) {
        std::ostringstream domains;
        for (auto d : st.domains) domains << " " << d;
        verb_print(1, "[placement] " << p->certificate << " exact cover: " << p->cells << " cells, "
                                     << p->scopes.size() << " labels, placements per label:" << domains.str()
                                     << " enum nodes: " << st.enum_nodes
                                     << " estimated join work: " << std::setprecision(3) << st.estimate
                                     << " join nodes: " << st.join_nodes << " memo hits: " << st.memo_hits
                                     << (st.fast_join ? " (bit-parallel join)" : "") << ": "
                                     << (answer ? "counted" : "over budget, counting normally"));
    }
    return answer;
}

// Feed the grouped methods during conversion. Keep the signed rows only
// when another method can use them, including on a grouped decline.
Result read_rows(const SimplifiedCNF &f, bool sweep, circuit::Clauses *rows,
                 const CounterConfiguration &conf) {
    grouped::Factors groups;
    bool eligible = sweep;
    std::optional<selector::Encoding> selectors;
    const auto &input = f.get_clauses();
    if (sweep && selector::Encoding::fits(f.nVars(), input.size())) selectors.emplace(f.nVars());
    if (rows) rows->reserve(input.size());
    circuit::Clause scratch;
    for (const auto &clause : input) {
        if (!rows && !eligible && !selectors) break;
        auto &row = rows ? rows->emplace_back() : scratch;
        row.clear();
        row.reserve(clause.size());
        for (auto l : clause) row.push_back((l.sign() ? -1 : 1) * int(l.var() + 1));
        if (selectors && !selectors->add(row)) selectors.reset();
        if (eligible) eligible = groups.add(row);
    }
    if (!sweep) return {};
    selector::RootStats stats;
    auto z = selectors ? selectors->solve(&stats) : std::nullopt;
    if (z) {
        verb_print(1, "[sweep] grouped root selector blocks "
                          << stats.blocks << " pairs-per-block " << stats.pairs_per_block << " rows "
                          << stats.rows << " method "
                          << (stats.witness_search ? "witness-search" : "subset-transform") << " work "
                          << stats.work);
    } else if (eligible) {
        z = grouped::solve(groups, f.nVars());
        if (z) verb_print(1, "[sweep] grouped root scopes " << groups.factors.size());
    }
    verb_print(1, "[sweep] grouped root " << (z ? "counted" : "declined"));
    return z;
}
} // namespace

// For SLOW_DEBUG: every method that can count it on its own, with little work, has to agree. `visible`: as in prove().
[[maybe_unused]] static void check_all(const unsigned n, const circuit::Clauses &rows, const circuit::Projection *visible,
                                       const Options &options, const mpz_class &count) {
    if (!circuit::within_limits(n, rows)) return;
    auto compare = [&](const Result &other, const std::string &name) {
        if (!other || *other == count) return;
        std::cerr << "ERROR: counted " << count << " models, but " << name << " counts " << *other << std::endl;
        std::abort();
    };
    constexpr uint64_t work = 10'000'000;
    std::string detail;
    if (visible) {
        compare(circuit::count_cnf(n, rows, std::min(options.limits.circuit, work), detail, visible), "circuit");
        return;
    }
    using composition::Limits;
    for (const auto method : {&Limits::finite, &Limits::circuit, &Limits::coverage, &Limits::relations, &Limits::labels,
                              &Limits::control, &Limits::elimination}) {
        Limits only{0, 0, 0, 0};
        only.*method = std::min(options.limits.*method, work);
        circuit::Budget budget(work);
        composition::Remainder partial;
        std::string name;
        const auto other = composition::count_whole(n, rows, only, budget, partial,
            [&](const char *method_name, bool, const std::string &, uint64_t) { name = method_name; });
        compare(other, name);
    }
}

static std::optional<Answer> try_direct(SimplifiedCNF &f, int mode, const Options &options,
                                         const CounterConfiguration &conf, uint64_t &csp_left) {

    // A strict show set defines a projection even without a type annotation.
    const auto original = f.nVars();
    const bool projected = f.get_projected() || f.get_sampl_vars().size() < original;
    if (projected && mode <= 1) {
        std::optional<project_enum::CanonicalFormula> canonical;
        if (options.hamming_work) {
            if (auto z = enumerate(f, mode, options.hamming_work, Route::Hamming, canonical, conf))
                return z;
        }
        if (options.threshold_work) {
            if (auto z = enumerate(f, mode, options.threshold_work, Route::Threshold, canonical, conf))
                return z;
        }
        if (options.project_work) {
            if (auto z = enumerate(f, mode, options.project_work, Route::Search, canonical, conf))
                return z;
        }
    }
    circuit::Budget extra(options.compose_work);
    // A count-2 certificate refers to original DIMACS variable identities.
    if (!options.cert_text) compact_unused(f, mode, extra);
    const auto n = f.nVars();
    auto write_projection = [&](const std::string &prefix = {}) {
        if (!options.cert_text) return;
        std::ostringstream cert;
        cert << "count 2\n" << prefix << "P ";
        for (auto v : f.get_sampl_vars()) cert << v+1 << ' ';
        cert << "0\n";
        *options.cert_text = cert.str();
    };
    if (original != n)
        verb_print(1, "[compact] removed " << original - n << " unused variables, active " << n);

    auto integer_answer = [&](const mpz_class &z) {
        SLOW_DEBUG_DO({
            circuit::Clauses rows;
            for (const auto &clause : f.get_clauses()) {
                rows.emplace_back();
                for (auto l : clause) rows.back().push_back((l.sign() ? -1 : 1) * int(l.var() + 1));
            }
            circuit::Projection visible(n + 1);
            for (auto v : f.get_sampl_vars()) visible[v + 1] = 1;
            check_all(n, rows, projected ? &visible : nullptr, options, z);
        });
        auto total = f.get_multiplier_weight()->dup();
        *total *= ArjunNS::FMpz(z);
        bool feasible = !total->is_zero();
        return Answer{std::move(total), feasible};
    };
    // Extend only the large unweighted projection case. The smaller
    // formulas retain the existing portfolio and work limits below.
    if (mode == 0 && projected && options.limits.circuit && f.get_weights().empty() &&
        queued_projection::eligible(n, f.get_clauses().size(), f.get_sampl_vars().size())) {
        uint64_t used = 0;
        std::string detail;
        auto result = circuit::with_budget(std::min<uint64_t>(80000000, options.limits.circuit),
            detail, &used, [&](circuit::Budget &work) {
                circuit::Clause show;
                for (auto v : f.get_sampl_vars()) show.push_back(v + 1);
                auto decode = [](auto l) { return (l.sign() ? -1 : 1) * int(l.var() + 1); };
                return queued_projection::count(n, f.get_clauses(), show, decode, work, detail);
            });
        if (result) {
            verb_print(1, "[queued-projection] counted " << detail << " | work " << used);
            write_projection();
            return integer_answer(*result);
        }
        verb_print(2, "[queued-projection] declined " << (detail.empty() ? "allocation failed" : detail)
                                                    << " | work " << used);
    }
    if (mode == 0 && projected && options.limits.circuit && f.get_weights().empty() &&
        n <= 100000 && f.get_clauses().size() <= 500000 &&
        !f.get_sampl_vars().empty() && f.get_sampl_vars().size() <= 384) {
        try {
            circuit::Clauses rows;
            circuit::Clause show;
            for (auto v : f.get_sampl_vars()) show.push_back(v + 1);
            size_t remaining = 4000000;
            for (const auto &cl : f.get_clauses()) {
                if (cl.size() > remaining) throw projected_forcing::Stop{};
                remaining -= cl.size();
                rows.emplace_back();
                for (auto l : cl)
                    rows.back().push_back((l.sign() ? -1 : 1) * int(l.var() + 1));
            }
            mpz_class models = 0;
            try {
                projected_forcing::Counter reduction(std::min<uint64_t>(60000000, options.limits.circuit));
                std::string trace;
                if (reduction.count(n, rows, show, models, options.cert_text ? &trace : nullptr)) {
                    write_projection(trace);
                    verb_print(1, "[projected-forcing] counted " << models);
                    return integer_answer(models);
                }
                verb_print(2, "[projected-forcing] declined " << reduction.reason << " | work "
                                                             << reduction.work.used());
            } catch (const projected_forcing::Stop &) {
                verb_print(2, "[projected-forcing] declined work limit");
            }
            uint64_t used = 0;
            std::string reason;
            try {
                if (symbolic_projection::count(n, rows, show, models,
                        std::min<uint64_t>(200'000'000, options.limits.circuit), &reason, &used)) {
                    write_projection();
                    verb_print(1, "[symbolic-projection] counted " << models << " | work " << used);
                    return integer_answer(models);
                }
            } catch (const projected_forcing::Stop &) {
                reason = "work limit";
            }
            verb_print(2, "[symbolic-projection] declined " << reason << " | work " << used);
        } catch (const std::bad_alloc &) {
            verb_print(2, "[projection] allocation failed");
        } catch (const projected_forcing::Stop &) {
            verb_print(2, "[projection] work limit");
        }
    }
    const bool ordinary = mode == 0 && !projected;
    const bool sweep = ordinary && conf.grouped_sweep && n <= 200000;
    auto limits = options.limits;
#ifdef GANAK_CONTROL_CADICAL
    if (ordinary) limits.enumerate = control::detail::enumerate;
#endif
    if (!conf.grouped_sweep) limits.coverage = 0;
    const bool enabled = mode == 0 ? (ordinary ? limits.enabled() : limits.circuit != 0)
                                   : options.priced_work && f.get_weighted() && n <= priced::max_variables &&
                                         f.get_clauses().size() <= priced::max_clauses;
    const bool retain = enabled && circuit::within_limits(n, f.get_clauses());
    composition::Remainder remainder;
    try {
        // A complete system of signed comparisons can exceed the row-copy
        // limit and the label allowance. Read the immutable literals in
        // place. Only a verified certificate reaches the long search.
        if (ordinary && options.comparison_work) {
            std::string detail;
            uint64_t used = 0;
            auto z = circuit::with_budget(options.comparison_work, detail, &used, [&](circuit::Budget &work) {
                return labels::comparisons::count(n, f.get_clauses(), work, detail);
            });
            if (z || used)
                verb_print((z ? 1 : 2), "[comparisons] " << (z ? "counted " : "declined ")
                                                         << (detail.empty() ? "no verified classes" : detail)
                                                         << " | work " << used);
            if (z) return integer_answer(*z);
        }
        // Huge exclusion matrices exceed the signed-row copy limit. Stream
        // the original immutable literals directly into the certificate.
        if (ordinary && !retain && limits.labels) {
            std::string detail;
            uint64_t used = 0;
            auto z = circuit::with_budget(limits.labels, detail, &used, [&](circuit::Budget &work) {
                return labels::count_raw(n, f.get_clauses(), work, detail);
            });
            verb_print((z ? 1 : 2), "[labels] " << (z ? "counted " : "declined ") << detail
                                                << " | work " << used);
            if (z) return integer_answer(*z);
        }
        if (ordinary && options.placement)
            if (auto z = placements(f, options, conf)) return integer_answer(*z);
        if (!sweep && !retain) return {};

        circuit::Clauses rows;
        if (auto z = read_rows(f, sweep, retain ? &rows : nullptr, conf)) return integer_answer(*z);
        if (!retain) return {};
        if (mode <= 1 && options.exclusion_work && conf.grouped_sweep) {
            uint64_t used = 0;
            unsigned required = 0;
            auto mass = coverage::exclusions(f, mode == 1, options.exclusion_work, used, required);
            verb_print((mass ? 1 : 2), "[exclusions] " << (mass ? "counted" : "declined")
                                                    << " rows " << required << " | work " << used);
            if (mass) {
                if (options.cert_text) {
                    std::ostringstream cert;
                    cert << "count 2\nQ ";
                    for (size_t j = 0; j < rows.size(); ++j)
                        if (!rows[j].empty() && std::all_of(rows[j].begin(), rows[j].end(), [](int l) { return l > 0; }))
                            cert << j+1 << ' ';
                    cert << "0\n";
                    *options.cert_text = cert.str();
                }
                if (mode == 0) return integer_answer(mass->get_num());
                auto total = f.get_multiplier_weight()->dup();
                *total *= ArjunNS::FMpq(*mass);
                return Answer{std::move(total), *mass != 0};
            }
        }
        auto report = [&](const char *name, bool success, const std::string &detail, uint64_t used) {
            verb_print((success ? 1 : 2), "[" << name << "] " << (success ? "counted " : "declined ")
                                              << detail << " | work " << used);
        };
        auto split = [&](const priced::Prices *prices) {
            circuit::Budget budget(options.condition_work);
            std::string info;
            auto mass = control::choices(n, rows, prices, budget, info, options.cert_text);
            if (budget.used()) report("choices", bool(mass), info, budget.used());
            return mass;
        };
        if (ordinary) {
            if (limits.control && options.condition_work)
                if (auto mass = split(nullptr)) return integer_answer(mass->get_num());
            if (auto z = composition::count_whole(n, rows, limits, extra, remainder, report)) {
                if (options.cert_text) finite_domain::write_one_hot(n, rows, *options.cert_text);
                return integer_answer(*z);
            }
            if (limits.control && options.condition_work) {
                control::PrefixCounter prefix = nullptr;
#ifdef GANAK_CONTROL_CADICAL
                prefix = control::prefix::extended;
#endif
                const auto &rest = remainder.formula;
                std::string detail;
                uint64_t used = 0;
                auto z = circuit::with_budget(options.condition_work, detail, &used, [&](circuit::Budget &b) {
                    if (remainder.completed)
                        return control::extend(rest.n, rest.clauses, b, detail, prefix);
                    return control::extend(n, rows, b, detail, prefix);
                });
                report("conditioning", bool(z), detail, used);
                if (z) return integer_answer(remainder.completed ? *z * remainder.multiplier : *z);
            }
        } else {
            circuit::Projection visible(n + 1);
            for (auto v : f.get_sampl_vars()) visible[v + 1] = 1;
            if (mode <= 1 && limits.finite && n <= finite_domain::color_projection::max_vars &&
                rows.size() <= finite_domain::color_projection::max_rows)
                if (auto z = finite_mass(f, mode, rows, visible, limits.finite, conf, options.cert_text)) return z;
            if (csp_left) {
                const auto trial = std::min(csp_left, projected_csp::trial_limit);
                csp_left -= trial;
                // Keep the reserve only if the trial exhausts its budget
                // and its sample permits a retry after the other routes.
                if (auto z = projected_csp::count(f, mode, trial, conf, &csp_left, options.cert_text)) return z;
            }
            std::string detail;
            if (mode == 0) {
                uint64_t used = 0;
                auto z = circuit::count_cnf(n, rows, limits.circuit, detail, &visible, &used);
                report("circuit", bool(z), detail, used);
                if (z) { write_projection(); return integer_answer(*z); }
                if (used < limits.circuit) {
                    circuit::Budget budget(limits.circuit - used);
                    detail.clear();
                    auto q = circuit::count_products(n, rows, visible, nullptr, budget, detail);
                    report("products", bool(q), detail, budget.used());
                    if (q) {
                        write_projection();
                        return integer_answer(q->get_num());
                    }
                }
                if (limits.coverage) {
                    z = coverage::project_selectors(n, rows, visible, limits.coverage, detail, &used);
                    report("projected-selectors", bool(z), detail, used);
                    if (z) { write_projection(); return integer_answer(*z); }
                }
                if (options.witness_work) {
                    z = circuit::with_budget(options.witness_work, detail, &used, [&](circuit::Budget &work) {
                        return circuit::count_witness(n, rows, visible, work, detail);
                    });
                    report("witness", bool(z), detail, used);
                    if (z) { write_projection(); return integer_answer(*z); }
                }
            } else {
                circuit::Budget budget(options.priced_work);
                auto prices = read_prices(f, mode, visible);
                if (!prices) return {};
                auto mass = priced::count(n, rows, visible, *prices, budget, detail);
                report("priced", bool(mass), detail, budget.used());
                if (!mass && mode == 1 && projected && budget.remaining()) {
                    detail.clear();
                    auto q = circuit::count_products(n, rows, visible, &*prices, budget, detail);
                    report("products", bool(q), detail, budget.used());
                    if (q) {
                        write_projection();
                        mass = priced::Answer{{*q, 0}, *q != 0};
                    }
                }
                if (mass) {
                    if (mode == 1 && options.cert_text && options.cert_text->empty()) write_projection();
                    auto total = f.get_multiplier_weight()->dup();
                    if (mode == 1)
                        *total *= ArjunNS::FMpq(mass->total.real);
                    else
                        *total *= ArjunNS::FComplex(mass->total.real, mass->total.imag);
                    return Answer{std::move(total), mass->feasible};
                }
                if (!projected && mode == 1 && options.condition_work && limits.control) {
                    if (auto z = split(&*prices)) {
                        auto total = f.get_multiplier_weight()->dup();
                        *total *= ArjunNS::FMpq(*z);
                        return Answer{std::move(total), *z != 0};
                    }
                }
            }
        }
    } catch (const std::bad_alloc &) {
        return {};
    }
    if (remainder.completed) {
        install_remainder(f, remainder);
        verb_print(1, "[composition] factored " << remainder.completed << " component(s), remaining "
                                                << remainder.formula.n << " variables");
    }
    return {};
}

std::optional<Answer> count(SimplifiedCNF &f, int mode, const Options &options,
                            const CounterConfiguration &conf) {
    if (mode < 0 || mode > 2 || (mode == 0 && f.get_weighted()) || f.get_num_no_touch() ||
        f.get_num_quant_blocks() || !f.get_red_clauses().empty())
        return {};

    // This fallback works directly on the CNF. It is independent of the
    // circuit and priced row-copy gates, and runs after their early returns.
    const bool projected = f.get_projected() || f.get_sampl_vars().size() < f.nVars();
    uint64_t csp_left = projected && mode <= 1 ? options.projected_csp_work : 0;
    if (auto z = try_direct(f, mode, options, conf, csp_left)) return z;
    if (!csp_left) return {};
    return projected_csp::count(f, mode, csp_left, conf, nullptr, options.cert_text);
}

// The parity counter's own count, when it has one, has to be the proven one.
static void check_count(const circuit::CountProof &proof, const circuit::Formula &formula, const Options &options) {
    std::string detail;
    const auto other = circuit::with_budget(std::min<uint64_t>(options.limits.circuit, 10'000'000), detail, nullptr,
        [&](circuit::Budget &work) { return circuit::count_affine(formula, work, detail); });
    if (other && *other != proof.count) {
        std::cerr << "ERROR: the count proof is for " << proof.count << " models, but there are " << *other << std::endl;
        std::abort();
    }
}

// Rule `z`: CryptoMiniSat finds that there is no solution. The budget is in thousandths of a conflict.
// Otherwise the solution, if it found one, is in `model`.
static std::optional<circuit::CountProof> prove_unsat(const circuit::Formula &formula, circuit::Budget &budget, std::string &detail,
                                                      const std::string &temp_file, std::vector<CMSat::lbool> &model) {
    model.clear();
    std::vector<int64_t> number; // in the proof, of each clause given to the solver
    std::vector<std::vector<CMSat::Lit>> rows;
    for (size_t i = 0; i < formula.clauses.size(); ++i) {
        std::vector<CMSat::Lit> row;
        for (int l : formula.clauses[i]) row.emplace_back(circuit::var_of(l) - 1, l < 0);
        if (row.empty()) {
            detail = "empty clause";
            return circuit::CountProof{0, count_proof::keep_all(formula.clauses.size()) + "f\n"};
        }
        if (!SimplifiedCNF::normalize_clause(row)) continue;
        number.push_back(int64_t(i));
        rows.push_back(std::move(row));
    }
    SatProof log;
    CMSat::SATSolver solver;
    log.start(solver, temp_file, rows.size(), true);
    solver.new_vars(formula.n);
    for (const auto &row : rows)
        if (!solver.add_clause(row)) break;
    solver.set_max_confl(budget.remaining() / 1000);
    // finds the XORs, which solve() does only after many conflicts
    auto answer = solver.simplify();
    if (answer == CMSat::l_Undef) answer = solver.solve();
    detail = "work limit";
    if (answer == CMSat::l_Undef) budget.charge(budget.remaining() + 1);
    budget.charge(std::min(budget.remaining(), 1000 * solver.get_sum_conflicts()));
    if (answer == CMSat::l_True) {
        detail = "there is a solution";
        model = solver.get_model();
        return {};
    }

    using Kind = SatProof::Kind;
    struct Step {
        Kind kind;
        std::vector<int> row;
        std::vector<int64_t> hints; // clauses of the formula, then the steps, by position; for sums only steps
        int64_t number = -1;        // of those that the last step needs
    };
    std::vector<Step> steps;
    std::unordered_map<int64_t, int64_t> clause, equation;
    const auto inputs = int64_t(formula.clauses.size());
    log.read([&](int64_t id, const std::vector<int> &row, const SatProof::Ids &hints, Kind kind) {
        Step s{kind, row, {}};
        for (int64_t h : hints)
            s.hints.push_back(kind == Kind::sum            ? equation.at(h)
                              : h <= int64_t(rows.size()) ? number.at(size_t(h) - 1)
                                                          : inputs + clause.at(h));
        (kind == Kind::equation ? equation : clause)[id] = int64_t(steps.size());
        steps.push_back(std::move(s));
    });
    steps.back().number = 0;
    for (size_t i = steps.size(); i--;)
        if (steps[i].number == 0) {
            for (int64_t h : steps[i].hints)
                if (const int64_t k = steps[i].kind == Kind::sum ? h : h - inputs; k >= 0) steps[size_t(k)].number = 0;
        }

    std::string out;
    int64_t clauses = inputs, equations = 0, used = 0;
    for (Step &s : steps) {
        if (s.number) continue;
        ++used;
        s.number = s.kind == Kind::equation ? equations++ : clauses++;
        out += s.kind == Kind::equation ? "x " : s.kind == Kind::sum ? "s " : "";
        for (int l : s.row) out += std::to_string(l) + ' ';
        out += "0 ";
        count_proof::word(out, s.hints.size());
        for (int64_t h : s.hints)
            count_proof::word(out, s.kind == Kind::sum ? steps[size_t(h)].number : h < inputs ? h : steps[size_t(h - inputs)].number);
        out += '\n';
    }
    const auto n = std::to_string(used);
    detail = "no solution, " + n + " steps";
    return circuit::CountProof{0, count_proof::keep_all(formula.clauses.size()) + "z " + n + '\n' + out};
}

// At most `limit` solutions, each on a line `M`, and the proof that there is no other.
static std::optional<circuit::CountProof> prove_solutions(circuit::Formula formula, const circuit::Projection *visible, unsigned limit,
                                                          circuit::Budget &budget, std::string &detail, const std::string &temp_file) {
    std::string lines;
    std::vector<CMSat::lbool> model;
    for (unsigned found = 0;; ++found) {
        auto proof = prove_unsat(formula, budget, detail, temp_file, model);
        if (proof) {
            proof->count = found;
            proof->text.insert(proof->text.find('\n') + 1, lines);
            if (found) detail = std::to_string(found) + " solutions, then " + detail;
            return proof;
        }
        if (model.empty() && formula.n) return {};
        if (found == limit) {
            if (limit) detail = "more than " + std::to_string(limit) + " solutions";
            return {};
        }
        circuit::Clause block;
        lines += "M ";
        for (int v = 1; v <= int(formula.n); ++v) {
            const bool value = model[size_t(v) - 1] == CMSat::l_True;
            if (value) count_proof::word(lines, v);
            if (!visible || (*visible)[size_t(v)]) block.push_back(value ? -v : v);
        }
        lines += "0\n";
        formula.clauses.push_back(std::move(block));
    }
}

// The input, and if it is projected, CNFs with the same count that are not.
static std::vector<count_proof::Unprojected> without_projection(const circuit::Formula &formula, const circuit::Projection *visible,
                                                                const Options &options, const CounterConfiguration &conf) {
    std::vector<count_proof::Unprojected> r;
    r.push_back({formula, ""});
    if (!visible) return r;
    for (const bool define_first : {true, false}) {
        circuit::Budget budget(options.limits.circuit);
        std::string detail = "work limit";
        std::optional<count_proof::Unprojected> plain;
        try {
            plain = count_proof::remove_projection(formula, *visible, define_first, budget, detail);
        } catch (const circuit::OutOfBudget &) {
        }
        verb_print(1, "[certify] projection " << (plain ? "removed, " : "not removed, ") << detail << " | work " << budget.used());
        if (plain && r.back().steps != plain->steps) r.push_back(std::move(*plain));
    }
    return r;
}

std::optional<circuit::CountProof> prove(const circuit::Formula &formula, const circuit::Projection *visible, const Options &options,
                                         const CounterConfiguration &conf) {
    if (formula.n && !circuit::within_limits(formula.n, formula.clauses)) {
        verb_print(1, "[certify] the CNF is too large for the direct counters");
        return {};
    }
    const auto forms = without_projection(formula, visible, options, conf);
    struct Prover {
        const char *name;
        std::function<std::optional<circuit::CountProof>(const circuit::Formula &, circuit::Budget &, std::string &)> run;
        uint64_t limit; // 0: not to be used, as the counter itself
        bool projected = false; // takes the input as it is
        std::vector<char> hopeless = {}; // by form
    };
    auto solutions = [&](unsigned limit) {
        return [&, limit](const circuit::Formula &f, circuit::Budget &budget, std::string &detail) {
            return prove_solutions(f, visible, limit, budget, detail, options.temp_file);
        };
    };
    std::vector<Prover> provers = {
        {"sat", solutions(0), 10'000'000'000, true},
        {"blocks", selector::prove_blocks, options.limits.circuit},
        {"domains", finite_domain::prove_domains, options.limits.finite},
        {"labels", finite_domain::prove_labels, std::max(options.limits.finite, options.limits.labels)},
        {"placement", placement::prove_placement, options.placement ? options.placement_budget : 0},
        {"circuit", circuit::prove_circuit, options.limits.circuit},
        {"control", circuit::prove_control, options.limits.control ? options.condition_work : 0},
        {"parity", circuit::prove_affine, options.limits.circuit},
        {"inputs", circuit::prove_forward, options.limits.circuit},
        {"join", [&](const circuit::Formula &f, circuit::Budget &b, std::string &d) { return circuit::prove_join(f, visible, b, d); },
         options.limits.circuit},
        {"relations", relations::prove_relations, options.limits.relations},
        {"solutions", solutions(16), 10'000'000'000, true},
    };
    // CNFs that were projected mostly are circuits, on which `labels` only wastes its large allowance.
    if (visible) std::rotate(provers.begin() + 3, provers.begin() + 4, provers.end());
    if (!options.prover.empty()) {
        std::erase_if(provers, [&](const Prover &p) { return p.name != options.prover; });
        if (provers.empty()) {
            std::cerr << "ERROR: --prover: there is no " << options.prover << ", see --help" << std::endl;
            std::exit(EXIT_FAILURE);
        }
    }
    for (Prover &p : provers) p.hopeless.resize(forms.size());
    // Each in turn with a small allowance first: which one is fast is not known before.
    for (const uint64_t allowance : {uint64_t(10'000'000), uint64_t(200'000'000), uint64_t(3'000'000'000),
                                     uint64_t(10'000'000'000)}) {
        for (Prover &p : provers) {
            for (size_t i = 0; i < (p.projected ? 1 : forms.size()); ++i) {
                if (p.hopeless[i] || !p.limit || (visible && p.projected != (i == 0))) continue;
                circuit::Budget budget(std::min(allowance, p.limit));
                std::string detail;
                std::optional<circuit::CountProof> proof;
                try {
                    proof = p.run(forms[i].formula, budget, detail);
                } catch (const circuit::OutOfBudget &) {
                }
                verb_print(1, "[certify] " << p.name << (proof ? ": counted, " : ": declined, ") << detail << " | work " << budget.used());
                if (proof) {
                    if (!visible || !p.projected) check_count(*proof, forms[i].formula, options);
                    SLOW_DEBUG_DO(check_all(formula.n, formula.clauses, visible, options, proof->count));
                    proof->text.insert(proof->text.find('\n') + 1, forms[i].steps);
                    return proof;
                }
                p.hopeless[i] = budget.remaining() || allowance >= p.limit;
            }
        }
    }
    return {};
}
} // namespace GanakInt::root
