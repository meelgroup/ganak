// SPDX-License-Identifier: MIT
#include "root_count.hpp"
#include "projected_forcing.hpp"
#include "queued_projection.hpp"
#include "symbolic_projection.hpp"
#include "projected_csp.hpp"
#include "coverage/exclusions.hpp"
#include "control/choices.hpp"
#include "circuit/forward.hpp"
#include "clause_view.hpp"
#include "arc_conflicts.hpp"
#include "arc_process.hpp"
#include "arc_prices.hpp"
#include "transversal.hpp"
#include "cover_diagram.hpp"
#include "upsets.hpp"
#include "tensors.hpp"
#include "project/guarded.hpp"
#include "project/project_canonical.hpp"
#include "project/project_hamming.hpp"
#include "project/project_threshold.hpp"
#include "polarity/count.hpp"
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
#include "labels/weighted_order.hpp"
#include "labels/path_order.hpp"
#include "labels/decode.hpp"
#include "count_proof/hide.hpp"
#include "count_proof/problem.hpp"
#include "proof/sat_proof.hpp"
#ifdef GANAK_CONTROL_CADICAL
#include "control/enumerate.hpp"
#include "project/cover.hpp"
#include "project/horn.hpp"
#include "project/greedy.hpp"
#include "project/order_witness.hpp"
#include "circuit/completion.hpp"
#include "control/prefix.hpp"
#endif

#include <cryptominisat5/cryptominisat.h>

#include <algorithm>
#include <functional>
#include <numeric>
#include "utils/time_mem.hpp"
#include <treedecomp/IFlowCutter.hpp>
#include <treedecomp/graph.hpp>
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
                                const CounterConfiguration &conf, uint64_t &spent) try {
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
    struct Note {
        const circuit::Budget &work;
        uint64_t &spent;
        ~Note() { spent += work.used(); }
    } note{work, spent};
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

void report_polarity_plan(polarity::Stage stage, const char *plan, uint64_t work) {
    if (stage == polarity::Stage::Plan)
        cout << "c o [polarity] plan " << plan << " | work " << work << endl;
    else if (stage == polarity::Stage::Prediction)
        cout << "c o [polarity] " << plan << " | predicted work " << work << endl;
    else
        cout << "c o [polarity] " << plan << " | prior work " << work << endl;
}

// Hidden variables forced one way only: see polarity/count.hpp.
std::optional<Answer> polarity_count(const Later &f, uint64_t limit, const CounterConfiguration &conf,
                                     bool &shape, uint64_t join_limit = UINT64_MAX) try {
    polarity::Stats stats;
    std::string detail;
    const auto z = polarity::count(f.n, f.rows, f.visible, limit, stats, detail, nullptr,
                                   conf.verb >= 2 ? report_polarity_plan : nullptr, join_limit);
    shape = stats.shape;
    if (conf.verb == 1 && stats.fallback)
        verb_print(1, "[polarity] sweep-fallback | prior work " << *stats.before_sweep);
    if (!z) {
        verb_print(2, "[polarity] declined " << detail << " functions " << stats.functions << " variables "
                                               << stats.visible << " nodes " << stats.nodes << " peak states "
                                               << stats.peak << " states " << stats.states << " shared " << stats.shared << " slices "
                                               << stats.slices << " | build work " << stats.build_work
                                               << " work " << stats.work);
        return {};
    }
    verb_print(1, "[polarity] counted functions " << stats.functions << " gates " << stats.gates << " variables "
                                                   << stats.visible << " nodes " << stats.nodes << " peak states "
                                                   << stats.peak << " states " << stats.states << " shared " << stats.shared << " slices "
                                                   << stats.slices << (stats.polynomial ? " polynomial" : "") << (stats.fallback ? " sweep-fallback" : "") << " | work " << stats.work);
    auto total = f.multiplier->dup();
    *total *= ArjunNS::FMpz(*z);
    return Answer{std::move(total), *z != 0};
} catch (const std::bad_alloc &) {
    return {};
}

// Scale each visible pair by a common denominator. Every visible
// assignment picks exactly one of the two weights. With strictly positive
// prices a zero sum also certifies infeasibility.
bool scale_prices(const SimplifiedCNF &f, const Later &copy, const CounterConfiguration &conf,
                  polarity::Prices &prices, mpz_class &denominator) {
    for (const auto &[v, price] : f.get_weights()) {
        if (v >= copy.n || !copy.visible[v+1]) {
            verb_print(2, "[polarity] weighted declined hidden weight");
            return false;
        }
        const auto *pos = dynamic_cast<const ArjunNS::FMpq *>(price.pos.get());
        const auto *neg = dynamic_cast<const ArjunNS::FMpq *>(price.neg.get());
        if (!pos || !neg) return false;
        if (pos->val <= 0 || neg->val <= 0) {
            verb_print(2, "[polarity] weighted declined nonpositive weight");
            return false;
        }
        mpz_class scale;
        mpz_lcm(scale.get_mpz_t(), pos->val.get_den_mpz_t(), neg->val.get_den_mpz_t());
        denominator *= scale;
        if (mpz_sizeinbase(denominator.get_mpz_t(), 2) > 8192) return false;
        prices[v+1] = {neg->val.get_num() * (scale / neg->val.get_den()),
                       pos->val.get_num() * (scale / pos->val.get_den())};
    }
    return true;
}

// Mode 1: count with the scaled prices. There is no sweep fallback or
// long attempt for the weighted counter.
std::optional<Answer> weighted_polarity(const SimplifiedCNF &f, Later &copy, const Options &options,
                                        const CounterConfiguration &conf) {
    polarity::Prices prices;
    mpz_class denominator = 1;
    if (!scale_prices(f, copy, conf, prices, denominator)) return {};
    polarity::Stats stats;
    std::string detail;
    const auto z = polarity::count(copy.n, copy.rows, copy.visible, options.polarity_work, stats, detail, &prices,
                                   conf.verb >= 2 ? report_polarity_plan : nullptr);
    if (!z) {
        verb_print(2, "[polarity] weighted declined " << detail << " | work " << stats.work);
        return {};
    }
    verb_print(1, "[polarity] weighted counted functions " << stats.functions << " shared " << stats.shared
                      << " states " << stats.states << " peak " << stats.peak << " slices " << stats.slices
                      << " | build work " << stats.build_work << " work " << stats.work);
    mpq_class mass(*z, denominator);
    mass.canonicalize();
    *copy.multiplier *= ArjunNS::FMpq(mass);
    return Answer{std::move(copy.multiplier), *z != 0};
}

std::optional<Answer> polarity_route(const SimplifiedCNF &f, const Options &options, const CounterConfiguration &conf,
                                     std::unique_ptr<Later> *later, int mode) try {
    const uint32_t n = f.nVars();
    const auto &input = f.get_clauses();
    if (f.get_sampl_vars().size() >= n || input.size() > 20'000'000) return {};
    auto copy = std::make_unique<Later>();
    copy->n = n;
    copy->visible.assign(n + 1, 0);
    for (auto v : f.get_sampl_vars()) copy->visible[v + 1] = 1;
    copy->rows.reserve(input.size());
    for (const auto &clause : input) {
        auto &row = copy->rows.emplace_back();
        row.reserve(clause.size());
        for (auto l : clause) row.push_back((l.sign() ? -1 : 1) * int(l.var() + 1));
    }
    copy->multiplier = f.get_multiplier_weight()->dup();
    if (mode == 1) return weighted_polarity(f, *copy, options, conf);
    bool shape = false;
    const uint64_t join_limit = options.polarity_join_work ? options.polarity_join_work : UINT64_MAX;
    auto z = polarity_count(*copy, options.polarity_work, conf, shape, join_limit);
    if (!z && shape && later && options.polarity_decisions && options.polarity_later_work > options.polarity_work)
        *later = std::move(copy);
    return z;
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

std::optional<mpq_class> arc_mass(const SimplifiedCNF &f, int mode, const circuit::Clauses &rows,
                                  circuit::Budget &budget, bool layered) {
    std::vector<arc_conflicts::Price> prices;
    if (mode == 1) {
        if (budget.remaining() < f.nVars() + rows.size()) return {};
        budget.charge(f.nVars() + rows.size());
        if (!(layered ? arc_prices::candidate : arc_conflicts::candidate)(f.nVars(), rows)) return {};
        prices.resize(f.nVars() + 1, {1, 1});
        for (const auto &[v, w] : f.get_weights()) {
            auto *pos = dynamic_cast<const ArjunNS::FMpq *>(w.pos.get());
            auto *neg = dynamic_cast<const ArjunNS::FMpq *>(w.neg.get());
            if (!pos || !neg || v >= f.nVars()) return {};
            prices[v + 1] = {neg->val, pos->val};
        }
    }
    if (layered) return arc_prices::count(f.nVars(), rows, prices, budget);
    return arc_conflicts::count(f.nVars(), rows, prices, budget);
}

std::optional<priced::Prices> read_prices(const SimplifiedCNF &f, int mode, const circuit::Projection &visible) {
    const priced::Price unit{1, 0};
    priced::Prices prices(f.nVars() + 1, {unit, unit});
    for (const auto &[v, w] : f.get_weights()) {
        if (v >= f.nVars() || !visible[v + 1]) return {};
        for (unsigned bit = 0; bit < 2; ++bit) {
            const auto *weight = bit ? w.pos.get() : w.neg.get();
            auto &price = prices[v + 1][bit];
            if (mode == 0) return {};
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

std::optional<priced::Answer> count_prices(const SimplifiedCNF &f, int mode, const circuit::Clauses &rows,
                                           const circuit::Projection &visible, circuit::Budget &budget,
                                           std::string &detail, const priced::Limits *limits = nullptr,
                                           const std::vector<unsigned> *hint = nullptr,
                                           uint64_t *postponed = nullptr) {
    auto prices = read_prices(f, mode, visible);
    if (!prices) return {};
    return priced::count(f.nVars(), rows, visible, *prices, budget, detail, limits ? *limits : priced::Limits{}, hint,
                         postponed);
}

std::optional<Answer> finite_mass(const SimplifiedCNF &f, int mode, const circuit::Clauses &rows,
                                   const circuit::Projection &visible, uint64_t limit,
                                   const CounterConfiguration &conf, std::string *cert_text, uint64_t &spent) {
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
    struct Note {
        const circuit::Budget &work;
        uint64_t &spent;
        ~Note() { spent += work.used(); }
    } note{budget, spent};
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

Result placements(const SimplifiedCNF &f, const Options &options, const CounterConfiguration &conf,
                  uint64_t budget, uint64_t &spent) {
    auto p = placement::decode(f.nVars(), f.get_clauses());
    if (!p) {
        verb_print(2, "[placement] not a labeled exact cover");
        return {};
    }
    placement::Stats st;
    auto answer = placement::count(*p, budget, options.placement_max_domain, st);
    spent += st.enum_nodes + st.join_nodes;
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

// Elimination order of a tree decomposition of the primal graph: bags
// from the leaves up, each removing the variables absent from its parent.
// Then every variable meets only live neighbors from its own bag. Without
// `cuts` the decomposition is the best of the min-degree orders, which costs
// next to nothing. With them FlowCutter also runs a ninth of the counter's
// iterations: in the measurements the later ones gained one unit of width
// on 2 of 130 formulas and took nine tenths of the time.
std::optional<std::vector<unsigned>> decomposition_order(unsigned n, const circuit::Clauses &rows,
                                                         const CounterConfiguration &conf, bool cuts, int &width) {
    if (n < 2) return {};
    TWD::Graph primal(n);
    uint64_t pairs = 0;
    for (const auto &row : rows) {
        if ((pairs += row.size() * row.size()) > 4'000'000) return {};
        for (int x : row)
            for (int y : row)
                if (circuit::var_of(x) < circuit::var_of(y))
                    primal.addEdge(circuit::var_of(x) - 1, circuit::var_of(y) - 1);
    }
    // Not the graphs that the counter does not decompose either
    const double edges = primal.numEdges();
    if (!primal.numEdges() || (int64_t)primal.numEdges() > conf.td_max_edges ||
        edges > conf.td_max_density * n * n || edges > double(conf.td_max_edge_var_ratio) * n)
        return {};
    TWD::IFlowCutter cutter(primal.numNodes(), primal.numEdges(), 0);
    cutter.importGraph(primal);
    const double start = cpu_time();
    auto td = cutter.constructTD(conf.td_steps, cuts ? conf.td_iters / 9 : 0, conf.td_band_pct, conf.td_dense_pct);
    width = td.width();
    verb_print(2, "[priced] order of a decomposition " << (cuts ? "with" : "without") << " cuts: width " << width
                  << " T: " << cpu_time() - start);
    const auto &bags = td.Bags();
    const auto &tree = td.get_adj_list();
    if (bags.empty() || tree.size() != bags.size()) return {};
    std::vector<int> parent(bags.size(), -2), walk;
    std::vector<unsigned> position(n + 1, UINT32_MAX);
    std::vector<uint8_t> above(n);
    unsigned next = 0;
    for (size_t root = 0; root < bags.size(); ++root) {
        if (parent[root] != -2) continue;
        parent[root] = -1;
        const size_t base = walk.size();
        walk.push_back(int(root));
        for (size_t i = base; i < walk.size(); ++i)
            for (int b : tree[walk[i]])
                if (parent[b] == -2) {
                    parent[b] = walk[i];
                    walk.push_back(b);
                }
    }
    // Reversed breadth-first order visits every bag after its subtree.
    for (size_t i = walk.size(); i--;) {
        const int b = walk[i];
        if (parent[b] >= 0)
            for (int v : bags[parent[b]]) above[v] = 1;
        for (int v : bags[b])
            if (!above[v] && position[v + 1] == UINT32_MAX) position[v + 1] = next++;
        if (parent[b] >= 0)
            for (int v : bags[parent[b]]) above[v] = 0;
    }
    for (unsigned v = 1; v <= n; ++v)
        if (position[v] == UINT32_MAX) position[v] = next++;
    position[0] = 0;
    return position;
}

// Feed the grouped methods during conversion. Keep the signed rows only
// when another method can use them, including on a grouped decline.
Result read_rows(const SimplifiedCNF &f, bool sweep, circuit::Clauses *rows,
                 const CounterConfiguration &conf, uint64_t selector_work, uint64_t &spent) {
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
    auto z = selectors ? selectors->solve(&stats, selector_work) : std::nullopt;
    spent += stats.work;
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

// Both views spend from the same three ceilings. A declined normalization
// cannot reset a multi-million-operation witness search.
struct WitnessLimits {
    uint64_t cover = 0, rules = 0, strategy = 0;
    template<class Run>
    auto attempt(circuit::Budget &pool, uint64_t &left, Run run) {
        const auto start = pool.used();
        auto result = pool.limited(left, run);
        left -= pool.used() - start;
        return result;
    }
};

static std::optional<Answer> try_direct(SimplifiedCNF &f, int mode, const Options &options,
                                         const CounterConfiguration &conf, uint64_t &csp_left,
                                         WitnessLimits &limits_left, uint64_t *pool = nullptr);

// --unicert: the count of a route, with its proof if there is one. The proofs by tables and by a witness cover do not
// follow the route: with `strict` they come first. If there is none, the route may still leave its own witnesses
// (WitnessRecord), and if they do not give a proof either, its count is not used: then the search counts, which writes
// its own proof.
template<class Route>
static std::optional<Answer> with_proof(const Options &options, const CounterConfiguration &conf, Route route) {
    RouteCert *cert = options.unicert;
    if (!cert) return route(options);
    WitnessRecord record;
    Options recording = options;
    recording.witnesses = options.cover.witnesses ? &record : nullptr;
    auto prove = [&](const bool from_route) -> std::optional<RouteCert::Address> {
        cover_cert::Stats cover;
        if (!from_route) {
            table_cert::Stats stats;
            const auto counted = options.tables.width ? table_cert::prove(*cert, options.tables, stats) : std::nullopt;
            if (counted) {
                verb_print(1, "[unicert] proof by tables: " << stats.tables << " tables, width " << stats.width << ", "
                              << stats.cells << " numbers | work " << stats.work);
                return counted;
            }
            verb_print(1, "[unicert] no proof by tables: " << (options.tables.width ? stats.why : "switched off")
                          << " | work " << stats.work);
        }
        // For a projected problem: almost every way to set the shown variables is part of a model
        const auto temp = cert->out.temp_name() + ".sat";
        const auto covered = !options.cover.witnesses ? std::nullopt
            : from_route ? cover_cert::prove(*cert, options.cover, cover, temp, &record)
                         : cover_cert::prove(*cert, options.cover, cover, temp);
        if (covered)
            verb_print(1, "[unicert] proof by a witness cover: " << cover.dropped << " blocked clauses, " << cover.kept
                          << " others, " << (cover.guarded ? std::to_string(cover.guarded) + " witnesses of the route with cubes in "
                                + std::to_string(cover.families) + " families, "
                              : cover.strategies ? std::to_string(cover.strategies)
                                + (from_route ? " witnesses of the route with " : " strategies with ")
                                + std::to_string(cover.gates) + " gates, " : std::to_string(cover.witnesses) + " witnesses, ")
                          << (cover.cube < 0 ? "no rejected cube" : "a rejected cube of " + std::to_string(cover.cube) + " literals")
                          << ", " << cover.steps << " proof steps | work " << cover.work);
        else
            verb_print(1, "[unicert] no proof by " << (from_route ? "the witnesses of the route: " : "a witness cover: ")
                          << (options.cover.witnesses ? cover.why : "switched off") << " | work " << cover.work);
        return covered;
    };
    if (cert->strict) {
        const auto counted = prove(false);
        std::optional<Answer> z;
        try {
            z = route(recording);
        } catch (...) {
            if (counted) cert->cancel();
            throw;
        }
        if (counted) {
            if (z) cert->done(*counted);
            else cert->cancel();
            return z;
        }
        if (!z) return z;
        if (!record.empty())
            if (const auto by_route = prove(true)) {
                cert->done(*by_route);
                return z;
            }
        verb_print(1, "[unicert] a direct route counted without a proof: its count is not used");
        return std::nullopt;
    }
    auto z = route(recording);
    if (z) {
        auto counted = prove(false);
        if (!counted && !record.empty()) counted = prove(true);
        if (counted) cert->done(*counted);
    }
    return z;
}

// The cheap exact recognisers first (try_direct, on the normalized view and
// then on the input, with a short trial of the projected CSP counter on the
// input), then the polarity counter, then the rest of the projected CSP
// allowance; the general search after all of them declined.
static std::optional<Answer> count_input(SimplifiedCNF &f, int mode, const Options &options,
                                          const CounterConfiguration &conf, std::unique_ptr<Later> *later);

std::optional<Answer> count(SimplifiedCNF &f, int mode, const Options &options,
                            const CounterConfiguration &conf, std::unique_ptr<Later> *later) {
    return with_proof(options, conf, [&](const Options &with) { return count_input(f, mode, with, conf, later); });
}

static std::optional<Answer> count_input(SimplifiedCNF &f, int mode, const Options &options,
                                          const CounterConfiguration &conf, std::unique_ptr<Later> *later) {
    if (mode < 0 || mode > 2 || (mode == 0 && f.get_weighted()) || f.get_num_no_touch() ||
        f.get_num_quant_blocks() || !f.get_red_clauses().empty())
        return {};

    WitnessLimits allowances;
#ifdef GANAK_CONTROL_CADICAL
    if (mode == 0) {
        auto cap = project_sat::attempt_limit(f.nVars() - f.get_sampl_vars().size());
        allowances = {cap, cap, cap};
    }
#endif
    // A certificate must describe the input, not the normalized view.
    if (mode <= 1 && options.normalize_work && !options.cert_text && !options.unicert) {
        circuit::Budget work(options.normalize_work);
        auto view = prepare_view(f, mode, work);
        if (view.formula) {
            verb_print(1, "[normalize] removed " << view.removed << " OR outputs, introduced " << view.introduced
                     << " hidden factors, added " << view.support << " support units | work " << work.used());
            uint64_t pool = options.view_work;
            try {
                // The projected CSP allowance is spent on the input only.
                uint64_t no_csp = 0;
                auto answer = try_direct(*view.formula, mode, options, conf, no_csp, allowances, &pool);
                if (answer && (!view.support || (answer->feasible && !answer->total->is_zero()))) return answer;
            } catch (const std::bad_alloc &) {
                // Discard the temporary view before retrying the original.
            }
            verb_print(1, "[normalize] retry original input | view work " << options.view_work - pool);
        } else {
            verb_print(1, "[normalize] declined | work " << work.used());
        }
    }
    // This fallback works directly on the CNF. It is independent of the
    // circuit and priced row-copy gates, and runs after their early returns.
    const bool projected = f.get_projected() || f.get_sampl_vars().size() < f.nVars();
    uint64_t csp_left = projected && mode <= 1 ? options.projected_csp_work : 0;
    if (auto z = try_direct(f, mode, options, conf, csp_left, allowances)) return z;
    // After the circuit counter: it is much cheaper where both apply (few
    // functions that share few variables).
    // The polarity counter writes no count-2 certificate.
    if ((mode == 0 || mode == 1) && options.polarity_work && !options.cert_text &&
        !(mode == 0 && f.get_weighted()) && !(mode == 1 && f.get_sampl_vars().size() > 512))
        if (auto z = polarity_route(f, options, conf, later, mode)) return z;
    if (!csp_left) return {};
    return projected_csp::count(f, mode, csp_left, conf, nullptr, options.cert_text);
}

std::optional<Answer> count_later(const Later &later, const Options &options, const CounterConfiguration &conf) {
    return with_proof(options, conf, [&](const Options &with) {
        bool shape;
        return polarity_count(later, with.polarity_later_work, conf, shape);
    });
}

// `pool` is null for the input itself. For the temporary normalized view it
// is the work left for every counter outside the shared witness ceilings.
// A view that no counter recognizes then costs a bounded amount before the
// same counters run, with their full allowances, on the input.
static std::optional<Answer> try_direct(SimplifiedCNF &f, int mode, const Options &options,
                                         const CounterConfiguration &conf, uint64_t &csp_left,
                                         [[maybe_unused]] WitnessLimits &limits_left, uint64_t *pool) {
    auto allow = [&](uint64_t own) { return pool ? std::min(own, *pool) : own; };
    // For methods that run one after another before reporting their work.
    auto share = [&](uint64_t own, unsigned parts) { return pool ? std::min(own, *pool / parts) : own; };
    auto spend = [&](uint64_t used) {
        if (pool) *pool -= std::min(*pool, used);
    };

    // A strict show set defines a projection even without a type annotation.
    const auto original = f.nVars();
    const bool projected = f.get_projected() || f.get_sampl_vars().size() < original;
    // Routes guarded by !options.cert_text write no count-2 certificate;
    // with one requested they would end the run before a certifiable route.
    if (projected && mode <= 1 && conf.grouped_sweep && !options.cert_text) {
        transversal::Projection p;
        transversal::Budget work{0, allow(transversal::default_work)};
        std::vector<transversal::Variable> vars;
        if (auto z = transversal::count(original, f.get_clauses(), work, &p, f.get_sampl_vars(), &vars)) {
            std::vector<transversal::Price> prices;
            for (const auto &[v, w] : f.get_weights()) {
                auto *pos = dynamic_cast<const ArjunNS::FMpq *>(w.pos.get());
                auto *neg = dynamic_cast<const ArjunNS::FMpq *>(w.neg.get());
                if (mode != 1 || !pos || !neg) break;
                prices.push_back({v, &pos->val, &neg->val});
            }
            if (prices.size() == f.get_weights().size()) {
                if (auto value = transversal::mass(p, vars, prices, work)) {
                    auto total = f.get_multiplier_weight()->dup();
                    if (mode == 0) *total *= ArjunNS::FMpz(circuit::integer(*z));
                    else *total *= ArjunNS::FMpq(*value);
                    verb_print(1, "[transversal] projections " << *z << " | work " << work.used);
                    return Answer{std::move(total), *z != 0};
                }
            }
        }
        spend(work.used);
        verb_print(2, "[transversal] declined | work " << work.used);
    }
    if (projected && mode <= 1) {
        std::optional<project_enum::CanonicalFormula> canonical;
        for (auto [limit, route] : {std::pair{options.hamming_work, Route::Hamming},
                                    std::pair{options.threshold_work, Route::Threshold},
                                    std::pair{options.project_work, Route::Search}}) {
            if (!limit) continue;
            uint64_t used = 0;
            auto z = enumerate(f, mode, allow(limit), route, canonical, conf, used);
            spend(used);
            if (z) return z;
        }
    }
    circuit::Budget extra(allow(options.compose_work));
    // A count-2 certificate refers to original DIMACS variable identities.
    if (!options.cert_text) compact_unused(f, mode, extra);
    spend(extra.used());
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
        // A zero input multiplier can make the mass vanish even when
        // the unscaled integer count proves the CNF satisfiable.
        return Answer{std::move(total), z != 0};
    };
    // Its own limits cannot be held to the view pool, so the input only.
    // An unprojected count would leave a requested certificate empty.
    if (mode == 0 && options.guarded && !pool && (projected || !options.cert_text)) {
        std::string detail;
        if (auto z = guarded::count(f, projected, options.guarded_reverse, detail)) {
            verb_print(1, "[guarded] " << detail);
            write_projection();
            return integer_answer(*z);
        }
        verb_print(2, "[guarded] declined: " << detail);
    }
    // Extend only the large unweighted projection case. The smaller
    // formulas retain the existing portfolio and work limits below.
    if (mode == 0 && projected && options.limits.circuit && f.get_weights().empty() &&
        queued_projection::eligible(n, f.get_clauses().size(), f.get_sampl_vars().size())) {
        uint64_t used = 0;
        std::string detail;
        auto result = circuit::with_budget(allow(std::min<uint64_t>(80000000, options.limits.circuit)),
            detail, &used, [&](circuit::Budget &work) {
                circuit::Clause show;
                for (auto v : f.get_sampl_vars()) show.push_back(v + 1);
                auto decode = [](auto l) { return (l.sign() ? -1 : 1) * int(l.var() + 1); };
                return queued_projection::count(n, f.get_clauses(), show, decode, work, detail);
            });
        spend(used);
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
            const auto forcing = allow(std::min<uint64_t>(60000000, options.limits.circuit));
            try {
                projected_forcing::Counter reduction(forcing);
                std::string trace;
                if (reduction.count(n, rows, show, models, options.cert_text ? &trace : nullptr)) {
                    write_projection(trace);
                    verb_print(1, "[projected-forcing] counted " << models);
                    return integer_answer(models);
                }
                spend(reduction.work.used());
                verb_print(2, "[projected-forcing] declined " << reduction.reason << " | work "
                                                             << reduction.work.used());
            } catch (const projected_forcing::Stop &) {
                spend(forcing);
                verb_print(2, "[projected-forcing] declined work limit");
            }
            uint64_t used = 0;
            std::string reason;
            const auto symbolic = allow(std::min<uint64_t>(200'000'000, options.limits.circuit));
            try {
                if (symbolic_projection::count(n, rows, show, models, symbolic, &reason, &used)) {
                    write_projection();
                    verb_print(1, "[symbolic-projection] counted " << models << " | work " << used);
                    return integer_answer(models);
                }
            } catch (const projected_forcing::Stop &) {
                reason = "work limit";
                used = symbolic;
            }
            spend(used);
            verb_print(2, "[symbolic-projection] declined " << reason << " | work " << used);
        } catch (const std::bad_alloc &) {
            verb_print(2, "[projection] allocation failed");
        } catch (const projected_forcing::Stop &) {
            verb_print(2, "[projection] work limit");
        }
    }
    const bool ordinary = mode == 0 && !projected;
    if (mode <= 1 && !projected && conf.grouped_sweep && !options.cert_text &&
        labels::weighted_order::fits(n, f.get_clauses().size())) {
        std::vector<labels::weighted_order::Price> prices;
        for (const auto &[v,w] : f.get_weights()) {
            auto *pos = dynamic_cast<const ArjunNS::FMpq *>(w.pos.get());
            auto *neg = dynamic_cast<const ArjunNS::FMpq *>(w.neg.get());
            if (mode != 1 || !pos || !neg) break;
            prices.push_back({v,&pos->val,&neg->val});
        }
        if (prices.size() == f.get_weights().size()) {
            circuit::Budget work(allow(4'000'000'000ULL));
            auto z = labels::weighted_order::count(n, f.get_clauses(), prices, work);
            spend(work.used());
            if (z) {
                verb_print(1, "[weighted-order] linear extensions | work " << work.used());
                if (mode == 0) return integer_answer(z->weight.get_num());
                auto total = f.get_multiplier_weight()->dup();
                *total *= ArjunNS::FMpq(z->weight);
                return Answer{std::move(total),z->satisfiable};
            }
            verb_print(2, "[weighted-order] declined | work " << work.used());
        }
    }
    if (ordinary && conf.grouped_sweep && !options.cert_text) {
        circuit::Budget lattice(allow(100'000'000'000));
        if (auto z = upsets::count(n, f.get_clauses(), lattice)) {
            verb_print(1, "[upsets] signed product order | work " << lattice.used());
            return integer_answer(*z);
        }
        spend(lattice.used());
        verb_print(2, "[upsets] declined | work " << lattice.used());
        circuit::Budget paths(allow(4'000'000'000ULL));
        if (auto z = labels::path_order::count(n, f.get_clauses(), paths)) {
            verb_print(1, "[path-order] guarded path | work " << paths.used());
            return integer_answer(*z);
        }
        spend(paths.used());
        verb_print(2, "[path-order] declined | work " << paths.used());
        transversal::Budget work{0, allow(transversal::default_work)};
        if (auto z = transversal::count(n, f.get_clauses(), work)) {
            verb_print(1, "[transversal] minimal covers " << *z << " | work " << work.used);
            return integer_answer(circuit::integer(*z));
        }
        spend(work.used);
        verb_print(2, "[transversal] declined | work " << work.used);
        circuit::Budget diagram(allow(4'000'000'000ULL));
        if (auto z = cover_diagram::count(n, f.get_clauses(), diagram)) {
            verb_print(1, "[cover-diagram] minimal covers | work " << diagram.used());
            return integer_answer(*z);
        }
        spend(diagram.used());
        verb_print(2, "[cover-diagram] declined | work " << diagram.used());
    }
    const bool sweep = ordinary && conf.grouped_sweep && n <= 200000;
    auto limits = options.limits;
#ifdef GANAK_CONTROL_CADICAL
    if (ordinary) limits.enumerate = control::detail::enumerate;
#endif
    if (!conf.grouped_sweep) limits.coverage = 0;
    const bool parity = !projected && options.affine_price_work && n <= priced::affine_max_variables &&
                        f.get_clauses().size() <= priced::affine_max_clauses;
    const bool transform = mode == 1 && !projected && options.priced_slice_work &&
                           n <= priced::transform_variables && f.get_clauses().size() <= priced::transform_clauses;
    const bool small = n <= priced::max_variables && f.get_clauses().size() <= priced::max_clauses;
    const bool enabled = mode == 0 ? (ordinary ? limits.enabled() : limits.circuit != 0)
                                   : options.priced_work && f.get_weighted() && (small || parity || transform);
    const bool retain = enabled && circuit::within_limits(n, f.get_clauses());
    composition::Remainder remainder;
    try {
        // A complete system of signed comparisons can exceed the row-copy
        // limit and the label allowance. Read the immutable literals in
        // place. Only a verified certificate reaches the long search.
        if (ordinary && options.comparison_work) {
            std::string detail;
            uint64_t used = 0;
            auto z = circuit::with_budget(allow(options.comparison_work), detail, &used, [&](circuit::Budget &work) {
                return labels::comparisons::count(n, f.get_clauses(), work, detail);
            });
            spend(used);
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
            auto z = circuit::with_budget(allow(limits.labels), detail, &used, [&](circuit::Budget &work) {
                return labels::count_raw(n, f.get_clauses(), work, detail);
            });
            spend(used);
            verb_print((z ? 1 : 2), "[labels] " << (z ? "counted " : "declined ") << detail
                                                << " | work " << used);
            if (z) return integer_answer(*z);
        }
        uint64_t searched = 0;
        if (ordinary && options.placement)
            if (auto z = placements(f, options, conf, allow(options.placement_budget), searched))
                return integer_answer(*z);
        if (!sweep && !retain) return {};

        circuit::Clauses rows;
        if (auto z = read_rows(f, sweep, retain ? &rows : nullptr, conf, allow(selector::root_work), searched))
            return integer_answer(*z);
        spend(searched);
        if (!retain) return {};
        if (mode <= 1 && options.exclusion_work && conf.grouped_sweep) {
            uint64_t used = 0;
            unsigned required = 0;
            auto mass = coverage::exclusions(f, mode == 1, allow(options.exclusion_work), used, required);
            spend(used);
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
        // Every method below reports its work here once per attempt.
        auto report = [&](const char *name, bool success, const std::string &detail, uint64_t used) {
            spend(used);
            verb_print((success ? 1 : 2), "[" << name << "] " << (success ? "counted " : "declined ")
                                              << detail << " | work " << used);
        };
        auto split = [&](const priced::Prices *prices) {
            circuit::Budget budget(allow(options.condition_work));
            std::string info;
            auto mass = control::choices(n, rows, prices, budget, info, options.cert_text);
            if (budget.used()) report("choices", bool(mass), info, budget.used());
            return mass;
        };
        if (ordinary && conf.grouped_sweep && limits.coverage && !options.cert_text) {
            circuit::Budget budget(allow(std::min<uint64_t>(1ULL << 30, limits.coverage)));
            auto z = arc_process::count(n, rows, budget);
            report("arc-process", bool(z), "layer orbits", budget.used());
            if (z) return integer_answer(*z);
        }
        if (!projected && mode <= 1 && conf.grouped_sweep && limits.coverage && !options.cert_text) {
            for (bool layered : {true, false}) {
                if (layered && mode != 1) continue;
                circuit::Budget budget(allow(std::min<uint64_t>(1ULL << 31, limits.coverage)));
                auto z = arc_mass(f, mode, rows, budget, layered);
                report(layered ? "arc-prices" : "arc-conflicts", bool(z),
                       layered ? "labelled layers" : "directed exclusions", budget.used());
                if (z) {
                    if (!mode) return integer_answer(z->get_num());
                    auto total = f.get_multiplier_weight()->dup();
                    *total *= ArjunNS::FMpq(*z);
                    return Answer{std::move(total), *z != 0};
                }
            }
        }
        if (ordinary) {
            if (limits.control && options.condition_work)
                if (auto mass = split(nullptr)) return integer_answer(mass->get_num());
            // Seven methods and the composition itself, an equal share each.
            extra.cap(share(extra.remaining(), 8));
            for (const auto method : {&composition::Limits::finite, &composition::Limits::circuit,
                                      &composition::Limits::coverage, &composition::Limits::relations,
                                      &composition::Limits::labels, &composition::Limits::control,
                                      &composition::Limits::elimination})
                limits.*method = share(limits.*method, 8);
            const auto composed = extra.used();
            auto whole = composition::count_whole(n, rows, limits, extra, remainder, report);
            spend(extra.used() - composed);
            if (whole) {
                if (options.cert_text) finite_domain::write_one_hot(n, rows, *options.cert_text);
                return integer_answer(*whole);
            }
            if (limits.control && options.condition_work) {
                control::PrefixCounter prefix = nullptr;
#ifdef GANAK_CONTROL_CADICAL
                prefix = control::prefix::extended;
#endif
                const auto &rest = remainder.formula;
                std::string detail;
                uint64_t used = 0;
                auto z = circuit::with_budget(allow(options.condition_work), detail, &used, [&](circuit::Budget &b) {
                    if (remainder.completed)
                        return control::extend(rest.n, rest.clauses, b, detail, prefix);
                    return control::extend(n, rows, b, detail, prefix);
                });
                report("conditioning", bool(z), detail, used);
                if (z) return integer_answer(remainder.completed ? *z * remainder.multiplier : *z);
            }
            // Only after the usual counters decline. Work on the
            // original clauses so unit propagation cannot split a gate.
            if (remainder.circuit_left && !options.cert_text) {
                std::string detail;
                uint64_t used = 0;
                auto z = circuit::with_budget(allow(remainder.circuit_left), detail, &used, [&](circuit::Budget &b) {
                    return circuit::count_mux(n, rows, b, detail);
                });
                report("mux", bool(z), detail, used);
                if (z) return integer_answer(*z);
            }
        } else {
            circuit::Projection visible(n + 1);
            for (auto v : f.get_sampl_vars()) visible[v + 1] = 1;
            if (mode <= 1 && limits.finite && n <= finite_domain::color_projection::max_vars &&
                rows.size() <= finite_domain::color_projection::max_rows) {
                uint64_t used = 0;
                auto z = finite_mass(f, mode, rows, visible, allow(limits.finite), conf, options.cert_text, used);
                spend(used);
                if (z) return z;
            }
            if (csp_left) {
                const auto trial = std::min(csp_left, projected_csp::trial_limit);
                csp_left -= trial;
                // Keep the reserve only if the trial exhausts its budget
                // and its sample permits a retry after the other routes.
                if (auto z = projected_csp::count(f, mode, trial, conf, &csp_left, options.cert_text)) return z;
            }
            std::string detail;
            auto priced_left = options.priced_work;
#ifdef GANAK_CONTROL_CADICAL
            if (mode == 0) {
                // These three searches are bounded across both views by
                // `limits_left` instead of the pool.
                auto witness = [&](const char *name, bool success, const std::string &text, uint64_t used) {
                    verb_print((success ? 1 : 2), "[" << name << "] " << (success ? "counted " : "declined ")
                                                      << text << " | work " << used);
                };
                // --unicert: the witnesses of the route that counts, if it counts the input as it is
                WitnessRecord *record = pool || original != n ? nullptr : options.witnesses;
                circuit::Budget budget(limits.circuit);
                project_cover::Stats stats;
                auto cover = limits_left.attempt(budget, limits_left.cover, [&](circuit::Budget &work) {
                    return project_cover::count(n, rows, visible, work, stats, nullptr, record);
                });
                witness("projection-cover", bool(cover), std::to_string(stats.witnesses) + " witnesses", budget.used());
                if (cover) { write_projection(); return integer_answer(*cover); }
                if (record) record->clear();
                project_horn::Stats closure;
                uint64_t start = budget.used();
                auto all = limits_left.attempt(budget, limits_left.rules, [&](circuit::Budget &work) {
                    return project_horn::count(n, rows, visible, work, closure, nullptr, record);
                });
                witness("projection-rules", bool(all), std::to_string(closure.witnesses) + " witnesses",
                        budget.used() - start);
                if (all) { write_projection(); return integer_answer(*all); }
                project_greedy::Stats preferences;
                start = budget.used();
                if (record) record->clear();
                auto total = limits_left.attempt(budget, limits_left.strategy, [&](circuit::Budget &work) {
                    return project_greedy::count(n, rows, visible, work, preferences, nullptr, record);
                });
                witness("projection-strategy", bool(total), std::to_string(preferences.witnesses) + " strategies",
                        budget.used() - start);
                if (total) { write_projection(); return integer_answer(*total); }
                if (record) record->clear();
                limits.circuit = budget.remaining();
            }
            if (projected && mode <= 1) {
                auto &remaining = mode == 0 ? limits.circuit : priced_left;
                circuit::Budget work(allow(std::min<uint64_t>(1U << 25, remaining)));
                order_witness::Strategy strategy;
                bool all = order_witness::covers(n, rows, visible, work, strategy);
                remaining -= work.used();
                report("order-witness", all, std::to_string(strategy.edges.size()) + " exchanges", work.used());
                if (all) {
                    const size_t shown = std::count(visible.begin(), visible.end(), uint8_t(1));
                    if (mode == 0 && f.get_weights().empty()) { write_projection(); return integer_answer(mpz_class(1) << shown); }
                    if (mode == 1 && f.get_weights().size() <= shown) {
                        mpz_class free = mpz_class(1) << (shown - f.get_weights().size());
                        mpq_class mass(free);
                        bool valid = true;
                        size_t bits = shown;
                        for (const auto &[v, w] : f.get_weights()) {
                            auto *pos = dynamic_cast<const ArjunNS::FMpq *>(w.pos.get());
                            auto *neg = dynamic_cast<const ArjunNS::FMpq *>(w.neg.get());
                            if (v >= n || !visible[v+1] || !pos || !neg) {
                                valid = false;
                                break;
                            }
                            mpq_class sum = pos->val + neg->val;
                            bits += mpz_sizeinbase(sum.get_num_mpz_t(), 2) + mpz_sizeinbase(sum.get_den_mpz_t(), 2);
                            if (bits > (1U << 20)) {
                                valid = false;
                                break;
                            }
                            mass *= sum;
                        }
                        if (valid) {
                            write_projection();
                            auto total = f.get_multiplier_weight()->dup();
                            *total *= ArjunNS::FMpq(mass);
                            return Answer{std::move(total), true};
                        }
                    }
                }
            }
#endif
            if (mode == 0) {
                uint64_t used = 0;
                auto z = circuit::count_cnf(n, rows, allow(limits.circuit), detail, &visible, &used);
                report("circuit", bool(z), detail, used);
                if (z) { write_projection(); return integer_answer(*z); }
#ifdef GANAK_CONTROL_CADICAL
                if (used < limits.circuit) {
                    uint64_t completion_used = 0;
                    const auto allowance = allow(std::min<uint64_t>(64'000'000, limits.circuit - used));
                    z = circuit::with_budget(allowance, detail, &completion_used, [&](circuit::Budget &b) {
                        return circuit::completion::count(n, rows, visible, b, detail);
                    });
                    report("completion", bool(z), detail, completion_used);
                    if (z) { write_projection(); return integer_answer(*z); }
                    used += completion_used;
                }
#endif
                if (used < limits.circuit) {
                    circuit::Budget budget(allow(limits.circuit - used));
                    detail.clear();
                    auto q = circuit::count_products(n, rows, visible, nullptr, budget, detail);
                    report("products", bool(q), detail, budget.used());
                    if (q) {
                        write_projection();
                        return integer_answer(q->get_num());
                    }
                }
                if (limits.coverage) {
                    z = coverage::project_selectors(n, rows, visible, allow(limits.coverage), detail, &used);
                    report("projected-selectors", bool(z), detail, used);
                    if (z) { write_projection(); return integer_answer(*z); }
                }
                if (options.witness_work) {
                    z = circuit::with_budget(allow(options.witness_work), detail, &used, [&](circuit::Budget &work) {
                        return circuit::count_witness(n, rows, visible, work, detail);
                    });
                    report("witness", bool(z), detail, used);
                    if (z) { write_projection(); return integer_answer(*z); }
                }
            } else {
                // On the view, four attempts below share the pool.
                circuit::Budget budget(share(priced_left, 4));
                auto prices = read_prices(f, mode, visible);
                if (!prices) return {};
                // A wide but highly redundant CNF can exhaust the normal route's
                // budget. The retry has its own structural allowance, capped at the
                // original limit even when its arithmetic allowance is much larger.
                circuit::Budget arithmetic(parity ? share(options.affine_price_work, 4) : 0);
                const auto affine_limit = std::min(budget.remaining(), arithmetic.remaining());
                circuit::Budget slices(share(options.priced_slice_work, 4));
                auto mass = priced::count(n, rows, visible, *prices, budget, detail, {}, nullptr, nullptr, &slices);
                if (slices.used())
                    detail += " slice-work=" + std::to_string(slices.used());
                if (!mass && affine_limit) {
                    circuit::Budget structure(affine_limit);
                    mass = priced::count_affine(n, rows, visible, *prices, structure, arithmetic, detail);
                    detail += " parity work=" + std::to_string(structure.used());
                    spend(structure.used());
                }
                if (arithmetic.used()) detail += " integer work=" + std::to_string(arithmetic.used());
                spend(slices.used() + arithmetic.used());
                uint64_t extra_work = 0;
#if defined(__SIZEOF_INT128__)
                // A reduced priced budget explicitly asks for a cheap attempt.
                const uint64_t tensors = options.priced_work < priced::default_work ? 0 : share(options.tensor_work, 4);
                if (!mass && mode == 1 && tensors) {
                    circuit::Budget plan(tensors);
                    mass = tensors::count(n, rows, visible, *prices, plan, nullptr, false, &detail);
                    extra_work = plan.used();
                    if (mass) detail = "integer tensor contraction";
                    detail += " (tensor work " + std::to_string(extra_work) + ")";
                }
#endif
                report("priced", bool(mass), detail, budget.used() + extra_work);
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
// The elimination with a prepared plan. Without a ceiling the plan is evaluated
// in any case, otherwise one above it is left to the caller with its work.
static std::optional<Answer> eliminate(const SimplifiedCNF &f, int mode, const Options &options,
                                       const CounterConfiguration &conf, SimplifiedPlan &plan, bool quick,
                                       uint64_t ceiling) {
    auto limits = priced::simplified_limits;
    limits.start = ceiling;
    plan.estimate = 0;
    std::string detail;
    circuit::Budget budget(options.simplified_work);
    std::optional<priced::Answer> mass;
    auto attempt = [&](uint64_t start) {
        limits.start = start;
        plan.estimate = 0;
        mass = count_prices(f, mode, plan.rows, plan.visible, budget, detail, &limits,
                            plan.order ? &*plan.order : nullptr, &plan.estimate);
    };
    if (!quick) {
        attempt(ceiling);
    } else {
        // The greedy order alone if that costs next to nothing.
        limits.start = ceiling;
        mass = budget.limited(options.simplified_quick, [&](circuit::Budget &trial) {
            return count_prices(f, mode, plan.rows, plan.visible, trial, detail, &limits, nullptr, &plan.estimate);
        });
        if (!mass && !plan.estimate) {
            // Otherwise also the order of a tree decomposition, and the
            // cheaper of both: first of a decomposition that costs next to
            // nothing. FlowCutter's cuts are worth their time only if that
            // plan is expensive or declined, and its width near the cap.
            int width = 0;
            plan.order = decomposition_order(f.nVars(), plan.rows, conf, false, width);
            attempt(std::min(ceiling, options.simplified_first));
            if (!mass) {
                bool again = plan.estimate && ceiling > options.simplified_first;
                if (plan.order && width <= int(priced::cut_width))
                    if (auto better = decomposition_order(f.nVars(), plan.rows, conf, true, width)) {
                        plan.order = std::move(better);
                        again = true;
                    }
                if (again) attempt(ceiling);
            }
        }
    }
    verb_print((mass || plan.estimate ? 1 : 2), "[priced] simplified formula " << (mass ? "counted " : "declined ")
                                                               << detail << " | work " << budget.used());
    if (!mass) return {};
    auto total = f.get_multiplier_weight()->dup();
    if (mode == 0) {
        if (mass->total.real.get_den() != 1) return {};
        *total *= ArjunNS::FMpz(mass->total.real.get_num());
    } else if (mode == 1)
        *total *= ArjunNS::FMpq(mass->total.real);
    else
        *total *= ArjunNS::FComplex(mass->total.real, mass->total.imag);
    return Answer{std::move(total), mass->feasible};
}

std::optional<Answer> count_postponed(const SimplifiedCNF &f, int mode, const Options &options,
                                      const CounterConfiguration &conf, SimplifiedPlan &plan) {
    // After the simplifier the witnesses of a route are not over the input: none is recorded
    return with_proof(options, conf, [&](const Options &) -> std::optional<Answer> {
        try {
            return eliminate(f, mode, options, conf, plan, false, UINT64_MAX);
        } catch (const std::bad_alloc &) {
            return {};
        }
    });
}

static std::optional<Answer> eliminate_simplified(const SimplifiedCNF &f, int mode, const Options &options,
                                                  const CounterConfiguration &conf, SimplifiedPlan *later);

std::optional<Answer> count_simplified(const SimplifiedCNF &f, int mode, const Options &options,
                                       const CounterConfiguration &conf, SimplifiedPlan *later) {
    return with_proof(options, conf, [&](const Options &) { return eliminate_simplified(f, mode, options, conf, later); });
}

static std::optional<Answer> eliminate_simplified(const SimplifiedCNF &f, int mode, const Options &options,
                                                  const CounterConfiguration &conf, SimplifiedPlan *later) {
    const unsigned n = f.nVars();
    // The switch of the direct route of the same mode also applies here.
    if (mode < 0 || mode > 2 || !options.simplified_work || (mode == 0 && f.get_weighted()) ||
        !(mode == 0 ? options.limits.circuit : options.priced_work) || f.get_num_quant_blocks() ||
        n > priced::max_variables || f.get_clauses().size() > priced::max_clauses)
        return {};
    try {
        // Arjun's optional sampling variables are functions of the sampling
        // set, so each counted assignment extends to them in one way and
        // they may carry weights. One absent from every clause would be
        // free instead, which the general counter has to decide.
        SimplifiedPlan local;
        auto &plan = later ? *later : local;
        auto &visible = plan.visible;
        auto &rows = plan.rows;
        visible.assign(n + 1, 0);
        circuit::Projection used(n + 1);
        rows.clear();
        rows.reserve(f.get_clauses().size());
        for (const auto &clause : f.get_clauses()) {
            auto &row = rows.emplace_back();
            row.reserve(clause.size());
            for (auto l : clause) {
                if (l.var() >= n) return {};
                used[l.var() + 1] = 1;
                row.push_back((l.sign() ? -1 : 1) * int(l.var() + 1));
            }
        }
        for (auto v : f.get_sampl_vars()) {
            if (v >= n) return {};
            visible[v + 1] = 1;
        }
        if (f.get_opt_sampl_vars_set())
            for (auto v : f.get_opt_sampl_vars()) {
                if (v >= n || (!visible[v + 1] && !used[v + 1])) return {};
                visible[v + 1] = 1;
            }
        return eliminate(f, mode, options, conf, plan, true, later ? options.simplified_first : UINT64_MAX);
    } catch (const std::bad_alloc &) {
        if (later) later->estimate = 0;
        return {};
    }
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
