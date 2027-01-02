// SPDX-License-Identifier: MIT
#pragma once

#include "or_normalize.hpp"
#include "project/factor.hpp"
#include <arjun/arjun.h>
#include <bit>
#include <numeric>

namespace GanakInt::root {

struct ClauseView {
    std::unique_ptr<ArjunNS::SimplifiedCNF> formula;
    unsigned removed = 0, introduced = 0, support = 0;
};

// Build a separate CNF for the direct counters. A refusal, including a
// failed proof on the new representation, leaves the input untouched.
inline ClauseView prepare_view(const ArjunNS::SimplifiedCNF &f, int mode, circuit::Budget &budget) try {
    unsigned n = f.nVars();
    if (!n || n > (1U << 20) || f.get_clauses().size() > (1U << 24) || !budget.remaining()) return {};
    bool projected = f.get_projected() || f.get_sampl_vars().size() < n;
    budget.charge(n + f.get_sampl_vars().size() + f.get_weights().size());
    circuit::Projection protect(n + 1);
    if (projected)
        for (auto v : f.get_sampl_vars()) protect[v+1] = 1;
    circuit::Clause units;
    for (const auto &[v, w] : f.get_weights()) {
        if (w.pos->is_one() && w.neg->is_one()) continue;
        if (mode != 1 || !f.get_weighted() || (projected && !protect[v+1])) return {};
        protect[v+1] = 1;
        // Outside a projection, assignments using a zero price contribute
        // nothing. Restriction preserves the total but may change SAT, so
        // the dispatcher accepts only a nonzero result from this view.
        if (!projected && w.pos->is_zero() != w.neg->is_zero())
            units.push_back(w.pos->is_zero() ? -int(v+1) : int(v+1));
    }
    auto reduced = or_normalize::normalize(n, f.get_clauses(), protect, budget, !projected);
    ClauseView view;
    circuit::Formula data;
    std::vector<uint32_t> remap;
    if (reduced) {
        view.removed = n - reduced->n;
        remap = std::move(reduced->remap);
        data = {reduced->n, std::move(reduced->clauses)};
    } else {
        if ((!projected && units.empty()) || !budget.remaining()) return {};
        if (!circuit::within_limits(n, f.get_clauses())) return {};
        budget.charge(n + f.get_clauses().size());
        remap.resize(n+1);
        std::iota(remap.begin(), remap.end(), 0U);
        data.n = n;
        data.clauses.reserve(f.get_clauses().size());
        for (const auto &c : f.get_clauses()) {
            budget.charge(c.size());
            auto &row = data.clauses.emplace_back();
            row.reserve(c.size());
            for (auto x : c) row.push_back(x.sign() ? -int(x.var()+1) : int(x.var()+1));
        }
    }
    if (projected && circuit::within_limits(data.n, data.clauses))
        view.introduced = project_factor::factor(data, budget);
    if (!view.removed && !view.introduced && units.empty()) return {};
    if (!data.n) return {};
    for (int l : units) {
        int v = int(remap[circuit::var_of(l)]);
        if (!v) return {};
        data.clauses.push_back({l > 0 ? v : -v});
        ++view.support;
    }
    budget.charge(3ULL*n + data.clauses.size());
    auto fresh = std::make_unique<ArjunNS::SimplifiedCNF>(f.fg);
    fresh->new_vars(data.n);
    fresh->set_projected(projected);
    fresh->set_weighted(f.get_weighted());
    fresh->set_multiplier_weight(f.get_multiplier_weight());
    std::vector<uint32_t> shown;
    for (uint32_t v : f.get_sampl_vars()) {
        if (remap[v+1]) shown.push_back(remap[v+1]-1);
        else if (projected) return {};
    }
    fresh->set_sampl_vars(shown);
    for (const auto &[v,w] : f.get_weights()) {
        if (w.pos->is_one() && w.neg->is_one()) continue;
        if (!remap[v+1]) return {};
        // A newly forbidden polarity now has no occurrences in models.
        auto index = remap[v+1]-1;
        auto unit = f.fg->one();
        bool drop = !projected && w.pos->is_zero() != w.neg->is_zero();
        fresh->set_lit_weight(CMSat::Lit(index,false), drop && w.pos->is_zero() ? unit : w.pos);
        fresh->set_lit_weight(CMSat::Lit(index,true), drop && w.neg->is_zero() ? unit : w.neg);
    }
    // Move one row at a time to keep the extra live storage bounded.
    std::vector<std::vector<CMSat::Lit>> clauses;
    clauses.reserve(data.clauses.size());
    for (auto &row : data.clauses) {
        budget.charge(row.size() * (1 + std::bit_width(row.size())));
        auto &c = clauses.emplace_back();
        c.reserve(row.size());
        for (int l : row) c.emplace_back(circuit::var_of(l)-1, l < 0);
        circuit::Clause().swap(row);
        if (!ArjunNS::SimplifiedCNF::normalize_clause(c)) clauses.pop_back();
    }
    fresh->set_all_clauses(std::move(clauses), {});
    view.formula = std::move(fresh);
    return view;
} catch (const circuit::OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}

} // namespace GanakInt::root
