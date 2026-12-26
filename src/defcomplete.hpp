// SPDX-License-Identifier: MIT
// Definition completion for projected counting.
//
// Encodings of cardinality and pseudo-Boolean constraints (totalizers, sorting
// networks, BDDs) often keep only one direction of each auxiliary variable:
//   body -> y     (for example  -a -b y)
// and use y only negatively elsewhere. Such a y is not a function of the
// projection, so the counter may not branch on it before the projection
// variables, and eliminating it by resolution multiplies the clauses out.
//
// Take a set Y of non-projection variables and one polarity per variable (its
// "head" literal) so that
//   (1) every clause has at most one head literal of Y: the clause is a rule
//       "body -> head", or a constraint without a head;
//   (2) all other variables of a rule are projection variables, variables that
//       are already functions of the projection, or variables of Y;
//   (3) the rules are acyclic over Y.
// Fix the variables outside Y. The rest is a Horn formula over Y whose rules
// are definite and acyclic, so if it has a model it has a least one: head true
// exactly when one of its rule bodies is true. That model satisfies
//   head -> (body_1 or ... or body_k)                                   (*)
// and, the rules being acyclic, it is the only model that does. So adding (*)
// for every variable of Y keeps exactly one extension of every projected model
// and loses none: the projected count is unchanged, and every variable of Y is
// now a function of the projection. They join the optional sampling set, where
// the counter may branch on them and the tree decomposition sees them.
//
// All steps are linear passes over the clauses, bounded by a round count.
#pragma once

#include <arjun/arjun.h>
#include <algorithm>
#include <cstdint>
#include <map>
#include <vector>

namespace GanakInt::defcomplete {

struct Stats {
    uint32_t candidates = 0;   // non-projection, not known defined, used
    uint32_t completed = 0;    // variables of Y
    uint32_t new_vars = 0;     // one per rule body of two or more literals
    uint64_t new_clauses = 0;
    uint64_t new_lits = 0;
    int sign = 0;              // 1: head literals are positive, -1: negative
    bool applied = false;
};

struct Limits {
    uint32_t max_rounds = 64;      // of the selection fixpoint
    uint32_t min_completed = 1;    // do nothing below this many variables
    // added literals may be at most mult * (literals of the formula) + add
    uint64_t max_lits_mult = 4;
    uint64_t max_lits_add = 1000;
};

namespace detail {

using CMSat::Lit;
using std::vector;

// The selection for head polarity `neg` (true: heads are negative literals).
// in_y[v] on return: v is in Y. Returns false when the fixpoint did not
// settle within the round limit.
inline bool select(const vector<vector<Lit>>& cls, const uint32_t nvars,
                   const vector<char>& param, vector<char>& in_y, const bool neg,
                   const uint32_t max_rounds) {
    vector<uint32_t> indeg(nvars), start(nvars + 1), adj, queue;
    for (uint32_t round = 0; round < max_rounds; round++) {
        bool changed = false;
        // (1) one head per clause, (2) rule bodies over allowed variables
        for (const auto& cl : cls) {
            uint32_t heads = 0, keep = 0;
            for (const auto& l : cl)
                if (in_y[l.var()] && l.sign() == neg) {
                    if (!heads || l.var() > keep) keep = l.var();
                    heads++;
                }
            if (!heads) continue;
            if (heads > 1) {
                for (const auto& l : cl)
                    if (in_y[l.var()] && l.sign() == neg && l.var() != keep) in_y[l.var()] = 0;
                changed = true;
            }
            for (const auto& l : cl)
                if (l.var() != keep && !param[l.var()] && !in_y[l.var()]) {
                    in_y[keep] = 0;
                    changed = true;
                    break;
                }
        }
        if (changed) continue;
        // (3) acyclic: edges body variable -> head, Kahn's algorithm
        std::fill(indeg.begin(), indeg.end(), 0);
        std::fill(start.begin(), start.end(), 0);
        const auto head_of = [&](const vector<Lit>& cl) -> uint32_t {
            for (const auto& l : cl) if (in_y[l.var()] && l.sign() == neg) return l.var();
            return UINT32_MAX;
        };
        for (const auto& cl : cls) {
            const uint32_t h = head_of(cl);
            if (h == UINT32_MAX) continue;
            for (const auto& l : cl) if (l.var() != h && in_y[l.var()]) start[l.var() + 1]++;
        }
        for (uint32_t v = 0; v < nvars; v++) start[v + 1] += start[v];
        adj.assign(start[nvars], 0);
        {
            vector<uint32_t> pos(start.begin(), start.end() - 1);
            for (const auto& cl : cls) {
                const uint32_t h = head_of(cl);
                if (h == UINT32_MAX) continue;
                for (const auto& l : cl) if (l.var() != h && in_y[l.var()]) {
                    adj[pos[l.var()]++] = h;
                    indeg[h]++;
                }
            }
        }
        queue.clear();
        for (uint32_t v = 0; v < nvars; v++) if (in_y[v] && !indeg[v]) queue.push_back(v);
        for (size_t i = 0; i < queue.size(); i++) {
            const uint32_t v = queue[i];
            for (uint32_t j = start[v]; j < start[v + 1]; j++)
                if (--indeg[adj[j]] == 0) queue.push_back(adj[j]);
        }
        for (uint32_t v = 0; v < nvars; v++) if (in_y[v] && indeg[v]) {
            in_y[v] = 0;
            changed = true;
        }
        if (!changed) return true;
    }
    return false;
}

} // namespace detail

// Completes what it can and extends the optional sampling set. The sampling
// set itself is unchanged. Returns the statistics; applied is false when
// nothing was changed.
// `defined`: variables known to be functions of the sampling set (for example
// the projection variables that the independent-support minimization removed).
inline Stats run(ArjunNS::SimplifiedCNF& cnf, const std::vector<uint32_t>& defined = {},
                 const Limits& lim = Limits()) {
    using CMSat::Lit;
    using std::vector;
    Stats st;
    const uint32_t nvars = cnf.nVars();
    const auto& cls = cnf.get_clauses();
    if (cnf.get_sampl_vars().size() >= nvars) return st;

    // Variables a rule body may use besides Y: functions of the projection
    vector<char> param(nvars, 0), used(nvars, 0);
    for (const auto& v : cnf.get_sampl_vars()) param[v] = 1;
    for (const auto& v : cnf.get_opt_sampl_vars()) param[v] = 1;
    for (const auto& v : defined) if (v < nvars) param[v] = 1;
    uint64_t lits = 0;
    for (const auto& cl : cls) {
        lits += cl.size();
        for (const auto& l : cl) used[l.var()] = 1;
    }
    vector<char> cand(nvars, 0);
    for (uint32_t v = 0; v < nvars; v++) if (!param[v] && used[v]) {
        cand[v] = 1;
        st.candidates++;
    }
    if (!st.candidates) return st;

    vector<char> best;
    uint32_t best_n = 0;
    bool best_neg = false;
    for (const bool neg : {false, true}) {
        vector<char> in_y(cand);
        if (!detail::select(cls, nvars, param, in_y, neg, lim.max_rounds)) continue;
        uint32_t n = 0;
        for (uint32_t v = 0; v < nvars; v++) n += in_y[v];
        if (n > best_n) {
            best_n = n;
            best_neg = neg;
            best = std::move(in_y);
        }
    }
    if (best_n < std::max<uint32_t>(lim.min_completed, 1)) return st;

    // Rule bodies per head, as the negated other literals of the clause
    vector<vector<uint32_t>> rules(nvars); // clause indices
    for (uint32_t i = 0; i < cls.size(); i++)
        for (const auto& l : cls[i])
            if (best[l.var()] && l.sign() == best_neg) {
                rules[l.var()].push_back(i);
                break;
            }

    const uint64_t max_lits = lim.max_lits_mult * lits + lim.max_lits_add;
    vector<vector<Lit>> add;
    std::map<vector<Lit>, uint32_t> body_var; // body -> its index among the new variables
    uint64_t add_lits = 0;
    vector<Lit> body, long_cl;
    for (uint32_t v = 0; v < nvars; v++) {
        if (!best[v]) continue;
        const Lit head(v, best_neg);
        bool fact = false;
        for (const auto& i : rules[v]) if (cls[i].size() == 1) fact = true;
        if (fact) continue; // a unit clause sets it
        if (rules[v].size() == 1) {
            // head -> every literal of the one body
            for (const auto& l : cls[rules[v][0]]) if (l != head) {
                add.push_back({~head, ~l});
                add_lits += 2;
            }
            continue;
        }
        long_cl.clear();
        long_cl.push_back(~head);
        for (const auto& i : rules[v]) {
            body.clear();
            for (const auto& l : cls[i]) if (l != head) body.push_back(~l);
            if (body.size() == 1) {
                long_cl.push_back(body[0]);
                continue;
            }
            std::sort(body.begin(), body.end());
            auto [it, fresh] = body_var.try_emplace(body, (uint32_t)body_var.size());
            const Lit t(nvars + it->second, false);
            long_cl.push_back(t);
            if (!fresh) continue;
            // t <-> and(body)
            vector<Lit> back{t};
            for (const auto& b : body) {
                add.push_back({~t, b});
                back.push_back(~b);
            }
            add_lits += 3 * body.size() + 1;
            add.push_back(std::move(back));
        }
        add_lits += long_cl.size();
        add.push_back(long_cl); // no rule: the unit ~head
        if (add_lits > max_lits) return st;
    }

    st.sign = best_neg ? -1 : 1;
    st.completed = best_n;
    st.new_vars = body_var.size();
    st.new_clauses = add.size();
    st.new_lits = add_lits;
    st.applied = true;

    vector<uint32_t> opt(cnf.get_opt_sampl_vars().begin(), cnf.get_opt_sampl_vars().end());
    for (const auto& v : defined) if (v < nvars) opt.push_back(v);
    for (uint32_t v = 0; v < nvars; v++) if (best[v]) opt.push_back(v);
    for (uint32_t i = 0; i < st.new_vars; i++) {
        cnf.new_var();
        opt.push_back(nvars + i);
    }
    for (const auto& cl : add) cnf.add_clause(cl);
    cnf.set_opt_sampl_vars(opt);
    return st;
}

} // namespace GanakInt::defcomplete
