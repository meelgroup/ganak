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
#include <utility>
#include <vector>

namespace GanakInt::defcomplete {

struct Stats {
    uint32_t candidates = 0;   // non-projection, not known defined, used
    uint32_t completed = 0;    // variables of Y
    uint32_t new_vars = 0;     // one per rule body of two or more literals
    uint64_t new_clauses = 0;
    uint64_t new_lits = 0;
    int sign = 0;              // 1: head literals are positive, -1: negative
    uint32_t show_used = 0;    // sampling variables that occur in a clause
    uint32_t show_joined = 0;  // most of them next to one connected group of Y
    bool applied = false;
    // Y and the new variables: functions of the sampling set from now on
    std::vector<uint32_t> defined;
    // per entry of `defined`: the variables of its rule bodies
    std::vector<std::vector<uint32_t>> deps;
};

struct Limits {
    uint32_t max_rounds = 64;      // of the selection fixpoint
    uint32_t min_completed = 1;    // do nothing below this many variables
    // added literals may be at most mult * (literals of the formula) + add
    uint64_t max_lits_mult = 4;
    uint64_t max_lits_add = 1000;
    // Complete only if one connected group of Y touches at least this percent
    // of the sampling variables: contracting that group, as the tree
    // decomposition of a projected formula does, joins them into a clique, so
    // the decomposition cannot guide the search. 0 = always (also turns off
    // min_ratio).
    uint32_t min_joined_pct = 100;
    // ... and only if Y is at least this many times the sampling variables in
    // use: few auxiliaries are eliminated cheaply, and completing them only
    // adds clauses.
    uint32_t min_ratio = 2;
    // ... and only if the new variables (one per rule body of two or more
    // literals) are at most max_new_vars_x2 / 2 times the completed ones:
    // definitions with many long bodies each (DNF-like, as opposed to the
    // merge networks of cardinality and pseudo-Boolean constraints) grow the
    // formula more than they help. Off when min_joined_pct is 0.
    uint32_t max_new_vars_x2 = 3;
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

// Completes what it can: adds the clauses (*) and one new variable per rule
// body of two or more literals. Call it on the input formula, where the
// sampling set is the projection. Sampling and optional sampling set are left
// alone: once the independent support is minimized, register() adds
// Stats::defined to the optional sampling set. applied is false when nothing
// was changed.
inline Stats run(ArjunNS::SimplifiedCNF& cnf, const Limits& lim = Limits()) {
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

    st.sign = best_neg ? -1 : 1;
    st.completed = best_n;
    // The largest set of sampling variables next to one connected group of Y
    {
        vector<uint32_t> parent(nvars);
        for (uint32_t v = 0; v < nvars; v++) parent[v] = v;
        const auto find = [&](uint32_t v) {
            while (parent[v] != v) v = parent[v] = parent[parent[v]];
            return v;
        };
        for (const auto& cl : cls) {
            uint32_t first = UINT32_MAX;
            for (const auto& l : cl) if (best[l.var()]) {
                if (first == UINT32_MAX) first = find(l.var());
                else parent[find(l.var())] = first;
            }
        }
        vector<char> is_show(nvars, 0);
        for (const auto& v : cnf.get_sampl_vars()) if (used[v]) {
            is_show[v] = 1;
            st.show_used++;
        }
        vector<std::pair<uint32_t, uint32_t>> next_to; // (group, sampling variable)
        for (const auto& cl : cls) {
            uint32_t group = UINT32_MAX;
            for (const auto& l : cl) if (best[l.var()]) { group = find(l.var()); break; }
            if (group == UINT32_MAX) continue;
            for (const auto& l : cl) if (is_show[l.var()]) next_to.emplace_back(group, l.var());
        }
        std::sort(next_to.begin(), next_to.end());
        next_to.erase(std::unique(next_to.begin(), next_to.end()), next_to.end());
        for (size_t i = 0, j = 0; i < next_to.size(); i = j) {
            while (j < next_to.size() && next_to[j].first == next_to[i].first) j++;
            st.show_joined = std::max<uint32_t>(st.show_joined, j - i);
        }
        if ((uint64_t)st.show_joined * 100 < (uint64_t)lim.min_joined_pct * st.show_used) return st;
        if (lim.min_joined_pct && (uint64_t)best_n < (uint64_t)lim.min_ratio * st.show_used) return st;
    }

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

    st.new_vars = body_var.size();
    st.new_clauses = add.size();
    st.new_lits = add_lits;
    if (lim.min_joined_pct && (uint64_t)st.new_vars * 2 > (uint64_t)lim.max_new_vars_x2 * best_n) return st;
    st.applied = true;

    for (uint32_t v = 0; v < nvars; v++) if (best[v]) {
        st.defined.push_back(v);
        st.deps.emplace_back();
        for (const auto& i : rules[v])
            for (const auto& l : cls[i]) if (l.var() != v) st.deps.back().push_back(l.var());
    }
    st.deps.resize(st.defined.size() + body_var.size());
    for (const auto& [b, i] : body_var) {
        auto& d = st.deps[st.defined.size() + i];
        for (const auto& l : b) d.push_back(l.var());
    }
    for (uint32_t i = 0; i < st.new_vars; i++) {
        cnf.new_var();
        st.defined.push_back(nvars + i);
    }
    for (const auto& cl : add) cnf.add_clause(cl);
    return st;
}

// After the independent support was minimized: adds the completed variables
// to the optional sampling set. Arjun drops projection variables that are
// free once the others are quantified (the count is multiplied instead). A
// completed variable whose rules reach such a variable is not a function of
// the support, so only those are added whose rules, transitively, use the
// support, the optional sampling set and variables fixed by a unit clause.
// `projection`: the sampling set that run() saw. Give it only if the
// minimization dropped no free variable (the multiplier of an unweighted
// count is unchanged): every projection variable is then a function of the
// support, fixed, equivalent to another or dependent, and may be used too.
// Returns how many were added.
inline uint32_t register_defined(ArjunNS::SimplifiedCNF& cnf, const Stats& st,
                                 const std::vector<uint32_t>& projection = {}) {
    using std::vector;
    const uint32_t nvars = cnf.nVars();
    // 0: not usable, 1: usable, 2: completed and not yet known unusable
    vector<char> state(nvars, 0), used(nvars, 0);
    for (const auto& v : cnf.get_sampl_vars()) state[v] = 1;
    for (const auto& v : cnf.get_opt_sampl_vars()) state[v] = 1;
    for (const auto& v : projection) if (v < nvars) state[v] = 1;
    for (const auto& cl : cnf.get_clauses()) {
        if (cl.size() == 1) state[cl[0].var()] = 1;
        for (const auto& l : cl) used[l.var()] = 1;
    }
    vector<uint32_t> index(nvars, UINT32_MAX);
    for (uint32_t i = 0; i < st.defined.size(); i++) {
        const uint32_t v = st.defined[i];
        if (v >= nvars) return 0;
        index[v] = i;
        if (!state[v]) state[v] = 2;
    }
    // users[v]: the completed variables with v in a rule body
    vector<vector<uint32_t>> users(nvars);
    vector<uint32_t> todo;
    for (uint32_t i = 0; i < st.defined.size(); i++) {
        const uint32_t v = st.defined[i];
        if (state[v] != 2) continue;
        for (const auto& d : st.deps[i]) {
            if (d >= nvars || !state[d]) { state[v] = 0; todo.push_back(v); break; }
            users[d].push_back(v);
        }
    }
    while (!todo.empty()) {
        const uint32_t v = todo.back();
        todo.pop_back();
        for (const auto& u : users[v]) if (state[u] == 2) {
            state[u] = 0;
            todo.push_back(u);
        }
    }
    vector<uint32_t> opt(cnf.get_opt_sampl_vars().begin(), cnf.get_opt_sampl_vars().end());
    uint32_t n = 0;
    for (const auto& v : st.defined) if (state[v] == 2 && used[v]) {
        opt.push_back(v);
        n++;
    }
    cnf.set_opt_sampl_vars(opt);
    return n;
}

} // namespace GanakInt::defcomplete
