// SPDX-License-Identifier: MIT
#pragma once

#include "completion_limits.hpp"
#include "formula.hpp"

#include <cadical.hpp>

namespace GanakInt::circuit::completion {

struct Search {
    Budget &budget;
    Limits limits{};
    int64_t decisions = 0, conflicts = 0;

    int solve(CaDiCaL::Solver &s) { return solve(s, limits.conflicts); }

    int solve(CaDiCaL::Solver &s, int max_conflicts) {
        if (max_conflicts <= 0) return 0;
        const auto cap = int(std::min<uint64_t>(1'000'000, budget.remaining()));
        if (cap < 16 || !s.limit("decisions", cap) ||
            !s.limit("conflicts", std::min(max_conflicts, cap / 16)))
            return 0;
        const auto before = s.get_statistic_value("ticks");
        const auto dec = s.get_statistic_value("decisions"), con = s.get_statistic_value("conflicts");
        const int status = s.solve();
        const auto d = s.get_statistic_value("decisions") - dec;
        const auto k = s.get_statistic_value("conflicts") - con;
        const auto after = s.get_statistic_value("ticks");
        if (before < 0 || after < before || dec < 0 || con < 0 || d < 0 || k < 0) return 0;
        decisions += d;
        conflicts += k;
        budget.charge(16 + after - before + d + 16 * k);
        return status;
    }
};

// A blocked clause with hidden pivot l can be restored by flipping l
// when the clause is false. Every live clause containing -l then has
// another true literal. Undo deletions in reverse, never flipping a
// visible bit.
inline std::vector<bool> unblocked(int n, const Clauses &rows, const Projection &visible, Budget &b) {
    std::vector<std::vector<unsigned>> occurrence(2 * n + 1);
    std::vector<bool> live(rows.size(), true), queued(rows.size(), true);
    std::vector<int> marks(n + 1);
    std::vector<unsigned> pending;
    for (unsigned i = 0; i < rows.size(); ++i) {
        b.charge(1 + rows[i].size());
        for (int l : rows[i])
            if (!visible[var_of(l)]) occurrence[n + l].push_back(i);
        pending.push_back(i);
    }
    while (!pending.empty()) {
        const unsigned i = pending.back();
        pending.pop_back();
        queued[i] = false;
        const auto &c = rows[i];
        b.charge(1 + 3 * c.size());
        for (int x : c) marks[var_of(x)] = x;
        for (int x : c) {
            if (visible[var_of(x)]) continue;
            bool blocked = true;
            for (unsigned j : occurrence[n - x]) {
                b.charge();
                if (!live[j]) continue;
                b.charge(rows[j].size());
                if (std::none_of(rows[j].begin(), rows[j].end(),
                                 [&](int y) { return y != -x && marks[var_of(y)] == -y; })) {
                    blocked = false;
                    break;
                }
            }
            if (!blocked) continue;
            live[i] = false;
            for (int y : c)
                for (unsigned j : occurrence[n - y]) {
                    b.charge();
                    if (live[j] && !queued[j]) {
                        pending.push_back(j);
                        queued[j] = true;
                    }
                }
            break;
        }
        for (int x : c) marks[var_of(x)] = 0;
    }

    return live;
}

// Strengthen the residual by dropping every visible literal. Any one
// model of that stronger CNF works for every projection.
inline bool uniform(int n, const Clauses &rows, const Projection &visible, Search &s) {
    auto live = unblocked(n, rows, visible, s.budget);
    CaDiCaL::Solver sat;
    sat.set("quiet", 1);
    for (unsigned i = 0; i < rows.size(); ++i)
        if (live[i]) {
            s.budget.charge(1 + rows[i].size());
            for (int l : rows[i])
                if (!visible[var_of(l)]) sat.add(l);
            sat.add(0);
        }
    return s.solve(sat) == 10;
}

struct Extension {
    Projection fixed;
    Clauses rows;
    // Optional fresh AND outputs, numbered consecutively from fixed.size().
    // An empty conjunction defines true.
    Clauses definitions;
    Clause test;
    size_t parts = 0, distinct = 0;
};

// A total extension over the fixed bits is useful only if it satisfies
// the linking test. Prove the implication separately by refutation.
template <class Refute>
inline bool check_extension(const Extension &ext, Search &s, Refute refute) {
    if (ext.fixed.empty() || ext.test.empty()) return false;
    // Rows may only mention base variables; uniform() indexes by them.
    for (const auto &row : ext.rows)
        for (int l : row)
            if (!l || l <= -int(ext.fixed.size()) || l >= int(ext.fixed.size())) return false;
    if (!ext.rows.empty() && !uniform(int(ext.fixed.size()) - 1, ext.rows, ext.fixed, s)) return false;
    CaDiCaL::Solver sat;
    sat.set("quiet", 1);
    for (const auto &row : ext.rows) {
        s.budget.charge(1 + row.size());
        for (int l : row) sat.add(l);
        sat.add(0);
    }
    // Every assignment to the base extends uniquely through these
    // definitions. Check freshness and dependency order while encoding;
    // running blocked-clause elimination on a wide DAG can be quadratic.
    int next = int(ext.fixed.size());
    for (const auto &args : ext.definitions) {
        s.budget.charge(1 + 5 * args.size());
        for (int l : args) {
            if (!l || l <= -next || l >= next) return false;
            sat.clause(-next, l);
        }
        sat.add(next++);
        for (int l : args) sat.add(-l);
        sat.add(0);
    }
    s.budget.charge(ext.test.size());
    for (int l : ext.test) {
        if (!l || l <= -next || l >= next) return false;
        sat.clause(-l);
    }
    return refute(sat);
}

inline bool check_extension(const Extension &ext, Search &s) {
    return check_extension(ext, s, [&](auto &sat) { return s.solve(sat) == 20; });
}

} // namespace GanakInt::circuit::completion
