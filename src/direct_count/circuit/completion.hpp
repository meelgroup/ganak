// SPDX-License-Identifier: MIT
#pragma once

// Sufficient conditions for a full projection. A failed witness search says
// nothing about the count, so this pass never returns a partial answer.
#include "forward_circuit.hpp"

#include <cadical.hpp>

namespace GanakInt::circuit::completion {

struct Search {
    Budget &budget;
    int64_t decisions = 0, conflicts = 0;

    int solve(CaDiCaL::Solver &s) {
        const auto cap = int(std::min<uint64_t>(1'000'000, budget.remaining()));
        if (cap < 16 || !s.limit("decisions", cap) || !s.limit("conflicts", std::min(5000, cap / 16))) return 0;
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
// visible bit. The residual is strengthened by dropping every visible
// literal: any one model of that stronger CNF works for every projection.
inline bool uniform(int n, const Clauses &rows, const Projection &visible, Search &s) {
    std::vector<std::vector<unsigned>> occurrence(2 * n + 1);
    std::vector<bool> live(rows.size(), true), queued(rows.size(), true);
    std::vector<int> marks(n + 1);
    std::vector<unsigned> pending;
    for (unsigned i = 0; i < rows.size(); ++i) {
        s.budget.charge(1 + rows[i].size());
        for (int l : rows[i])
            if (!visible[var_of(l)]) occurrence[n + l].push_back(i);
        pending.push_back(i);
    }
    while (!pending.empty()) {
        const unsigned i = pending.back();
        pending.pop_back();
        queued[i] = false;
        const auto &c = rows[i];
        s.budget.charge(1 + 3 * c.size());
        for (int x : c) marks[var_of(x)] = x;
        for (int x : c) {
            if (visible[var_of(x)]) continue;
            bool blocked = true;
            for (unsigned j : occurrence[n - x]) {
                s.budget.charge();
                if (!live[j]) continue;
                s.budget.charge(rows[j].size());
                if (std::none_of(rows[j].begin(), rows[j].end(), [&](int y) {
                        return y != -x && marks[var_of(y)] == -y;
                    })) {
                    blocked = false;
                    break;
                }
            }
            if (!blocked) continue;
            live[i] = false;
            for (int y : c)
                for (unsigned j : occurrence[n - y]) {
                    s.budget.charge();
                    if (live[j] && !queued[j]) {
                        pending.push_back(j);
                        queued[j] = true;
                    }
                }
            break;
        }
        for (int x : c) marks[var_of(x)] = 0;
    }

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

// Recover total acyclic definitions with every visible bit a leaf.
// The remaining hidden leaves can each be a constant or a function
// of one adjacent visible bit. The choice of neighbour is heuristic.
inline bool synthesize(int n, const count_proof::Problem &p, const Projection &visible,
                       Search &s, unsigned &rounds) {
    auto &b = s.budget;
    forward::Circuit c(p, b, &visible, n);
    c.recover();
    if (c.gates.size() * 3 < size_t(n)) return false;
    c.orient();
    if (c.tests.size() > 64) return false;

    CaDiCaL::Solver bad, fit;
    bad.set("quiet", 1);
    fit.set("quiet", 1);
    // bad asks whether at least one uncovered clause is violated.
    // Every assignment to the leaves extends through the gate clauses.
    std::vector<bool> test(p.rows.size());
    for (unsigned i : c.tests) test[i] = true;
    Clause some;
    int fresh = 3 * n;
    for (unsigned i = 0; i < p.rows.size(); ++i) {
        const auto &row = p.rows[i];
        b.charge(1 + 3 * row.size());
        if (test[i]) {
            some.push_back(++fresh);
            for (int x : row) bad.clause(-fresh, -x);
        } else {
            for (int x : row) bad.add(x);
            bad.add(0);
        }
    }
    for (int l : some) bad.add(l);
    bad.add(0);

    // For leaf y use the two parameters n+y and 2n+y as a truth
    // table indexed by its neighbour. Without one, use y itself.
    std::vector<int> roots, neighbour(n + 1), parameters;
    for (const auto &row : p.rows)
        if (row.size() <= 3)
            for (int l : row) if (visible[var_of(l)])
                for (int t : row) neighbour[var_of(t)] = var_of(l);
    for (int y : c.leaves) {
        if (visible[y]) {
            bad.freeze(y);
            continue;
        }
        roots.push_back(y);
        const int x = neighbour[y];
        if (!x) parameters.push_back(y);
        else {
            for (int k : {1, 2}) {
                const int a = k * n + y, guard = k == 1 ? x : -x;
                parameters.push_back(a);
                bad.clause(guard, -a, y);
                bad.clause(guard, a, -y);
            }
        }
    }
    for (int a : parameters) {
        fit.freeze(a);
        bad.freeze(a);
    }

    // Conjoin a fresh copy for each counterexample, sharing only the
    // strategy parameters. A fitting table is merely a conjecture:
    // only UNSAT in bad can certify the full projection.
    for (rounds = 0; rounds <= 16; ++rounds) {
        b.charge(n + parameters.size());
        if (rounds)
            for (int a : parameters) bad.assume(fit.val(a));
        const int status = s.solve(bad);
        if (status == 20) return true;
        if (status != 10 || rounds == 16 || parameters.empty()) return false;
        std::vector<int> rename(n + 1);
        for (int x = 1; x <= n; ++x) {
            rename[x] = ++fresh;
            if (visible[x]) fit.clause(bad.val(x) > 0 ? fresh : -fresh);
        }
        for (int y : roots) {
            const int x = neighbour[y];
            rename[y] = x ? (bad.val(x) > 0 ? 2 * n : n) + y : y;
        }
        for (const auto &row : p.rows) {
            b.charge(1 + row.size());
            for (int l : row) fit.add(l > 0 ? rename[l] : -rename[-l]);
            fit.add(0);
        }
        if (s.solve(fit) != 10) return false;
    }
    return false;
}

inline std::optional<mpz_class> count(unsigned n, const Clauses &rows, const Projection &visible,
                                       Budget &b, std::string &detail) {
    if (!n || n > 8192 || rows.size() > 32768 || visible.size() != n + 1 || visible[0]) return {};
    b.charge(n);
    const auto shown = std::count_if(visible.begin(), visible.end(), [](auto v) { return v != 0; });
    if (!shown || shown == n) return {};
    count_proof::Problem p;
    std::vector<int> marks(n + 1), occurrences(n + 1);
    for (auto &row : rows) {
        if (row.size() > 128) return {};
        b.charge(1 + 8 * row.size());
        Clause c = row;
        for (int l : c)
            if (!l || l < -int(n) || l > int(n) || ++occurrences[var_of(l)] > 256) return {};
        if (!normalize_clause(c, marks)) continue;
        if (std::all_of(c.begin(), c.end(), [&](int l) { return visible[var_of(l)]; })) return {};
        p.rows.push_back(std::move(c));
    }
    Search s{b};
    unsigned rounds = 0;
    if (uniform(int(n), p.rows, visible, s)) detail = "uniform after hidden blocking";
    else {
        p.vars.resize(n);
        std::iota(p.vars.begin(), p.vars.end(), 1);
        try {
            if (!synthesize(int(n), p, visible, s, rounds)) return {};
        } catch (const forward::Decline &) {
            return {};
        }
        detail = "one-bit witnesses, counterexamples " + std::to_string(rounds);
    }
    detail += ", SAT decisions " + std::to_string(s.decisions) + " conflicts " + std::to_string(s.conflicts);
    return mpz_class(1) << shown;
}

} // namespace GanakInt::circuit::completion
