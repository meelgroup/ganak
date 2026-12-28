// SPDX-License-Identifier: MIT
#pragma once

// Sufficient conditions for exact coverage. A failed witness search says
// nothing about the count, so this pass never returns a partial answer.
#include "cofactor_witness.hpp"
#include "link_witness.hpp"
#include "simplify.hpp"

#include <cadical.hpp>

namespace GanakInt::circuit::completion {

// The separate work budget still applies to every SAT call and formula copy.
inline constexpr unsigned max_rounds = 32;

struct Search {
    Budget &budget;
    int64_t decisions = 0, conflicts = 0;

    int solve(CaDiCaL::Solver &s, int max_conflicts = 5000) {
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

// Excluded cubes may overlap. Add the signed size of each nonempty
// intersection to the full domain. A conflicting literal prunes all
// supersets. Both the recursion depth and intersection count are bounded.
inline std::optional<mpz_class> complement(int n, size_t shown, const Clauses &excluded, Budget &b) {
    if (excluded.size() > max_rounds) return {};
    b.charge(n);
    Clause assigned(n + 1), trail;
    unsigned intersections = 0;
    mpz_class answer = mpz_class(1) << shown;
    auto visit = [&](auto &self, size_t start, bool subtract) -> bool {
        for (size_t i = start; i < excluded.size(); ++i) {
            b.charge(1 + excluded[i].size());
            size_t before = trail.size();
            bool compatible = true;
            for (int l : excluded[i]) {
                int &mark = assigned[var_of(l)];
                if (mark == -l) {
                    compatible = false;
                    break;
                }
                if (!mark) {
                    mark = l;
                    trail.push_back(var_of(l));
                }
            }
            if (compatible) {
                if (++intersections > 65536) return false;
                b.charge(1 + shown / 64);
                mpz_class size = mpz_class(1) << (shown - trail.size());
                if (subtract) answer -= size;
                else answer += size;
                if (!self(self, i + 1, !subtract)) return false;
            }
            while (trail.size() > before) {
                assigned[trail.back()] = 0;
                trail.pop_back();
            }
        }
        return true;
    };
    if (!visit(visit, 0, true)) return {};
    return answer;
}

// Cover visible tuples by several fixed assignments to hidden leaves.
// Each new copy in 'open' asserts failure of one assignment, with fresh
// gate variables and shared visible bits. SAT in 'exact' proposes a new
// assignment. UNSAT there exposes a rejected cube. Count the
// complement only after the open formula has been proved inconsistent.
inline std::optional<mpz_class> cover(int n, const forward::Circuit &c, const Projection &visible, Search &s,
                                      std::string &detail) {
    auto &b = s.budget;
    const auto &rows = c.p.rows;
    std::vector<bool> test(rows.size());
    for (unsigned i : c.tests) test[i] = true;
    CaDiCaL::Solver open, exact;
    open.set("quiet", 1);
    exact.set("quiet", 1);
    Clause inputs, roots;
    Clauses rejected;
    b.charge(n);
    for (int x : c.leaves) {
        exact.freeze(x);
        if (visible[x]) {
            open.freeze(x);
            inputs.push_back(x);
        } else
            roots.push_back(x);
    }
    for (const auto &row : rows) {
        b.charge(1 + row.size());
        for (int x : row) exact.add(x);
        exact.add(0);
    }
    int fresh = n;
    unsigned copies = 0;
    for (;;) {
        int status = s.solve(open);
        if (status == 20) {
            detail = "witness cover, copies " + std::to_string(copies) + ", rejected cubes " +
                     std::to_string(rejected.size());
            return complement(n, inputs.size(), rejected, b);
        }
        if (status != 10) return {};
        b.charge(n);
        Clause tuple;
        for (int x : inputs) {
            int l = open.val(x) > 0 ? x : -x;
            exact.assume(l);
            tuple.push_back(l);
        }
        status = s.solve(exact);
        if (status == 20) {
            if (rejected.size() == max_rounds) return {};
            auto &excluded = rejected.emplace_back();
            for (int l : tuple)
                if (exact.failed(l)) excluded.push_back(l);
            if (excluded.empty()) {
                detail = "inconsistent witness formula";
                return mpz_class(0);
            }
            // A failed assumption set can contain irrelevant coordinates.
            // Shrink short cores. Each reduction requires its own UNSAT.
            if (excluded.size() <= 512) {
                for (size_t j = 0; j < excluded.size();) {
                    b.charge(excluded.size());
                    for (size_t i = 0; i < excluded.size(); ++i)
                        if (i != j) exact.assume(excluded[i]);
                    if (s.solve(exact) != 20) {
                        ++j;
                        continue;
                    }
                    excluded.erase(excluded.begin() + j);
                    // Preserve earlier coordinates. A previous SAT
                    // witness still works under fewer assumptions.
                    excluded.erase(std::remove_if(excluded.begin() + j, excluded.end(),
                                                  [&](int x) { return !exact.failed(x); }),
                                   excluded.end());
                }
            }
            if (excluded.empty()) {
                detail = "inconsistent witness formula";
                return mpz_class(0);
            }
            for (int l : excluded) open.add(-l);
            open.add(0);
            continue;
        }
        if (status != 10 || copies == max_rounds) return {};
        ++copies;
        b.charge(n + roots.size());
        std::vector<int> rename(n + 1);
        for (int x = 1; x <= n; ++x) rename[x] = visible[x] ? x : ++fresh;
        for (int y : roots) open.clause(exact.val(y) > 0 ? rename[y] : -rename[y]);
        Clause any;
        for (unsigned i = 0; i < rows.size(); ++i) {
            b.charge(1 + 3 * rows[i].size());
            if (test[i]) any.push_back(++fresh);
            for (int x : rows[i]) {
                int l = x > 0 ? rename[x] : -rename[-x];
                if (test[i])
                    open.clause(-fresh, -l);
                else
                    open.add(l);
            }
            if (!test[i]) open.add(0);
        }
        for (int l : any) open.add(l);
        open.add(0);
    }
}

// A hidden leaf can use a constant or one adjacent visible bit.
// The choice of neighbour is heuristic.
inline bool learn(int n, const forward::Circuit &c, const Projection &visible, Search &s, unsigned &rounds) {
    auto &b = s.budget;
    const auto &p = c.p;
    CaDiCaL::Solver bad, fit;
    bad.set("quiet", 1);
    fit.set("quiet", 1);
    // bad asks whether at least one uncovered clause is violated.
    // Every assignment to the leaves extends through the gate clauses.
    std::vector<bool> test(p.rows.size());
    for (unsigned i : c.tests) test[i] = true;
    Clause some;
    int fresh = n;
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

    // Map each hidden leaf to a constant or two table entries.
    // The fitting SAT instance numbers its parameters densely.
    std::vector<int> first(n + 1), neighbour(n + 1), parameters(1);
    for (const auto &row : p.rows)
        if (row.size() <= 3)
            for (int l : row)
                if (visible[var_of(l)])
                    for (int t : row) neighbour[var_of(t)] = var_of(l);
    for (int y : c.leaves) {
        if (visible[y]) {
            bad.freeze(y);
            continue;
        }
        first[y] = int(parameters.size());
        const int x = neighbour[y];
        if (!x)
            parameters.push_back(y);
        else {
            for (int guard : {x, -x}) {
                const int a = ++fresh;
                parameters.push_back(a);
                bad.clause(guard, -a, y);
                bad.clause(guard, a, -y);
            }
        }
    }
    for (unsigned i = 1; i < parameters.size(); ++i) {
        fit.freeze(int(i));
        bad.freeze(parameters[i]);
    }
    int next = int(parameters.size()) - 1;

    // Conjoin a fresh copy for each counterexample, sharing only the
    // strategy parameters. A fitting table is merely a conjecture:
    // only UNSAT in bad can certify the full projection.
    for (rounds = 0; rounds <= max_rounds; ++rounds) {
        b.charge(n + parameters.size());
        if (rounds)
            for (unsigned i = 1; i < parameters.size(); ++i) {
                int value = fit.val(int(i));
                if (value != int(i) && value != -int(i)) return false;
                bad.assume(value > 0 ? parameters[i] : -parameters[i]);
            }
        const int status = s.solve(bad);
        if (status == 20) return true;
        if (status != 10 || rounds == max_rounds || parameters.size() == 1) return false;
        // Specialize the copy under this visible assignment. Do not
        // allocate SAT variables or add unit clauses for pinned inputs.
        std::vector<int> rename(n + 1), values(n + 1);
        for (int x = 1; x <= n; ++x)
            if (visible[x]) values[x] = bad.val(x) > 0 ? x : -x;
        for (int y = 1; y <= n; ++y)
            if (!visible[y]) rename[y] = first[y] ? first[y] + (values[neighbour[y]] > 0) : ++next;
        for (const auto &row : p.rows) {
            b.charge(1 + 2 * row.size());
            if (std::any_of(row.begin(), row.end(), [&](int l) { return values[var_of(l)] == l; })) continue;
            for (int l : row)
                if (!visible[var_of(l)]) fit.add(l > 0 ? rename[l] : -rename[-l]);
            fit.add(0);
        }
        if (s.solve(fit) != 10) return false;
    }
    return false;
}

// Number of visible assignments in this split tuple making guard false,
// apart from bits outside the circuit. Compile only the fan-in of guard.
inline std::optional<mpz_class> multiplicity(const forward::Circuit &c, int guard, const Clause &group,
                                             const Clause &tuple, const Clause &local, Budget &b) {
    b.charge((1 << 16) + c.size + c.order.size());
    Bdd d(unsigned(local.size()), 262144, b);
    std::vector<Bdd::Ref> value(c.size);
    for (int l : tuple) value[var_of(l)] = l > 0;
    for (unsigned i = 0; i < local.size(); ++i) value[local[i]] = d.variable(i);
    for (auto [x, j] : c.order)
        if (group[x]) value[x] = gate_value(c, x, j, d, value);
    const auto target = guard < 0 ? value[var_of(guard)] : d.lnot(value[var_of(guard)]);
    if (d.over()) return {};
    b.charge(d.size());
    return d.count(target);
}

// Simplify both sides of a guard while preserving exactly the bits they
// share. The returned signed names and rows, not their colours, certify
// equality of the projected relations.
using Relation = std::pair<Clause, Clauses>;
inline std::optional<Relation> relation(Clauses rows, const Projection &shared, Budget &b) {
    const auto n = unsigned(shared.size() - 1);
    b.charge(6 * n + rows.size());
    auto f = simplify_preserving_projection(n, std::move(rows), shared, b);
    if (f.unsatisfiable) return {};
    auto &source = f.formula.clauses;
    auto live = unblocked(int(n), source, shared, b);
    Clauses kept;
    for (unsigned i = 0; i < source.size(); ++i)
        if (live[i]) kept.push_back(std::move(source[i]));
    copies::Components components(shared, b);
    auto order = components.canonical(kept, true);
    if (!order) return {};
    order->erase(std::remove_if(order->begin(), order->end(), [&](int l) { return !shared[var_of(l)]; }),
                 order->end());
    return Relation{std::move(*order), std::move(kept)};
}

// Restrict the residual to a comparison branch. If it realizes the same
// shared tuples as the active guard, every such tuple has a witness.
inline bool matches(const forward::Circuit &c, const Projection &visible, const Projection &shared,
                    const std::vector<bool> &covered, int guard) {
    const auto choices = copies::suggest(c, visible).tests;
    if (choices.empty() || choices.size() > 16) return false;
    auto &b = c.budget;
    Clauses left{{-guard}}, right;
    size_t cost = 0;
    for (unsigned i = 0; i < c.p.rows.size(); ++i) {
        const auto &row = c.p.rows[i];
        b.charge(1 + row.size());
        if (covered[i])
            left.push_back(row);
        else {
            auto &out = right.emplace_back();
            for (int l : row)
                if (l != guard) out.push_back(l);
            cost += 1 + out.size();
        }
    }
    const auto target = relation(std::move(left), shared, b);
    if (!target) return false;
    for (int l : choices) {
        b.charge(cost);
        right.push_back({l});
        auto candidate = relation(right, shared, b);
        right.pop_back();
        if (candidate == target) return true;
    }
    return false;
}

// Look for a single literal g, defined by a total circuit on the visible
// bits, between that circuit and the remaining existential formula R.
// Prove R(g=true) is total, then count the exceptions with g=false.
inline std::optional<mpz_class> guarded(int n, const forward::Circuit &c, const Projection &visible, Search &s,
                                       std::string &detail) {
    auto &b = s.budget;
    const auto &rows = c.p.rows;
    b.charge(6 * n + 2 * rows.size());
    Projection known = visible;
    std::vector<bool> covered(rows.size());
    Projection shared(n + 1);
    for (auto [x, j] : c.order) {
        const auto &g = c.gates[j];
        b.charge(1 + g.args.size() + g.help.size());
        if (std::any_of(g.args.begin(), g.args.end(), [&](int l) {
                return var_of(l) != x && !known[var_of(l)];
            })) continue;
        known[x] = 1;
        for (auto i : g.help) covered[i] = true;
    }

    detail = "no single guard, residual tests " + std::to_string(c.tests.size());
    int guard = 0;
    Clauses unguarded;
    for (unsigned i = 0; i < rows.size(); ++i) {
        if (covered[i]) continue;
        b.charge(1 + rows[i].size());
        bool conditional = false;
        for (int l : rows[i]) {
            if (visible[var_of(l)])
                shared[var_of(l)] = true;
            else if (known[var_of(l)]) {
                if (guard && guard != l) return {};
                guard = l;
                conditional = true;
            }
        }
        if (!conditional) unguarded.push_back(rows[i]);
    }
    if (!guard) return {};
    detail = "unproved unguarded residual";
    if (!uniform(n, unguarded, visible, s)) return {};

    // Label each wire by the immediate input of the guard it influences.
    // Split on visible bits reaching multiple inputs (-1) and on all
    // visible bits read by R. Group the others by input in the BDD.
    Clause group(n + 1);
    const int root = var_of(guard);
    group[root] = root;
    for (size_t i = c.order.size(); i--;) {
        const auto [x, j] = c.order[i];
        if (!group[x]) continue;
        for (int l : c.gates[j].args) {
            b.charge();
            const int v = var_of(l);
            if (v == x) continue;
            const int label = x == root ? v : group[x];
            if (!group[v]) group[v] = label;
            else if (group[v] != label) group[v] = -1;
        }
    }

    CaDiCaL::Solver left, right;
    left.set("quiet", 1);
    right.set("quiet", 1);
    Clause split, local;
    unsigned free = 0;
    for (int x = 1; x <= n; ++x) {
        if (!visible[x]) continue;
        if (shared[x] || group[x] == -1) {
            split.push_back(x);
            left.freeze(x);
            if (shared[x]) right.freeze(x);
        } else if (group[x])
            local.push_back(x);
        else
            ++free;
    }
    if (local.size() > 512) {
        if (matches(c, visible, shared, covered, guard)) {
            detail = "matching projections across guard";
            return mpz_class(1) << (split.size() + local.size() + free);
        }
        detail = "wide guard BDD, local bits " + std::to_string(local.size());
        return {};
    }
    detail = "guard search limit";
    b.charge(10 * local.size());
    std::sort(local.begin(), local.end(), [&](int x, int y) {
        return group[x] == group[y] ? x < y : group[x] < group[y];
    });
    for (unsigned i = 0; i < rows.size(); ++i) {
        auto &sat = covered[i] ? left : right;
        b.charge(1 + rows[i].size());
        for (int l : rows[i])
            if (covered[i] || l != guard) sat.add(l);
        sat.add(0);
    }
    left.clause(-guard);

    // Every visible assignment with g false gives one split tuple.
    // A witness for R accepts all tuples with the same shared bits.
    // Otherwise subtract exactly this tuple and block it before continuing.
    unsigned accepted = 0, rejected = 0;
    mpz_class answer = mpz_class(1) << (split.size() + local.size() + free);
    for (;;) {
        int status = s.solve(left);
        if (status == 20) {
            detail = "guarded projection, accepted " + std::to_string(accepted) + ", rejected " +
                     std::to_string(rejected) + ", split " + std::to_string(split.size());
            return answer;
        }
        if (status != 10 || accepted + rejected == 4096) return {};
        b.charge(3 * split.size());
        Clause tuple;
        for (int x : split) {
            int l = left.val(x) > 0 ? x : -x;
            tuple.push_back(l);
            if (shared[x]) right.assume(l);
        }
        status = s.solve(right);
        if (status == 10) {
            ++accepted;
            for (int l : tuple)
                if (shared[var_of(l)]) left.add(-l);
        } else if (status == 20) {
            if (++rejected > 256) return {};
            auto count = multiplicity(c, guard, group, tuple, local, b);
            if (!count) return {};
            answer -= *count << free;
            for (int l : tuple) left.add(-l);
        } else
            return {};
        left.add(0);
    }
}

// A total extension over the fixed bits is useful only if it satisfies
// the linking test. Prove the implication separately by refutation.
inline bool links(const copies::Extension &ext, Search &s) {
    if (!uniform(int(ext.fixed.size()) - 1, ext.rows, ext.fixed, s)) return false;
    CaDiCaL::Solver sat;
    sat.set("quiet", 1);
    for (const auto &row : ext.rows) {
        s.budget.charge(1 + row.size());
        for (int l : row) sat.add(l);
        sat.add(0);
    }
    for (int l : ext.test) sat.clause(-l);
    return s.solve(sat) == 20;
}

// A successful orientation leaves all visible bits free. These
// classes of certificates use only total, acyclic definitions.
inline std::optional<mpz_class> synthesize(int n, const count_proof::Problem &p, const Projection &visible,
                                           Search &s, std::string &detail) {
    forward::Circuit c(p, s.budget, &visible, n);
    c.recover(true);
    const auto shown = std::count_if(visible.begin(), visible.end(), [](auto v) { return v != 0; });
    if (c.gates.size() * 3 < size_t(n - shown)) {
        detail = "too few gate candidates";
        return {};
    }
    constexpr unsigned max_tests = 64;
    // Above this many pins the methods copying whole circuits would
    // already decline. Try copying matched inputs and witnesses instead.
    s.budget.charge(p.rows.size());
    Clause image;
    if (std::count_if(p.rows.begin(), p.rows.end(), [](const auto &r) { return r.size() == 1; }) > max_tests)
        image = copies::suggest(c, visible).aliases(c.size);
    if (!image.empty()) {
        // Try copied witnesses on a separate circuit whose alias targets
        // are inputs, so the methods below see the usual orientation.
        try {
            forward::Circuit copy(p, s.budget, &visible, n);
            copy.recover(true);
            Projection seeds = visible;
            for (int x = 1; x <= n; ++x)
                if (image[x] != x) seeds[x] = 1;
            copy.inputs = &seeds;
            copy.orient(true);
            auto ext = copies::prepare(copy, visible, std::move(image));
            if (ext && links(*ext, s)) {
                detail = "copied witnesses, components " + std::to_string(ext->parts) +
                         ", distinct " + std::to_string(ext->distinct);
                return mpz_class(1) << shown;
            }
        } catch (const forward::Decline &) {
            // A component outside the circuit model: fall through.
        }
    }
    c.orient();
    if (c.tests.size() > max_tests) return guarded(n, c, visible, s, detail);
    if (c.tests.size() > 1)
        if (auto z = cover(n, c, visible, s, detail)) return z;
    unsigned rounds = 0;
    if (!learn(n, c, visible, s, rounds)) return guarded(n, c, visible, s, detail);
    detail = "one-bit witnesses, counterexamples " + std::to_string(rounds);
    return mpz_class(1) << shown;
}

inline std::optional<mpz_class> count(unsigned n, const Clauses &rows, const Projection &visible, Budget &b,
                                      std::string &detail) {
    detail = "input size or projection";
    if (!n || n > 131072 || rows.size() > 524288 || visible.size() != n + 1 || visible[0]) return {};
    const bool large = n > 20000 || rows.size() > 65536;
    const bool oversized = n > 65536 || rows.size() > 262144;
    b.charge(n + rows.size());
    size_t width = 0, literals = 0, units = 0;
    for (const auto &row : rows) {
        width = std::max(width, row.size());
        units += row.size() == 1;
        literals += row.size();
    }
    b.charge(literals);
    const bool wide = width > (large && !oversized ? 4096u : 128u);
    if (oversized && !wide) return {};
    if ((wide || large) && literals > 1'048'576) return {};
    if (wide && (width > 8192 || !units || units > 64)) {
        detail = "wide clause or unit count";
        return {};
    }
    const auto shown = std::count_if(visible.begin(), visible.end(), [](auto v) { return v != 0; });
    if (!shown || shown == n) return {};
    count_proof::Problem p;
    std::vector<int> marks(n + 1), occurrences(n + 1);
    for (auto &row : rows) {
        b.charge(1 + 8 * row.size());
        Clause c = row;
        for (int l : c)
            if (!l || l < -int(n) || l > int(n) || (!large && !wide && ++occurrences[var_of(l)] > 512)) {
                detail = "literal range or high occurrence";
                return {};
            }
        if (!normalize_clause(c, marks)) continue;
        if (std::all_of(c.begin(), c.end(), [&](int l) { return visible[var_of(l)]; })) {
            detail = "all-visible clause";
            return {};
        }
        p.rows.push_back(std::move(c));
    }
    Search s{b};
    std::optional<mpz_class> covered;
    auto try_link = [&](Budget &work) {
        return link::count(int(n), p.rows, visible, work, detail, [&](auto &solver) { return s.solve(solver); });
    };
    if (wide) {
        p.vars.resize(n);
        std::iota(p.vars.begin(), p.vars.end(), 1);
        auto solve = [&](auto &solver, int limit) { return s.solve(solver, limit); };
        if (!cofactor::prove(int(n), p, visible, b, detail, solve)) return {};
    } else if (large) {
        covered = try_link(b);
        if (!covered) return {};
    } else if (uniform(int(n), p.rows, visible, s))
        detail = "uniform after hidden blocking";
    else {
        // Leave most of the allowance for the circuit certificates.
        try {
            covered = b.limited(std::min<uint64_t>(8'000'000, b.remaining() / 4), try_link);
        } catch (const OutOfBudget &) {
            // Only the link sublimit was exhausted. Continue with the remaining work.
        }
        if (!covered) {
            p.vars.resize(n);
            std::iota(p.vars.begin(), p.vars.end(), 1);
            try {
                covered = synthesize(int(n), p, visible, s, detail);
                if (!covered) return {};
            } catch (const forward::Decline &) {
                detail = "gate limit";
                return {};
            }
        }
    }
    detail += ", SAT decisions " + std::to_string(s.decisions) + " conflicts " + std::to_string(s.conflicts);
    if (covered) return covered;
    return mpz_class(1) << shown;
}

} // namespace GanakInt::circuit::completion
