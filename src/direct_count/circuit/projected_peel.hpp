// SPDX-License-Identifier: MIT
#pragma once
#include "bdd.hpp"
#include "simplify.hpp"

#include <iterator>
#include <set>
#include <vector>

namespace GanakInt::circuit::peel {
namespace detail {

// Probe both signs of hidden variables. A conflict proves a unit. A
// truncated probe is only a missed simplification.
inline bool probe(Formula &f, const Projection &visible, Budget &budget) {
    const int n = int(f.n);
    auto &cs = f.clauses;
    std::vector<std::vector<unsigned>> use(2 * n + 1);
    budget.charge(n);
    for (unsigned i = 0; i < cs.size(); ++i) {
        budget.charge(cs[i].size());
        for (int l : cs[i]) use[n + l].push_back(i);
    }
    std::vector<int> seen(2 * n + 1), trail;
    auto fails = [&](int start) {
        unsigned visits = 0;
        seen[n + start] = start;
        trail.assign(1, start);
        for (size_t j = 0; j < trail.size(); ++j)
            for (unsigned i : use[n - trail[j]]) {
                if (++visits > 256) return false;
                int only = 0;
                for (int l : cs[i]) {
                    budget.charge();
                    if (seen[n - l] == start) continue;
                    if (seen[n + l] == start || only) {
                        only = n + 1;
                        break;
                    }
                    only = l;
                }
                if (!only) return true;
                if (only <= n) {
                    seen[n + only] = start;
                    trail.push_back(only);
                }
            }
        return false;
    };
    bool changed = false;
    for (int v = 1; v <= n; ++v) {
        if (visible[v] || use[n - v].empty() || use[n + v].empty()) continue;
        for (int l : {v, -v})
            if (fails(l)) {
                cs.push_back({-l});
                changed = true;
                break;
            }
    }
    return changed;
}

// Every row is sorted and has distinct variables after simplification.
// Only hidden pivots can be removed. Use exact sets of active occurrences
// because a deleted row can expose new blocked clauses.
struct Residual {
    const int n;
    const Projection &visible;
    Budget &budget;
    Clauses cs;
    std::vector<std::set<unsigned>> use;
    std::vector<bool> alive;
    size_t remaining = 0;

    Residual(Formula f, const Projection &mask, Budget &work)
        : n(f.n), visible(mask), budget(work), use(2 * n + 1) {
        for (auto &row : f.clauses) {
            std::sort(row.begin(), row.end());
            add(std::move(row));
        }
    }

    void add(Clause row) {
        budget.charge(row.size() + 1);
        for (int l : row) use[n + l].insert(cs.size());
        cs.push_back(std::move(row));
        alive.push_back(true);
        ++remaining;
    }

    void erase(unsigned i) {
        budget.charge(cs[i].size() + 1);
        for (int l : cs[i]) use[n + l].erase(i);
        alive[i] = false;
        --remaining;
    }

    bool tautology(const Clause &p, const Clause &q, int x) {
        budget.charge(p.size() + 1);
        for (int l : p)
            if (l != x && std::binary_search(q.begin(), q.end(), -l)) return true;
        return false;
    }

    // A clause blocked on a hidden literal can be discarded. A witness
    // violating it can flip the pivot without breaking any opposite use.
    void blocked() {
        std::vector<int> queue;
        std::vector<bool> queued(n + 1);
        auto push = [&](int v) {
            if (visible[v] || queued[v]) return;
            queue.push_back(v);
            queued[v] = true;
        };
        for (int v = 1; v <= n; ++v) push(v);
        std::vector<unsigned> deleted;
        for (size_t k = 0; k < queue.size(); ++k) {
            int v = queue[k];
            queued[v] = false;
            for (int x : {v, -v}) {
                budget.charge();
                const auto &a = use[n + x], &b = use[n - x];
                if (a.size() * b.size() > 4096) continue;
                deleted.clear();
                for (unsigned i : a)
                    if (std::all_of(b.begin(), b.end(), [&](unsigned j) {
                        return tautology(cs[i], cs[j], x);
                    })) deleted.push_back(i);
                for (unsigned i : deleted) {
                    for (int y : cs[i]) push(var_of(y));
                    erase(i);
                }
            }
        }
    }

    // Replace both pivot buckets by every non-tautological resolvent.
    // Avoid growth and leave expensive buckets in place.
    bool resolve(int v) {
        budget.charge();
        const auto &a = use[n + v], &b = use[n - v];
        if (a.empty() || b.empty() || a.size() * b.size() > 32) return false;
        std::set<Clause> out;
        for (unsigned i : a)
            for (unsigned j : b) {
                if (tautology(cs[i], cs[j], v)) continue;
                budget.charge(cs[i].size() + cs[j].size());
                Clause r;
                std::set_union(cs[i].begin(), cs[i].end(), cs[j].begin(), cs[j].end(),
                               std::back_inserter(r));
                std::erase(r, v);
                std::erase(r, -v);
                if (r.size() > 256) return false;
                out.insert(std::move(r));
                if (out.size() > (remaining < 1500 ? 32u : 4u) || out.size() > a.size() + b.size()) return false;
            }
        while (!a.empty()) erase(*a.begin());
        while (!b.empty()) erase(*b.begin());
        for (auto &c : out) add(c);
        return true;
    }

    std::optional<mpz_class> count(std::string &detail) {
        for (int pass = 0; ; ++pass) {
            blocked();
            if (pass == 8 || remaining == 0) break;
            bool changed = false;
            for (int i = 1; i <= n; ++i) {
                int v = pass % 2 ? i : n + 1 - i;
                if (!visible[v]) changed |= resolve(v);
            }
            if (!changed) break;
        }
        detail = "residual clauses " + std::to_string(remaining);
        if (remaining > 1500) return {};
        std::vector<unsigned> rank(n + 1);
        unsigned shown = 0, hidden = 0;
        for (int v = 1; v <= n; ++v)
            if (visible[v]) rank[v] = shown++;
        for (int v = 1; v <= n; ++v)
            if (!visible[v] && (!use[n - v].empty() || !use[n + v].empty())) rank[v] = shown + hidden++;
        detail += " hidden " + std::to_string(hidden);
        if (hidden > 64) return {};
        Bdd all(shown + hidden, 250000, budget), projections(shown, 250000, budget);
        auto root = Bdd::True;
        for (unsigned i = 0; i < cs.size(); ++i) {
            if (!alive[i]) continue;
            // Prepending literals in BDD order avoids quadratic diagrams
            // when a wide clause spans most of the visible variables.
            auto &row = cs[i];
            budget.charge(row.size());
            std::sort(row.begin(), row.end(), [&](int a, int b) {
                return rank[var_of(a)] > rank[var_of(b)];
            });
            auto clause = Bdd::False;
            for (int x : row) {
                auto ref = all.variable(rank[var_of(x)]);
                clause = all.lor(clause, x < 0 ? all.lnot(ref) : ref);
            }
            root = all.land(root, clause);
            if (all.over()) return {};
        }
        // Every non-false suffix admits some hidden extension. Project it
        // away before counting, even when it admits several witnesses.
        root = projections.project_prefix(all, root);
        if (projections.over()) return {};
        detail += " BDD " + std::to_string(all.size());
        return projections.count(root);
    }
};
} // namespace detail

// The caller validates one-based literals and the projection mask.
// Preserve all visible variables. The simplifier accounts for visible
// aliases and unused classes each time it renumbers.
inline std::optional<mpz_class> count(unsigned n, const Clauses &rows, Projection visible,
                                      Budget &budget, std::string &detail) {
    auto q = simplify({n, rows}, budget, &visible);
    if (q.unsatisfiable) return mpz_class(0);
    unsigned free = q.free;
    if (detail::probe(q.formula, visible, budget)) {
        q = simplify(q.formula, budget, &visible);
        if (q.unsatisfiable) return mpz_class(0);
        free += q.free;
    }
    auto z = detail::Residual(std::move(q.formula), visible, budget).count(detail);
    if (z) *z <<= free;
    return z;
}
} // namespace GanakInt::circuit::peel
