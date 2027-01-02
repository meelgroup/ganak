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
        if (a.empty() || b.empty() || a.size() * b.size() > 512) return false;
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
                if (out.size() > (remaining < 1500 ? 40u : 6u) || out.size() > a.size() + b.size()) return false;
            }
        while (!a.empty()) erase(*a.begin());
        while (!b.empty()) erase(*b.begin());
        for (auto &c : out) add(c);
        return true;
    }

    using Ref = Bdd::Ref;

    // Propagate branch assumptions and proved units. Visible assignments
    // are put back as unit clauses because we return a Boolean function
    // over the original prefix, including all its fixed coordinates.
    static bool propagate(Formula &f, const Projection &mask, Budget &budget) {
        const int n = int(f.n);
        auto &rows = f.clauses;
        std::vector<std::vector<unsigned>> use(2 * n + 1);
        std::vector<int8_t> value(n + 1);
        Clause trail;
        auto push = [&](int x) {
            int v = var_of(x), sign = x < 0 ? -1 : 1;
            if (value[v]) return value[v] == sign;
            value[v] = sign;
            trail.push_back(x);
            return true;
        };
        budget.charge(n);
        for (unsigned i = 0; i < rows.size(); ++i) {
            const auto &row = rows[i];
            budget.charge(row.size() + 1);
            if (row.empty() || (row.size() == 1 && !push(row.front()))) return false;
            for (int l : row) use[n + l].push_back(i);
        }
        auto eval = [&](int l) { return l < 0 ? -value[-l] : value[l]; };
        for (size_t j = 0; j < trail.size(); ++j)
            for (unsigned i : use[n - trail[j]]) {
                int last = 0;
                bool ready = true;
                for (int l : rows[i]) {
                    budget.charge();
                    int y = eval(l);
                    if (y < 0) continue;
                    if (y > 0 || last) {
                        ready = false;
                        break;
                    }
                    last = l;
                }
                if (ready && (!last || !push(last))) return false;
            }
        for (auto &row : rows) {
            budget.charge(row.size());
            if (std::any_of(row.begin(), row.end(), [&](int l) { return eval(l) > 0; }))
                row.clear();
            else {
                std::erase_if(row, [&](int l) { return eval(l) < 0; });
                if (row.empty()) return false;
            }
        }
        std::erase_if(rows, [](const auto &row) { return row.empty(); });
        for (int x : trail)
            if (mask[var_of(x)]) rows.push_back({x});
        return true;
    }

    // Compact the hidden suffix as the formula shrinks. Every branch
    // must keep the same visible order for union in the shared diagram.
    std::optional<Ref> branch(int pin, const std::vector<unsigned> &rank, unsigned hidden,
                              Bdd &projected, std::string &detail, unsigned depth, unsigned &calls) {
        Formula next{projected.levels() + hidden, {}};
        Projection mask(next.n + 1);
        for (unsigned i = 1; i <= projected.levels(); ++i) mask[i] = 1;
        auto renamed = [&](int x) { return (x < 0 ? -1 : 1) * int(1 + rank[var_of(x)]); };
        next.clauses.push_back({renamed(pin)});
        budget.charge(cs.size());
        for (unsigned i = 0; i < cs.size(); ++i) {
            if (!alive[i]) continue;
            budget.charge(cs[i].size());
            Clause &row = next.clauses.emplace_back();
            for (int x : cs[i]) row.push_back(renamed(x));
        }
        if (!propagate(next, mask, budget)) return Bdd::False;
        if (probe(next, mask, budget) && !propagate(next, mask, budget)) return Bdd::False;
        return Residual(std::move(next), mask, budget).diagram(projected, detail, depth + 1, calls);
    }

    void shrink() {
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
    }

    std::optional<Ref> diagram(Bdd &projections, std::string &detail, unsigned depth, unsigned &calls) {
        ++calls;
        if (depth > 64 || calls > 12000) return {};

        if (depth) shrink();
        if (remaining > 12000) return {};
        std::vector<unsigned> rank(n + 1);
        unsigned shown = 0, hidden = 0;
        for (int v = 1; v <= n; ++v)
            if (visible[v]) rank[v] = shown++;
        for (int v = 1; v <= n; ++v)
            if (!visible[v] && (!use[n - v].empty() || !use[n + v].empty())) rank[v] = shown + hidden++;
        if (!depth) detail = "residual clauses " + std::to_string(remaining) + " hidden " + std::to_string(hidden);
        if (hidden > 2048) return {};
        if (hidden > 12) {
            int pivot = 0;
            size_t best = 0;
            for (int v = 1; v <= n; ++v) {
                size_t weight = use[n - v].size() + use[n + v].size();
                if (!visible[v] && weight > best) {
                    best = weight;
                    pivot = v;
                }
            }
            // Limit the expensive split to remainders with a prominent
            // hidden pivot. This is only a cost filter at the root.
            if (!depth && best * 16 < remaining) return {};
            // Existential alternatives can have overlapping projections.
            // OR their functions and count once, after all such unions.
            auto a = branch(pivot, rank, hidden, projections, detail, depth, calls);
            if (!a || *a == Bdd::True) return a;
            auto b = branch(-pivot, rank, hidden, projections, detail, depth, calls);
            if (!b) return {};
            Ref root = projections.lor(*a, *b);
            if (projections.over()) return {};
            return root;
        }
        budget.charge(5000);
        Bdd all(shown + hidden, 250000, budget);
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
        return root;
    }

    std::optional<mpz_class> count(std::string &detail) {
        unsigned shown = std::count_if(visible.begin(), visible.end(), [](auto b) { return b != 0; });
        Bdd projections(shown, 500000, budget);
        unsigned calls = 0;
        auto root = diagram(projections, detail, 0, calls);
        detail += " calls " + std::to_string(calls) + " BDD " + std::to_string(projections.size());
        if (!root || projections.over()) return {};
        return projections.count(*root);
    }
};
} // namespace detail

// The caller validates one-based literals and the projection mask.
// Preserve all visible variables. The simplifier accounts for visible
// aliases and unused classes each time it renumbers.
inline std::optional<mpz_class> count(unsigned n, const Clauses &rows, Projection visible,
                                      Budget &budget, std::string &detail) {
    unsigned free = 0;
    auto reduced = budget.limited(32'000'000, [&](Budget &work) -> std::optional<detail::Residual> {
        auto q = simplify({n, rows}, work, &visible);
        if (q.unsatisfiable) return {};
        free = q.free;
        if (detail::probe(q.formula, visible, work)) {
            q = simplify(q.formula, work, &visible);
            if (q.unsatisfiable) return {};
            free += q.free;
        }
        detail::Residual problem(std::move(q.formula), visible, work);
        problem.shrink();
        return problem;
    });
    if (!reduced) return mpz_class(0);
    auto z = reduced->count(detail);
    if (z) *z <<= free;
    return z;
}
} // namespace GanakInt::circuit::peel
