// SPDX-License-Identifier: MIT
#pragma once

#include "cofactors.hpp"
#include "../circuit/binary_clauses.hpp"
#include "../circuit/simplify.hpp"
#include "../elimination/count.hpp"
#include <cadical.hpp>
#include <map>
#include <numeric>

namespace GanakInt::control {
namespace backbone {
using namespace circuit;
struct Limit {};

inline void load(CaDiCaL::Solver &solver, const Formula &f, Budget &b) {
    solver.set("quiet", 1);
    b.charge(f.n + f.clauses.size());
    for (const auto &row : f.clauses) {
        b.charge(row.size());
        for (int l : row) solver.add(l);
        solver.add(0);
    }
}

inline int check(CaDiCaL::Solver &s, Budget &b) {
    if (!s.limit("decisions", 200000) || !s.limit("conflicts", 10000)) throw Limit{};
    auto before = s.get_statistic_value("ticks");
    int status = s.solve();
    auto after = s.get_statistic_value("ticks");
    if (before < 0 || after < before) throw Limit{};
    b.charge(1 + after - before);
    return status;
}

// The intersection of sampled models merely supplies candidates. Only
// UNSAT with the disjunction of their negations proves all of them at
// once. CaDiCaL discards each temporary constraint after one solve.
inline void force(Simplified &u, Budget &b) {
    auto &f = u.formula;
    CaDiCaL::Solver s;
    load(s, f, b);
    for (int i = 1; i <= int(f.n); ++i) s.freeze(i);
    Clause common;
    for (int i = 0; i < 160; ++i) {
        int status = check(s, b);
        if (status == 20) {
            if (!i) {
                u.unsatisfiable = true;
                return;
            }
            for (int l : common) f.clauses.push_back({l});
            auto next = simplify(f, b);
            next.free += u.free;
            u = std::move(next);
            return;
        }
        if (status != 10) return;
        b.charge(f.n + 3 * common.size());
        if (!i) {
            for (int v = 1; v <= int(f.n); ++v) {
                int l = s.val(v);
                if (l != v && l != -v) throw Limit{};
                common.push_back(l);
            }
        } else {
            auto removed = std::erase_if(common, [&](int l) { return s.val(var_of(l)) != l; });
            if (!removed) throw Limit{};
        }
        if (common.empty()) return;
        for (int l : common) s.constrain(-l);
        s.constrain(0);
    }
}

// Order by the activity of the indicators sharing a control input.
inline Clause inputs(const Formula &f, const Clause &indicators, Budget &b, bool require_core) {
    std::vector<uint64_t> score(f.n + 1), weight(f.n + 1);
    std::vector<bool> flags(f.n + 1);
    for (int x : indicators) {
        if (x <= 0 || x > int(f.n)) throw Limit{};
        flags[x] = true;
    }
    BinaryClauses binary;
    for (const auto &r : f.clauses) {
        b.charge(2 * r.size() + 1);
        for (int l : r) {
            if (!l || l < -int(f.n) || l > int(f.n)) throw Limit{};
            score[var_of(l)] += 1 + 256 / r.size();
        }
        if (r.size() == 2) binary.emplace(pair_key(r[0], r[1]), 0);
    }
    for (const auto &r : f.clauses) {
        if (r.empty() || r.back() > 0 || !flags[-r.back()]) continue;
        Clause terms;
        std::vector<uint32_t> proof;
        b.charge(r.size());
        if (!prove_and(binary, r, r.back(), terms, proof)) continue;
        for (int l : terms) weight[var_of(l)] += score[-r.back()];
    }
    Clause order;
    for (int x = 1; x <= int(f.n); ++x)
        if (weight[x]) order.push_back(x);
    std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return weight[x] > weight[y]; });
    // A dense subformula on the control inputs often has far fewer
    // models than the same number of inputs chosen by activity alone.
    // Peel low-degree vertices and every clause they touch. This pass
    // only selects coordinates. All clauses remain in the counted CNF.
    std::vector<const Clause *> rows;
    for (const auto &row : f.clauses)
        if (!row.empty() && std::all_of(row.begin(), row.end(), [&](int l) { return weight[var_of(l)] > 0; }))
            rows.push_back(&row);
    Clause degree(f.n + 1);
    for (;;) {
        b.charge(f.n + rows.size());
        std::fill(degree.begin(), degree.end(), 0);
        for (auto r : rows) {
            b.charge(2 * r->size());
            for (int l : *r) ++degree[var_of(l)];
        }
        auto removed = std::erase_if(rows, [&](auto r) {
            return std::any_of(r->begin(), r->end(), [&](int l) { return degree[var_of(l)] < 6; });
        });
        if (!removed) break;
    }
    Clause core;
    for (int x : order)
        if (degree[x]) core.push_back(x);
    if (core.size() >= 4 && core.size() <= 24) return core;
    if (require_core) throw Limit{};
    if (order.size() > 24) order.resize(24);
    return order;
}

struct Search {
    const Formula &f;
    Budget &budget;
    unsigned gates;
    Clause order, prefix;
    CaDiCaL::Solver solver;
    uint64_t nodes = 0, leaves = 0, live = 0;

    Search(const Formula &source, const Clause &indicators, unsigned holes, Budget &b, bool require_core)
        : f(source), budget(b), gates(holes), order(inputs(f, indicators, budget, require_core)) {
        if (order.empty()) throw Limit{};
        load(solver, f, budget);
        for (int x : order) solver.freeze(x);
    }

    std::map<std::u16string, mpz_class> cache;
    uint64_t bytes = 0, hits = 0;

    mpz_class cofactor() {
        budget.charge(f.clauses.size() + prefix.size());
        Simplified u;
        {
            auto pinned = f;
            for (int l : prefix) pinned.clauses.push_back({l});
            u = simplify(pinned, budget);
        }
        if (u.unsatisfiable) return 0;
        if (u.free < gates) throw Limit{};
        u.free -= gates;
        return recurse(std::move(u), 0);
    }

    mpz_class recurse(Simplified u, unsigned depth) {
        if (depth > 56) throw Limit{};
        if (u.unsatisfiable) return 0;
        if (u.formula.n > 225 && depth % 2 == 0) force(u, budget);
        if (u.unsatisfiable) return 0;
        if (!u.formula.n) return mpz_class(1) << u.free;

        std::u16string key;
        if (u.formula.n >= 20 && u.formula.n <= 3000) key = cofactors::key(u.formula, budget, 4);
        if (!key.empty()) {
            auto it = cache.find(key);
            if (it != cache.end()) {
                ++hits;
                return it->second << u.free;
            }
        }
        std::optional<mpz_class> z;
        // A bank of identical bit lanes can retain a large clause
        // width while admitting a compact diagram. Try contraction
        // before splitting any of its data variables.
        if (u.formula.n >= 180 && u.formula.n <= 1024) {
            try {
                z = budget.limited(4000000,
                                   [&](Budget &b) { return elimination::diagram::count(u.formula, b); });
            } catch (const OutOfBudget &) {
                if (!budget.remaining()) throw;
            }
        }
        if (!z && (u.formula.n <= 330 || depth > 25)) {
            std::string info;
            z = budget.limited(9000000, [&](Budget &b) {
                return elimination::count(u.formula.n, u.formula.clauses, b, info);
            });
        }
        if (!z) {
            if (!budget.remaining()) throw OutOfBudget{};
            std::vector<unsigned> score(u.formula.n + 1);
            uint64_t frame = 4096 + 8 * score.size() + 96 * u.formula.clauses.size() + 4ULL * key.size();
            for (const auto &r : u.formula.clauses) {
                frame += 12 * r.size();
                budget.charge(1 + r.size());
                for (int l : r) score[var_of(l)] += 1 + 256 / r.size();
            }
            if ((live += frame) > (64u << 20)) throw Limit{};
            int x = int(std::max_element(score.begin(), score.end()) - score.begin());
            if (!x) throw Limit{};
            z = 0;
            for (int l : {x, -x}) {
                u.formula.clauses.push_back({l});
                *z += recurse(simplify(u.formula, budget), depth + 1);
                u.formula.clauses.pop_back();
            }
            live -= frame;
        } else
            ++leaves;
        size_t cost = 160 + 4ULL * key.size() + u.formula.n / 8;
        if (!key.empty() && bytes + cost < 80000000) {
            bytes += cost;
            cache.emplace(std::move(key), *z);
        }
        return *z << u.free;
    }

    mpz_class visit() {
        if (++nodes > 5000000) throw Limit{};
        const bool last = prefix.size() == order.size();
        if (last || prefix.size() >= 5) {
            budget.charge(prefix.size() + 1);
            for (int l : prefix) solver.assume(l);
            if (check(solver, budget) == 20) return 0;
        }
        if (last) return cofactor();
        return split();
    }

    mpz_class split() {
        // Both children cover disjoint sets even after an unknown SAT
        // response. No cofactor total is used when counting was interrupted.
        int x = order[prefix.size()];
        prefix.push_back(-x);
        auto result = visit();
        prefix.back() = x;
        result += visit();
        prefix.pop_back();
        return result;
    }
};
} // namespace backbone

inline std::optional<mpz_class> count_backbone(const circuit::Formula &f, const circuit::Clause &indicators,
                                               unsigned gates, circuit::Budget &budget, std::string &detail,
                                               bool require_core = false) {
    detail.clear();
    if (!circuit::within_limits(f.n, f.clauses) || f.n > 20000 || f.clauses.size() > 100000 ||
        indicators.empty() || indicators.size() > 1024 || gates > f.n)
        return {};
    try {
        backbone::Search search(f, indicators, gates, budget, require_core);
        auto result = search.visit();
        detail = "backbone nodes=" + std::to_string(search.nodes) +
                 " leaves=" + std::to_string(search.leaves) + " hits=" + std::to_string(search.hits);
        return result;
    } catch (const circuit::OutOfBudget &) {
        detail = "backbone work limit";
        return {};
    } catch (const std::bad_alloc &) {
        detail = "out of memory";
        return {};
    } catch (const backbone::Limit &) {
        detail = "backbone state limit";
        return {};
    }
}
} // namespace GanakInt::control
