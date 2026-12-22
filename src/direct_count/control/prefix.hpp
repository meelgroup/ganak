// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/binary_clauses.hpp"
#include "../circuit/simplify.hpp"
#include "backbone.hpp"
#include "enumerate.hpp"
#include "../elimination/dense.hpp"
#include <cadical.hpp>
#include <map>
#include <set>

namespace GanakInt::control::prefix {
using namespace circuit;

// Reuse the occurrence index for each SAT model. Only decisions are
// blocked. Every other assigned literal follows by unit propagation.
class Trail {
    const Formula &f;
    Budget &b;
    std::vector<std::vector<unsigned>> occ;
    Clause values, trail;
    std::map<Clause, mpz_class> cache;
    uint64_t stored = 0;
    unsigned hits = 0;
    unsigned index(int l) const { return int(f.n) + l; }
    bool push(int l) {
        auto &v = values[var_of(l)];
        if (v) return v == l;
        trail.push_back(v = l);
        return true;
    }

  public:
    Trail(const Formula &formula, Budget &budget) : f(formula), b(budget), occ(2 * f.n + 1), values(f.n + 1) {
        for (unsigned i = 0; i < f.clauses.size(); ++i)
            for (int l : f.clauses[i]) occ[index(l)].push_back(i);
    }
    unsigned reused() const { return hits; }
    void reset() {
        for (int l : trail) values[var_of(l)] = 0;
        trail.clear();
    }
    int value(int l) const { return values[var_of(l)]; }
    bool assume(int l) {
        size_t pos = trail.size();
        if (!push(l)) return false;
        while (pos < trail.size()) {
            int x = trail[pos++];
            for (auto i : occ[index(-x)]) {
                const auto &row = f.clauses[i];
                b.charge(1 + row.size());
                int unit = 0;
                bool skip = false;
                for (int y : row) {
                    if (value(y) == -y) continue;
                    if (value(y) == y || unit) {
                        skip = true;
                        break;
                    }
                    unit = y;
                }
                if (!skip && (!unit || !push(unit))) return false;
            }
        }
        return true;
    }
    std::optional<mpz_class> residual(bool last) {
        Formula g{unsigned(f.n - trail.size()), {}};
        Clause ids(f.n + 1);
        int next = 0;
        b.charge(f.n + f.clauses.size());
        for (const auto &row : f.clauses) {
            b.charge(row.size());
            if (std::any_of(row.begin(), row.end(), [&](int l) { return value(l) == l; })) continue;
            auto &out = g.clauses.emplace_back();
            for (int l : row) {
                if (value(l)) continue;
                auto &x = ids[var_of(l)];
                if (!x) x = ++next;
                out.push_back(l < 0 ? -x : x);
            }
        }
        const unsigned free = g.n - next;
        g.n = next;
        if (!g.n && g.clauses.empty()) return mpz_class(1) << free;
        // Relabel by first occurrence and retain every literal and
        // clause boundary. Free variables are accounted for separately.
        Clause key;
        if (g.n < 1024) {
            for (const auto &row : g.clauses) {
                key.insert(key.end(), row.begin(), row.end());
                key.push_back(0);
            }
            b.charge(key.size() * (1 + std::bit_width(cache.size())));
            auto it = cache.find(key);
            if (it != cache.end()) {
                ++hits;
                return it->second << free;
            }
        }
        auto u = simplify(g, b);
        if (u.unsatisfiable) return {};
        auto z = elimination::count_dense(u.formula, b);
        if (!z && last) {
            z = elimination::diagram::count(u.formula, b);
        }
        if (!z) return {};
        *z <<= u.free;
        auto bytes = 160 + 8ULL * key.size() + (g.n + 8) / 8;
        if (!key.empty() && stored + bytes <= (32u << 20)) {
            stored += bytes;
            cache.emplace(std::move(key), *z);
        }
        return *z << free;
    }
};

// A private XOR output occurs in one complete ternary parity relation
// and otherwise only as a binary guard use. Substitute its truth table
// directly into each use. Keep the removed output as another gate hole.
inline Formula inline_parities(const Formula &input, const Clause &guards, unsigned &holes, Budget &b) {
    std::vector<uint8_t> protected_var(input.n + 1), skip(input.clauses.size());
    std::vector<std::vector<unsigned>> use(input.n + 1);
    for (int x : guards) protected_var[x] = 1;
    for (unsigned i = 0; i < input.clauses.size(); ++i) {
        b.charge(input.clauses[i].size() + 1);
        for (int l : input.clauses[i]) use[var_of(l)].push_back(i);
    }
    Formula f{input.n, {}};
    for (int x = 1; x <= int(input.n); ++x) {
        if (protected_var[x] || use[x].size() < 5) continue;
        int a = 0, c = 0, mask = 0;
        bool valid = true;
        unsigned uses = 0;
        b.charge(1 + 8 * use[x].size());
        for (unsigned i : use[x]) {
            const auto &r = input.clauses[i];
            if (skip[i]) {
                valid = false;
                break;
            }
            if (r.size() == 2 && var_of(r[0]) == x && var_of(r[1]) != x && protected_var[var_of(r[1])]) {
                ++uses;
                continue;
            }
            if (r.size() != 3 || var_of(r[0]) >= var_of(r[1]) || var_of(r[1]) >= var_of(r[2])) {
                valid = false;
                break;
            }
            int u = 0, v = 0, point = 0;
            for (int l : r) {
                if (var_of(l) != x) (u ? v : u) = var_of(l);
                point = 2 * point + (l < 0);
            }
            if (!a) {
                a = u;
                c = v;
            }
            if (a != u || c != v) {
                valid = false;
                break;
            }
            mask |= 1 << point;
        }
        if (!valid || !uses || uses > 2 || (mask != 0x96 && mask != 0x69)) continue;
        ++holes;
        for (unsigned i : use[x]) {
            skip[i] = 1;
            const auto &r = input.clauses[i];
            if (r.size() != 2) continue;
            // 0x96 forbids odd parity, so x = a XOR c.
            const int y = ((mask == 0x96) == (r[0] > 0)) ? c : -c;
            f.clauses.push_back({a, y, r[1]});
            f.clauses.push_back({-a, -y, r[1]});
        }
    }
    for (unsigned i = 0; i < input.clauses.size(); ++i)
        if (!skip[i]) f.clauses.push_back(input.clauses[i]);
    return f;
}

// Only for trusted control expansion of all-visible, unweighted CNF.
// The supplied hole count is the number of substituted compiler gates.
// Exhaustion propagates to the caller. A SAT model certifies existence,
// while only a final UNSAT certifies that the prefix partition is complete.
inline std::optional<mpz_class> count(const Formula &input, const Clause &indicators, unsigned gates,
                                      Budget &b, std::string &detail) {
    detail.clear();
    Clause order = indicators;
    if (order.empty() || order.size() > 1024 || !within_limits(input.n, input.clauses) ||
        input.clauses.size() > 250000 || gates > input.n)
        return {};
    for (int x : order)
        if (x <= 0 || x > int(input.n)) return {};
    for (const auto &row : input.clauses)
        for (int l : row)
            if (!l || l < -int(input.n) || l > int(input.n)) return {};
    b.charge(input.n + input.clauses.size());
    auto f = inline_parities(input, indicators, gates, b);
    CaDiCaL::Solver solver;
    solver.set("quiet", 1);
    std::vector<unsigned> score(f.n + 1);
    for (const auto &row : f.clauses) {
        b.charge(2 * row.size() + 1);
        for (int l : row) {
            solver.add(l);
            score[var_of(l)] += 1 + 256 / row.size();
        }
        solver.add(0);
    }
    unsigned unused = 0;
    for (unsigned i = 1; i <= f.n; ++i) unused += !score[i];
    if (gates > unused) return {};
    for (int x : order) {
        if (!score[x]) return {};
        solver.freeze(x);
    }
    std::stable_sort(order.begin(), order.end(), [&](int a, int c) { return score[a] > score[c]; });
    // A single control literal can decide many guards at once. Rank
    // inputs of verified OR definitions by total guarded activity.
    BinaryClauses binary;
    Clause guard(f.n + 1);
    for (int x : order) guard[x] = x;
    for (const auto &row : f.clauses)
        if (row.size() == 2) binary.emplace(pair_key(row[0], row[1]), 0);
    std::vector<uint64_t> weight(f.n + 1);
    for (const auto &row : f.clauses) {
        if (row.empty() || row.back() > 0 || !guard[-row.back()]) continue;
        Clause inputs;
        std::vector<uint32_t> proof;
        b.charge(row.size());
        if (!prove_and(binary, row, row.back(), inputs, proof)) continue;
        for (int l : inputs) weight[var_of(l)] += score[-row.back()];
    }
    Clause primary;
    for (unsigned i = 1; i <= f.n; ++i)
        if (weight[i]) primary.push_back(i);
    std::stable_sort(primary.begin(), primary.end(), [&](int a, int c) { return weight[a] > weight[c]; });
    if (primary.size() > 2 && primary.size() < order.size()) {
        for (int x : primary) solver.freeze(x);
        order = std::move(primary);
    }
    Trail trail(f, b);
    std::set<Clause> seen;
    Clause units;
    for (const auto &row : f.clauses)
        if (row.size() == 1) units.push_back(row.front());
    size_t blocked = 0;
    mpz_class answer = 0;
    for (;;) {
        b.charge(f.n + 40 * order.size());
        if (!solver.limit("decisions", 1000000) || !solver.limit("conflicts", 100000)) return {};
        auto before = solver.get_statistic_value("ticks");
        int status = solver.solve();
        auto after = solver.get_statistic_value("ticks");
        if (before < 0 || before > after) return {};
        b.charge(after - before);
        detail = "partial prefixes=" + std::to_string(seen.size()) + " blocked=" + std::to_string(blocked) +
                 " cache=" + std::to_string(trail.reused());
        if (status == 20) return answer;
        if (status != 10 || seen.size() >= 250000 || blocked >= 8000000) return {};
        Clause sample;
        for (int x : order) {
            int l = solver.val(x);
            if (l != x && l != -x) return {};
            sample.push_back(l);
        }
        trail.reset();
        for (int l : units)
            if (!trail.assume(l)) return {};
        auto previous = seen.size();
        Clause prefix;
        size_t depth = 0;
        for (unsigned fraction : {1, 2, 3, 4}) {
            while (depth < fraction * order.size() / 4) {
                int l = sample[depth++];
                if (trail.value(l) == l) continue;
                if (!trail.assume(l)) return {};
                prefix.push_back(l);
            }
            // The decision sequence is a deterministic function of earlier
            // decisions. Any previous descendant starts with this prefix.
            auto it = seen.lower_bound(prefix);
            if (it != seen.end() && it->size() >= prefix.size() &&
                std::equal(prefix.begin(), prefix.end(), it->begin()))
                continue;
            auto z = trail.residual(fraction == 4);
            if (!z) continue;
            if (*z <= 0 || !mpz_divisible_2exp_p(z->get_mpz_t(), gates)) return {};
            answer += *z >> gates;
            if (prefix.size() > 8000000 - blocked) return {};
            blocked += prefix.size();
            for (int l : prefix) solver.add(-l);
            solver.add(0);
            if (!seen.insert(std::move(prefix)).second) return {};
            break;
        }
        if (seen.size() == previous) return {};
    }
}

// Retry small projections as complete partitions when individual
// residuals, rather than the number of patterns, were the obstacle.
inline std::optional<mpz_class> extended(const Formula &f, const Clause &indicators, unsigned gates,
                                         Budget &budget, std::string &detail) {
    if (!indicators.empty() && indicators.size() <= 64 && f.n <= 4096) {
        try {
            auto patterns = budget.limited(
                120'000'000, [&](Budget &b) { return control::detail::enumerate(f, indicators, b); });
            if (patterns)
                if (auto z = cofactors::count(f, *patterns, gates, budget, detail)) return z;
        } catch (const OutOfBudget &) {
            if (!budget.remaining()) throw;
        }
    }
    try {
        auto z =
            budget.limited(1'200'000'000, [&](Budget &b) { return count(f, indicators, gates, b, detail); });
        if (z) return z;
    } catch (const OutOfBudget &) {
        if (!budget.remaining()) throw;
    }
    // A dense core of control coordinates may admit fewer assignments
    // than a small prefix of the same coordinates in frequency order.
    return count_backbone(f, indicators, gates, budget, detail, true);
}
} // namespace GanakInt::control::prefix
