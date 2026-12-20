// SPDX-License-Identifier: MIT
// Recover equations without eliminating variables. The conjunction of the
// equations and residual has exactly the original satisfying assignments,
// including guard variables. This also preserves every projection.
#pragma once

#include "affine_forms.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <map>
#include <span>

namespace GanakInt::circuit::affine_recovery {

struct Result {
    std::vector<Form> equations;
    Clauses residual;
    unsigned hulls = 0, shortened = 0;
    bool inconsistent = false;
};

namespace detail {
constexpr unsigned max_width = 16;

// Bit j of a forbidden point is set iff the literal on scope[j] is
// negative. A proper affine subspace contains at most half the cube, so
// enumeration visits at most twice as many points as distinct clauses.
inline void extract(const Clause &scope, std::vector<unsigned> &points,
                    const std::vector<unsigned> &occurrences, unsigned &dependent,
                    Result &out, Budget &budget) {
    const unsigned width = unsigned(scope.size());
    const unsigned limit = 1u << width;
    if (points.size() < limit / 2)
        return;
    if (points.size() == limit) {
        out.inconsistent = true;
        return;
    }
    const auto parity = [](unsigned x) { return bool(std::popcount(x) & 1); };
    const bool first = parity(points.front());
    budget.charge(points.size());
    if (points.size() == limit / 2 &&
        std::all_of(points.begin(), points.end(), [&](unsigned x) { return parity(x) == first; })) {
        out.equations.push_back({scope, !first});
        points.clear();
        return;
    }

    // Span all differences of allowed points from an allowed origin.
    // Echelon reduction R is linear with that span as kernel. Each
    // nonpivot coordinate of R(x) = R(origin) gives one equation, which
    // need not involve the entire scope.
    // Prefer frequently occurring variables as independent coordinates.
    // In particular, avoid keeping a private gate output in a side clause
    // when its inputs already determine it.
    std::array<unsigned, max_width> order{};
    budget.charge(width * width);
    for (unsigned j = 0; j < width; ++j) {
        unsigned i = j;
        while (i && occurrences[scope[order[i - 1]]] < occurrences[scope[j]]) {
            order[i] = order[i - 1];
            --i;
        }
        order[i] = j;
    }
    std::array<unsigned, max_width> rows{};
    const auto reduce = [&](unsigned x) {
        for (unsigned j = 0; j < width; ++j) {
            const unsigned i = order[j];
            if (x & (1u << i))
                x ^= rows[i];
        }
        return x;
    };
    unsigned origin = limit, rank = 0;
    auto forbidden = points.begin();
    budget.charge((limit + width) * width);
    for (unsigned x = 0; x < limit; ++x) {
        if (forbidden != points.end() && *forbidden == x) {
            ++forbidden;
            continue;
        }
        if (origin == limit)
            origin = x;
        if (const unsigned row = reduce(x ^ origin)) {
            unsigned j = 0;
            while (!(row & (1u << order[j])))
                ++j;
            rows[order[j]] = row;
            if (++rank == width)
                return;
        }
    }

    ++out.hulls;
    budget.charge(width * (2 * width + 1 + points.size()));
    const unsigned rhs = reduce(origin);
    std::array<unsigned, max_width> columns{};
    for (unsigned j = 0; j < width; ++j)
        columns[j] = reduce(1u << j);
    for (unsigned i = 0; i < width; ++i) {
        if (rows[i])
            continue;
        dependent |= 1u << i;
        auto &eq = out.equations.emplace_back();
        eq.constant = rhs & (1u << i);
        for (unsigned j = 0; j < width; ++j)
            if (columns[j] & (1u << i))
                eq.vars.push_back(scope[j]);
    }
    // A nonlinear relation can omit points *inside* its affine hull.
    // Only the omissions outside it are implied by these equations.
    std::erase_if(points, [&](unsigned x) { return reduce(x) != rhs; });
}

inline void tables(unsigned n, const Clauses &clauses, Result &out, Budget &budget) {
    budget.charge(n + 1);
    std::vector<unsigned> occurrences(n + 1);
    std::map<Clause, std::vector<unsigned>> groups;
    for (const Clause &cl : clauses) {
        budget.charge(1 + cl.size());
        for (int l : cl)
            ++occurrences[var_of(l)];
        if (cl.size() > max_width) {
            out.residual.push_back(cl);
            continue;
        }
        if (cl.empty()) {
            out.inconsistent = true;
            return;
        }
        budget.charge(cl.size() * std::bit_width(cl.size()) + std::bit_width(groups.size()));
        Clause scope = cl;
        std::sort(scope.begin(), scope.end(), [](int a, int b) { return var_of(a) < var_of(b); });
        // Simplified input is square-free. Normalize repeated literals
        // defensively so a duplicate cannot introduce a fictitious bit.
        unsigned width = 0, point = 0;
        bool tautology = false;
        for (int l : scope) {
            if (width && scope[width - 1] == var_of(l)) {
                if (bool(point & (1u << (width - 1))) != (l < 0))
                    tautology = true;
                continue;
            }
            point |= unsigned(l < 0) << width;
            scope[width++] = var_of(l);
        }
        if (tautology)
            continue;
        scope.resize(width);
        groups[std::move(scope)].push_back(point);
    }
    for (auto &[scope, points] : groups) {
        budget.charge(points.size() * (std::bit_width(points.size()) + scope.size()));
        std::sort(points.begin(), points.end());
        points.erase(std::unique(points.begin(), points.end()), points.end());
        unsigned dependent = 0;
        extract(scope, points, occurrences, dependent, out, budget);
        if (out.inconsistent)
            return;
        // On the hull the pivot coordinates uniquely determine the
        // nonpivots. Each interior hole therefore needs only its pivots.
        for (unsigned point : points) {
            auto &cl = out.residual.emplace_back();
            cl.reserve(scope.size());
            for (size_t j = 0; j < scope.size(); ++j)
                if (!(dependent & (1u << j)))
                    cl.push_back(point & (1u << j) ? -scope[j] : scope[j]);
        }
    }
}

// Candidate C | a or C | a | b. Zero padding is unambiguous for DIMACS.
// Compare complete signed cores, even if the guard varies on every row.
constexpr size_t guard_width = 10;
constexpr size_t max_tails = 32;
struct Candidate {
    std::array<int, guard_width - 1> core{};
    unsigned row;
    int a, b;
};

// Under !C the tails must all hold. Propagate units and binary
// implications only. Every tail can force at most one new literal.
inline bool conflict(std::span<const Candidate> group, int assumption = 0) {
    std::array<int, max_tails + 1> trail;
    unsigned size = 0;
    auto enqueue = [&](int l) {
        for (unsigned i = 0; i < size; ++i) {
            if (trail[i] == l)
                return true;
            if (trail[i] == -l)
                return false;
        }
        trail[size++] = l;
        return true;
    };
    if (assumption)
        enqueue(assumption);
    for (const auto &p : group)
        if (!p.b && !enqueue(p.a))
            return true;
    for (unsigned i = 0; i < size; ++i)
        for (const auto &p : group)
            if (p.b && ((p.a == -trail[i] && !enqueue(p.b)) ||
                        (p.b == -trail[i] && !enqueue(p.a))))
                return true;
    return false;
}

inline unsigned shorten(Clauses &clauses, Budget &budget) {
    constexpr size_t max_candidates = 262144;
    if (clauses.size() < 2 || clauses.size() > 32768)
        return 0;
    budget.charge(clauses.size());
    size_t count = 0;
    for (const auto &cl : clauses) {
        const auto k = cl.size();
        if (k >= 3 && k <= guard_width)
            count += k + (k > 3 ? k * (k - 1) / 2 : 0);
    }
    if (!count || count > max_candidates)
        return 0;

    budget.charge(count * (guard_width + std::bit_width(count)));
    std::vector<Candidate> parts;
    parts.reserve(count);
    for (unsigned row = 0; row < clauses.size(); ++row) {
        const auto &cl = clauses[row];
        const size_t k = cl.size();
        if (k < 3 || k > guard_width)
            continue;
        auto record = [&](size_t i, size_t j) {
            Candidate &p = parts.emplace_back();
            p.row = row;
            p.a = cl[i];
            p.b = j == i ? 0 : cl[j];
            size_t d = 0;
            for (size_t h = 0; h < k; ++h)
                if (h != i && h != j)
                    p.core[d++] = cl[h];
        };
        for (size_t i = 0; i < k; ++i) {
            record(i, i);
            if (k > 3)
                for (size_t j = i + 1; j < k; ++j)
                    record(i, j);
        }
    }
    std::sort(parts.begin(), parts.end(), [](const Candidate &a, const Candidate &b) {
        return a.core == b.core ? a.row < b.row : a.core < b.core;
    });

    unsigned cuts = 0;
    // Give binary-only probes a separate allowance so they cannot
    // displace cheap unit proofs on later cores.
    size_t unit_work = 8000000, binary_work = 2000000;
    for (size_t i = 0, end; i < parts.size(); i = end) {
        end = i + 1;
        const auto &core = parts[i].core;
        while (end < parts.size() && parts[end].core == core)
            ++end;
        const size_t n = end - i;
        if (n < 2 || n > max_tails)
            continue;
        const std::span<const Candidate> group(parts.data() + i, n);
        const bool units = std::any_of(group.begin(), group.end(), [](const auto &p) { return !p.b; });
        if (!units && n < 4)
            continue;
        // A purely binary guard may need both branches of a failed
        // literal proof. Limit these probes along with unit propagation.
        const size_t cost = 4 * (n + 1) * (n + 1) * (units ? 1 : 2 * n);
        size_t &left = units ? unit_work : binary_work;
        if (cost > left)
            continue;
        left -= cost;
        budget.charge(cost);
        bool proved = units && conflict(group);
        if (!units)
            for (const auto &p : group)
                if (conflict(group, p.a) && conflict(group, -p.a)) {
                    proved = true;
                    break;
                }
        if (!proved)
            continue;
        // Every proof refers to the original clauses stored in parts.
        // Overlapping replacements are sound: each chosen core implies
        // its source clause and follows from the entire original CNF.
        auto last = std::find(core.begin(), core.end(), 0);
        const size_t width = size_t(last - core.begin());
        for (const auto &p : group) {
            auto &cl = clauses[p.row];
            if (width < cl.size()) {
                cl.assign(core.begin(), last);
                ++cuts;
            }
        }
    }
    return cuts;
}
} // namespace detail

// Formula uses signed DIMACS literals over the checked domain 1..n.
inline Result recover(const Formula &formula, Budget &budget) {
    Result out;
    detail::tables(formula.n, formula.clauses, out, budget);
    if (!out.inconsistent && (out.shortened = detail::shorten(out.residual, budget))) {
        Clauses reduced;
        reduced.swap(out.residual);
        detail::tables(formula.n, reduced, out, budget);
    }
    return out;
}

} // namespace GanakInt::circuit::affine_recovery
