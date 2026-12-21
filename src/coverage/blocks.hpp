// SPDX-License-Identifier: MIT
#pragma once
#include "core.hpp"

#include "../circuit/disjoint_sets.hpp"
#include <numeric>
#include <set>
namespace GanakInt::coverage::generic {
using circuit::DisjointSets;
namespace truth {
// Bit i denotes assignment base+i. Base is a multiple of 64. Smaller
// supports use just the low 2^k bits, including bit zero when k is zero.
using Word = std::uint64_t;
inline constexpr unsigned inputs_per_word = 6;
inline constexpr Word valid(unsigned k) {
    return k >= inputs_per_word ? ~Word(0) : (Word(1) << (1u << k)) - 1;
}
inline constexpr Word variable(unsigned column, Word base = 0) {
    constexpr Word masks[] = {0xaaaaaaaaaaaaaaaaULL, 0xccccccccccccccccULL, 0xf0f0f0f0f0f0f0f0ULL,
                              0xff00ff00ff00ff00ULL, 0xffff0000ffff0000ULL, 0xffffffff00000000ULL};
    return column < inputs_per_word ? masks[column] : Word(0) - ((base >> column) & 1);
}

// Here the signed literal IDs are dense one-based column numbers.
inline Word clause(const std::vector<int> &terms, Word base) {
    Word sat = 0;
    for (int x : terms) {
        const Word value = variable(std::abs(x) - 1, base);
        sat |= x < 0 ? ~value : value;
    }
    return sat;
}

} // namespace truth
using circuit::Clause;
using circuit::Clauses;
struct CNF {
    unsigned n = 0;
    const Clauses &cls;
};
struct System {
    unsigned rows = 0;
    std::map<Histogram, unsigned> types;
    mpz_class independent = 1;
};
struct Guard {
    int active; // local selector slot or -1 for unconditional CNF clauses
    Clause terms;
};
struct Part {
    std::vector<unsigned> local;
    std::vector<unsigned> rows;
    std::vector<Guard> guards;
};
// Arbitrary local constraints, with implication guards allowing optional
// private witnesses. Enumerate 64 assignments per word. No assumption of
// pair variables, literal signs, uniform block width or row duplication.
inline Histogram enumerate(const Part &p, Budget &budget, uint64_t &cost) {
    unsigned n = p.local.size();
    need(n <= 24, "private width");
    unsigned count = 1u << n;
    uint64_t work = uint64_t(count) * (1 + p.rows.size());
    for (const auto &g : p.guards)
        work += uint64_t(1 + g.terms.size()) * ((count + 63) / 64);
    need(work <= cost, "private work cap");
    cost -= work;
    budget.charge(work);
    Histogram h;
    std::vector<uint64_t> active(p.rows.size());
    for (unsigned base = 0; base < count; base += 64) {
        need(h.size() <= 250000, "support count");
        uint64_t valid = truth::valid(n);
        std::fill(active.begin(), active.end(), valid);
        for (const auto &g : p.guards) {
            const uint64_t sat = truth::clause(g.terms, base);
            if (g.active == -1)
                valid &= sat;
            else
                active[g.active] &= sat;
            if (!valid)
                break;
        }
        if (p.rows.empty()) {
            h[0] += std::popcount(valid);
            continue;
        }
        for (; valid; valid &= valid - 1) {
            uint64_t bit = valid & -valid;
            Mask s = 0;
            for (unsigned j = 0; j < p.rows.size(); j++)
                if (active[j] & bit)
                    s |= Mask(1) << p.rows[j];
            ++h[s];
        }
    }
    return h;
}
struct Layout {
    unsigned rows;
    std::map<unsigned, Part> parts;
};
// A cut proposes clauses to remove when discovering connected components.
// Recheck every clause afterwards. A selected clause may still be local.
// Each crossing row gets one fragment per incident component. Coverage
// uses that disjunction directly. Inclusion-exclusion conditions on its
// failure, a conjunction of negated literals with the same row number.

inline Layout separate(const CNF &cnf, const std::vector<bool> &cut, Budget &budget) {
    DisjointSets part(cnf.n + 1);
    for (size_t j = 0; j < cnf.cls.size(); ++j)
        if (!cut[j]) {
            const auto &c = cnf.cls[j];
            budget.charge(c.size());
            for (int t : c)
                part.join(std::abs(c.front()), std::abs(t));
        }
    std::vector<int> slot(cnf.n + 1);
    Layout layout{};
    for (unsigned v = 1; v <= cnf.n; ++v) {
        auto &p = layout.parts[part.find(v)];
        need(p.local.size() < 18, "cut components");
        p.local.push_back(v);
        slot[v] = p.local.size();
    }
    need(layout.parts.size() >= 2, "uncut");
    for (const auto &c : cnf.cls) {
        budget.charge(c.size());
        unsigned head = part.find(std::abs(c.front()));
        if (std::all_of(c.begin(), c.end(), [&](int t) { return part.find(std::abs(t)) == head; })) {
            auto &local = layout.parts.at(head).guards.emplace_back(Guard{-1, {}});
            for (int t : c)
                local.terms.push_back(t < 0 ? -slot[-t] : slot[t]);
            continue;
        }
        need(layout.rows < 60, "cut rows");
        for (int t : c) {
            auto &p = layout.parts.at(part.find(std::abs(t)));
            const int x = t < 0 ? -slot[-t] : slot[t];
            if (p.rows.empty() || p.rows.back() != layout.rows) {
                p.guards.push_back({int(p.rows.size()), {}});
                p.rows.push_back(layout.rows);
            }
            p.guards.back().terms.push_back(x);
        }
        ++layout.rows;
    }
    need(layout.rows, "no crossing");
    return layout;
}

// A bridge clause requires at least one active selector literal. Every
// selector must occur once there, then only with the opposite sign in
// local clauses containing no other selector. The threshold affects
// detection only. All occurrences are checked after choosing bridges.
inline Layout extract(const CNF &cnf, unsigned threshold, Budget &budget) {
    const int n = cnf.n;

    std::vector<unsigned> counts(2 * n + 1);

    for (auto &c : cnf.cls) {
        budget.charge(1 + c.size());

        for (int t : c) {

            ++counts[n + t];
        }
    }
    std::vector<int> active(n + 1), row(n + 1, -1), slot(n + 1, -1);
    unsigned rows = 0;
    std::vector<bool> bridge;
    DisjointSets part(n + 1);
    for (auto &c : cnf.cls) {
        budget.charge(1 + c.size());
        bool is = std::all_of(c.begin(), c.end(),
                              [&](int t) { return counts[n + t] == 1 && counts[n - t] >= threshold; });
        bridge.push_back(is);
        if (is) {
            for (int t : c) {
                unsigned x = std::abs(t);
                need(row[x] == -1, "ambiguous selector");
                active[x] = t;
                row[x] = int(rows);
            }
            ++rows;
        } else {
            for (int t : c)
                part.join(std::abs(c.front()), std::abs(t));
        }
    }
    need(rows >= 1 && rows <= 126, "coverage row limit");
    std::map<unsigned, Part> groups;
    for (int x = 1; x <= n; x++) {
        auto &g = groups[part.find(x)];
        if (active[x]) {
            need(std::find(g.rows.begin(), g.rows.end(), row[x]) == g.rows.end(),
                 "shared-row selectors within one component");
            slot[x] = g.rows.size();
            g.rows.push_back(row[x]);
        } else {
            slot[x] = g.local.size() + 1;
            g.local.push_back(x);
        }
    }
    for (size_t j = 0; j < cnf.cls.size(); j++)
        if (!bridge[j]) {
            auto &c = cnf.cls[j];
            budget.charge(1 + c.size());
            auto &g = groups.at(part.find(std::abs(c.front())));
            Guard guard{-1, {}};
            for (int t : c) {
                unsigned x = std::abs(t);
                if (!active[x])
                    guard.terms.push_back(t < 0 ? -slot[x] : slot[x]);
                else {
                    need(active[x] == -t && guard.active == -1, "nonlocal selector dependency");
                    guard.active = slot[x];
                }
            }
            g.guards.push_back(std::move(guard));
        }
    return {rows, std::move(groups)};
}
inline System decode(const Layout &layout, Budget &budget) {
    need(layout.rows <= 128, "coverage row limit");
    System system;
    system.rows = layout.rows;
    uint64_t remaining = 250000000;
    for (auto &[_, group] : layout.parts) {
        auto h = enumerate(group, budget, remaining);
        if (group.rows.empty())
            system.independent *= as_mpz(h[0]);
        else if (h.empty())
            system.independent = 0;
        else
            ++system.types[std::move(h)];
    }
    return system;
}
} // namespace GanakInt::coverage::generic
