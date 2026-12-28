// SPDX-License-Identifier: MIT
#pragma once
#include "core.hpp"

#include "../circuit/disjoint_sets.hpp"
#include <cstdlib>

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
using Cut = std::vector<bool>;

// Shared signed incidence for one encoding. Build each distinct selector
// proposal once, in strict-to-relaxed order. The threshold is a heuristic;
// the layout builder below checks every occurrence before counting.
struct CNF {
    unsigned n;
    const Clauses &cls;
    size_t longest = 0;
    std::vector<Cut> selectors;
    std::vector<int> polarity;
    std::vector<unsigned> binary_root;

    CNF(unsigned variables, const Clauses &rows, Budget &budget)
        : n(variables), cls(rows), polarity(n + 1) {
        std::vector<int> first(n + 1);
        std::vector<unsigned> occurrences(2 * n + 1);
        DisjointSets sets(n + 1);
        unsigned pairs = 0, longer = 0;
        for (const auto &row : cls) {
            budget.charge(1 + row.size());
            need(!row.empty(), "empty clause");
            longest = std::max(longest, row.size());
            for (int lit : row) {
                need(lit && lit >= -int(n) && lit <= int(n), "invalid literal");
                ++occurrences[int(n) + lit];
                int &hint = first[std::abs(lit)];
                if (!hint)
                    hint = lit;
                if (row.size() == 2)
                    polarity[std::abs(lit)] += lit < 0 ? 1 : -1;
            }
            if (row.size() == 2) {
                ++pairs;
                sets.join(std::abs(row[0]), std::abs(row[1]));
            } else if (row.size() > 2)
                ++longer;
        }
        // Conditional requests require distinct binary components. When
        // exclusions tie, the first signed occurrence breaks the tie.
        if (pairs && longer >= 2) {
            budget.charge(n);
            binary_root.resize(n + 1);
            for (unsigned v = 1; v <= n; ++v) {
                binary_root[v] = sets.find(v);
                if (!polarity[v])
                    polarity[v] = first[v];
            }
        }

        Cut strict, relaxed;
        strict.reserve(cls.size());
        relaxed.reserve(cls.size());
        unsigned strong = 0, total = 0;
        for (const auto &row : cls) {
            budget.charge(1 + row.size());
            unsigned strength = 2;
            for (int lit : row) {
                if (occurrences[int(n) + lit] != 1) {
                    strength = 0;
                    break;
                }
                strength = std::min(strength, occurrences[int(n) - lit]);
            }
            strict.push_back(strength == 2);
            relaxed.push_back(strength >= 1);
            strong += strength == 2;
            total += strength >= 1;
        }
        if (strong && strong <= max_selector_rows)
            selectors.push_back(std::move(strict));
        if (total > strong && total <= max_selector_rows)
            selectors.push_back(std::move(relaxed));
    }
};
enum class RowKind { Selector, Fragment };
struct System {
    RowKind kind = RowKind::Selector;
    unsigned rows = 0;
    std::map<Histogram, unsigned> types;
    mpz_class independent = 1;
};
struct Guard {
    int active; // local selector slot or -1 for unconditional CNF clauses
    Clause terms;
};
struct Part {
    unsigned variables = 0;
    std::vector<unsigned> rows;
    std::vector<Guard> guards;
    uint64_t visible_private = 0, visible_rows = 0;
};
// Arbitrary local constraints, with implication guards allowing optional
// private witnesses. Enumerate 64 assignments per word. No assumption of
// pair variables, literal signs, uniform block width or row duplication.
inline Histogram enumerate(const Part &p, Budget &budget, uint64_t &cost) {
    unsigned n = p.variables;
    need(n <= max_private_variables, "private width");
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
    explicit Layout(RowKind k) : kind(k) {}
    RowKind kind;
    unsigned rows = 0;
    std::map<unsigned, Part> parts;
    unsigned blocks = 0, connected = 0;
    bool wide = false;
};

// Both kinds of cut use the same components, local numbering and private
// clauses. A selector is an optional Boolean choice with implication guards.
// A fixed fragment is already determined by the local assignment.
inline Layout separate(const CNF &cnf, const Cut &cut, RowKind kind, Budget &budget,
                       const circuit::Projection *visible = nullptr) {
    const bool optional = kind == RowKind::Selector;
    Layout layout(kind);
    DisjointSets sets(cnf.n + 1);
    // Signed one-based row of a selector, or zero for a private variable.
    std::vector<int> selector(cnf.n + 1), slot(cnf.n + 1);
    for (size_t j = 0; j < cnf.cls.size(); ++j) {
        const auto &c = cnf.cls[j];
        budget.charge(c.size());
        if (!cut[j]) {
            for (int lit : c)
                sets.join(std::abs(c.front()), std::abs(lit));
        } else if (optional) {
            need(layout.rows < max_selector_rows, "selector row limit");
            const int row = int(++layout.rows);
            for (int lit : c) {
                int &id = selector[std::abs(lit)];
                need(!id, "ambiguous selector");
                id = lit < 0 ? -row : row;
            }
        }
    }
    for (unsigned v = 1; v <= cnf.n; ++v) {
        auto &part = layout.parts[sets.find(v)];
        if (selector[v]) {
            unsigned row = std::abs(selector[v]) - 1;
            need(std::find(part.rows.begin(), part.rows.end(), row) == part.rows.end(),
                 "shared-row selectors within one component");
            slot[v] = int(part.rows.size());
            part.rows.push_back(row);
            if (visible && (*visible)[v]) {
                need(row < 64, "visible selector width");
                part.visible_rows |= uint64_t(1) << row;
            }
        } else {
            slot[v] = int(++part.variables);
            if (visible && (*visible)[v]) {
                need(part.variables <= 64, "visible private width");
                part.visible_private |= uint64_t(1) << (part.variables - 1);
            }
            need(optional || part.variables <= max_cut_variables, "cut components");
            layout.wide |= part.variables > max_private_variables;
        }
    }

    auto local = [&](int lit) { return lit < 0 ? -slot[-lit] : slot[lit]; };
    for (size_t j = 0; j < cnf.cls.size(); ++j) {
        if (optional && cut[j])
            continue;
        const auto &c = cnf.cls[j];
        budget.charge(1 + c.size());
        unsigned head = sets.find(std::abs(c.front()));
        // A proposed separator may still lie entirely in one component.
        auto crosses = [&](int lit) { return sets.find(std::abs(lit)) != head; };
        if (cut[j] && std::any_of(c.begin(), c.end(), crosses)) {
            need(layout.rows < max_fragment_rows, "cut rows");
            for (int lit : c) {
                auto &part = layout.parts.at(sets.find(std::abs(lit)));
                if (part.rows.empty() || part.rows.back() != layout.rows) {
                    part.guards.push_back({int(part.rows.size()), {}});
                    part.rows.push_back(layout.rows);
                }
                part.guards.back().terms.push_back(local(lit));
            }
            ++layout.rows;
            continue;
        }
        auto &guard = layout.parts.at(head).guards.emplace_back(Guard{-1, {}});
        for (int lit : c) {
            unsigned v = std::abs(lit);
            if (!selector[v])
                guard.terms.push_back(local(lit));
            else {
                need((selector[v] < 0) != (lit < 0) && guard.active < 0, "nonlocal selector dependency");
                guard.active = slot[v];
            }
        }
    }
    for (const auto &[id, part] : layout.parts)
        if (!part.rows.empty()) {
            ++layout.blocks;
            layout.connected += part.variables >= 2;
        }
    return layout;
}
} // namespace GanakInt::coverage::generic
