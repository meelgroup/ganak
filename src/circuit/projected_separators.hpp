// SPDX-License-Identifier: MIT
#pragma once

#include "disjoint_sets.hpp"
#include "formula.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <map>
#include <set>

namespace GanakInt::circuit::projected_cuts {

constexpr unsigned max_cuts = 4;
constexpr unsigned max_block = 18;
constexpr unsigned max_variables = 8192;

// Removing at most four clauses must leave small variable-disjoint blocks.
// Each DSU tree remembers the row labels of its joining edges. If a merge
// would create an oversized component, any valid deletion must hit one of
// the two trees or that merge. Branch on this short certificate, widest
// clauses first. Exhausting the trial bound is always a decline.
struct Partition {
    const Clauses &rows;
    Budget &budget;
    unsigned n, width;
    DisjointSets groups{0};
    std::vector<unsigned> cuts{};
    unsigned trials = 0;

    bool split() {
        if (trials++ >= 96)
            return false;
        budget.charge(n + 1);
        groups = DisjointSets(n + 1);
        std::vector<std::vector<unsigned>> tree(n + 1);
        for (unsigned i = 0; i < rows.size(); ++i) {
            if (std::find(cuts.begin(), cuts.end(), i) != cuts.end())
                continue;
            const auto &c = rows[i];
            budget.charge(c.size() + 1);
            unsigned x = groups.find(var_of(c.front()));
            for (int l : c) {
                unsigned y = groups.find(var_of(l));
                if (x == y)
                    continue;
                if (tree[x].size() > tree[y].size())
                    std::swap(x, y);
                budget.charge(tree[x].size() + 1);
                tree[y].insert(tree[y].end(), tree[x].begin(), tree[x].end());
                tree[y].push_back(i);
                if (tree[y].size() >= width) {
                    if (cuts.size() == max_cuts)
                        return false;
                    auto &choices = tree[y];
                    std::sort(choices.rbegin(), choices.rend());
                    choices.erase(std::unique(choices.begin(), choices.end()), choices.end());
                    for (unsigned j : choices) {
                        cuts.push_back(j);
                        if (split())
                            return true;
                        cuts.pop_back();
                    }
                    return false;
                }
                groups.join(x, y);
                x = y;
            }
        }
        return true;
    }
};

// A family is a bitset indexed by the masks of cut clauses simultaneously
// satisfied by one hidden assignment. An achievable superset dominates any
// subset because further blocks only add hits. Incomparable masks must be
// kept separate: OR-ing them can invent an impossible witness.
using Family = uint16_t;
struct Families {
    std::array<Family, 1 << max_cuts> subsets{}, supersets{};
    constexpr Families() {
        for (unsigned i = 0; i < subsets.size(); ++i)
            for (unsigned j = 0; j < subsets.size(); ++j)
                if ((i | j) == j) {
                    subsets[j] |= 1u << i;
                    supersets[i] |= 1u << j;
                }
    }
    Family add(Family f, unsigned mask) const {
        return f & supersets[mask] ? f : Family((f & ~subsets[mask]) | (1u << mask));
    }
    Family join(Family a, Family b) const {
        Family out = 0;
        for (unsigned i = a; i; i &= i - 1)
            for (unsigned j = b; j; j &= j - 1)
                out = add(out, std::countr_zero(i) | std::countr_zero(j));
        return out;
    }
};
inline constexpr Families families;

// A sparse residual may need many cuts overall but only a few at once.
// Sweep one variable at a time, keeping a slot from the first literal of
// each clause to the last. Input rows are normalized (one literal per
// variable), nonempty and deduplicated.
inline std::optional<mpz_class> frontier(unsigned n, const Clauses &rows, const Projection &visible,
                                         Budget &budget, std::string &detail) {
    if (rows.size() > max_cuts * n)
        return {};
    budget.charge(rows.size());
    size_t literals = 0;
    for (const auto &row : rows)
        literals += row.size();
    if (literals > max_cuts * n)
        return {};

    struct Edge {
        unsigned row;
        bool positive;
    };
    budget.charge(n + literals);
    std::vector<std::vector<Edge>> incident(n + 1);
    std::vector<unsigned> remaining(rows.size()), slot(rows.size());
    for (unsigned i = 0; i < rows.size(); ++i) {
        remaining[i] = unsigned(rows[i].size());
        for (int l : rows[i]) {
            auto &edges = incident[var_of(l)];
            if (edges.size() == max_cuts)
                return {};
            edges.push_back({i, l > 0});
        }
    }

    // Prefer the fewest new clauses, breaking ties in favour of touching
    // more live ones. Each incidence causes at most one priority update.
    using Key = std::array<unsigned, 3>;
    std::set<Key> pending;
    std::vector<unsigned> unopened(n + 1);
    auto key = [&](unsigned v) {
        return Key{unopened[v], max_cuts - unsigned(incident[v].size()), v};
    };
    for (unsigned v = 1; v <= n; ++v) {
        unopened[v] = unsigned(incident[v].size());
        pending.insert(key(v));
    }

    // Certify the whole order before spending work on any prefix counts.
    // A wide component can otherwise waste the budget for later methods.
    struct Step {
        unsigned v, hit[2], closing;
    };
    std::vector<Step> plan;
    plan.reserve(n);
    unsigned available = (1u << max_cuts) - 1;
    while (!pending.empty()) {
        auto [needed, unused, v] = *pending.begin();
        if (needed > unsigned(std::popcount(available)))
            return {};
        pending.erase(pending.begin());
        budget.charge(1 + incident[v].size());
        auto &step = plan.emplace_back(Step{v, {}, 0});
        for (auto [i, positive] : incident[v]) {
            if (!slot[i]) {
                slot[i] = 1u << std::countr_zero(available);
                available ^= slot[i];
                budget.charge(rows[i].size());
                for (int l : rows[i]) {
                    unsigned w = var_of(l);
                    if (w == v)
                        continue;
                    pending.erase(key(w));
                    --unopened[w];
                    pending.insert(key(w));
                }
            }
            step.hit[positive] |= slot[i];
            if (--remaining[i] == 0)
                step.closing |= slot[i];
        }
        available |= step.closing;
    }

    unsigned seen = 0;
    std::map<Family, mpz_class> states{{1, 1}};
    for (const auto &[v, hit, closing] : plan) {
        // Each visible prefix owns one family of attainable hit masks.
        // Filter for ALL closing clauses before releasing their slots.
        // Hidden branches contribute alternatives to the same family,
        // whereas visible branches contribute separate prefix counts.
        seen += bool(visible[v]);
        std::map<Family, mpz_class> next;
        for (const auto &[a, mass] : states) {
            budget.charge(2 * (1 + seen / 64 + std::popcount(a)));
            Family f = 0;
            for (unsigned value : {0u, 1u}) {
                for (unsigned choices = a; choices; choices &= choices - 1) {
                    unsigned mask = std::countr_zero(choices) | hit[value];
                    if ((mask & closing) == closing)
                        f = families.add(f, mask & ~closing);
                }
                if (visible[v] || value == 1) {
                    if (f)
                        next[f] += mass;
                    f = 0;
                }
            }
        }
        states.swap(next);
        if (states.empty())
            break;
    }
    detail = "projected separators, clause frontier";
    return states[1]; // all slots released, only the empty mask survives
}

struct Fragment {
    unsigned pos = 0, neg = 0;
    void put(int literal, unsigned bit) { (literal > 0 ? pos : neg) |= bit; }
    bool hit(unsigned bits) const { return (pos & bits) || (neg & ~bits); }
};

struct Block {
    unsigned size = 0, hidden = 0;
    std::vector<Fragment> local;
    std::array<Fragment, max_cuts> boundary{};

    std::map<Family, unsigned> histogram(unsigned k, Budget &budget) const {
        std::map<Family, unsigned> hist;
        const unsigned end = 1u << size, step = 1u << hidden;
        budget.charge(uint64_t(end) * (1 + local.size() + k));
        // The low bits are hidden. Count each visible tuple exactly once,
        // grouping it by its entire family, regardless of witness counts.
        for (unsigned prefix = 0; prefix < end; prefix += step) {
            Family f = 0;
            for (unsigned bits = prefix; bits < prefix + step; ++bits) {
                if (!std::all_of(local.begin(), local.end(), [bits](Fragment c) { return c.hit(bits); }))
                    continue;
                unsigned mask = 0;
                for (unsigned j = 0; j < k; ++j)
                    mask |= unsigned(boundary[j].hit(bits)) << j;
                f = families.add(f, mask);
                if (mask + 1 == (1u << k))
                    break;
            }
            if (f)
                ++hist[f];
        }
        return hist;
    }
};

// Input ranges and the visible mask have already been checked by count_projected.
inline std::optional<mpz_class> count(unsigned n, const Clauses &clauses, const Projection &visible,
                                     Budget &budget, std::string &detail, unsigned width = max_block) {
    if (n > max_variables || clauses.size() > 65536 || !width || width > max_block)
        return {};
    budget.charge(n + clauses.size());
    Clauses rows;
    std::vector<int> marks(n + 1);
    for (const auto &c : clauses) {
        budget.charge(1 + c.size());
        Clause row = c;
        if (!normalize_clause(row, marks))
            continue;
        if (row.empty())
            return mpz_class(0);
        rows.push_back(std::move(row));
    }
    std::sort(rows.begin(), rows.end(), [](const Clause &a, const Clause &b) {
        if (a.size() != b.size())
            return a.size() < b.size();
        for (unsigned i = 0; i < a.size(); ++i)
            if (var_of(a[i]) != var_of(b[i]))
                return var_of(a[i]) < var_of(b[i]);
        return a < b;
    });
    rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
    Partition p{rows, budget, n, width};
    for (unsigned i = unsigned(rows.size()); i && rows[i - 1].size() > width; --i) {
        if (p.cuts.size() == max_cuts)
            return frontier(n, rows, visible, budget, detail);
        p.cuts.push_back(i - 1);
    }
    if (!p.split())
        return frontier(n, rows, visible, budget, detail);

    const unsigned k = unsigned(p.cuts.size());
    std::vector<Block> blocks(n + 1);
    std::vector<unsigned> bit(n + 1);
    for (bool marked : {false, true})
        for (unsigned v = 1; v <= n; ++v)
            if (bool(visible[v]) == marked) {
                auto &block = blocks[p.groups.find(v)];
                bit[v] = 1u << block.size++;
                block.hidden += !marked;
            }
    for (unsigned i = 0; i < rows.size(); ++i) {
        const auto &c = rows[i];
        budget.charge(1 + c.size());
        auto it = std::find(p.cuts.begin(), p.cuts.end(), i);
        if (it == p.cuts.end()) {
            auto &row = blocks[p.groups.find(var_of(c.front()))].local.emplace_back();
            for (int l : c)
                row.put(l, bit[var_of(l)]);
        } else {
            for (int l : c)
                blocks[p.groups.find(var_of(l))].boundary[it - p.cuts.begin()].put(l, bit[var_of(l)]);
        }
    }

    // Blocks share no variables. Cartesian products of visible tuples
    // multiply masses, never multiplying by the number of mask choices.
    std::map<Family, mpz_class> states{{1, 1}};
    unsigned seen = 0;
    detail = "projected separators, " + std::to_string(k) + " cut clauses";
    for (const auto &block : blocks) {
        if (!block.size)
            continue;
        auto hist = block.histogram(k, budget);
        if (hist.empty())
            return mpz_class(0);
        seen += block.size - block.hidden;
        std::map<Family, mpz_class> next;
        for (const auto &[a, weight] : states)
            for (const auto &[b, mass] : hist) {
                budget.charge(1 + seen / 64 + std::popcount(a) * std::popcount(b));
                next[families.join(a, b)] += weight * mass;
            }
        states.swap(next);
    }
    return states[Family(1u << ((1u << k) - 1))];
}
} // namespace GanakInt::circuit::projected_cuts
