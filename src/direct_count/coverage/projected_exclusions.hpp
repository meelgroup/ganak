// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/bdd.hpp"

#include <algorithm>
#include <bitset>
#include <map>
#include <numeric>
#include <vector>

namespace GanakInt::coverage::projected {
namespace {
using circuit::Budget;
using circuit::Bdd;
using Ref = Bdd::Ref;
using Index = std::vector<unsigned>;
constexpr unsigned width = 96;
using Set = std::bitset<width>;

struct Choice {
    // One fixed valuation of this component's visible variables.
    mpz_class weight;
    std::vector<Set> options;
};
using Table = std::vector<Choice>;

// Among the remaining hidden variables only maximal independent sets
// matter: adding a vertex can only satisfy more positive clauses. Use
// Bron-Kerbosch on the complement, branching on visible variables first.
struct Generator {
    Budget &budget;
    const Index &vars;
    const std::vector<Set> &hits;
    const std::vector<Set> &compatible;
    Table choices;

    void cover(Set candidates, Set excluded, Set support) {
        budget.charge(1 + vars.size());
        if (candidates.none()) {
            if (excluded.none()) choices.back().options.push_back(support);
            return;
        }
        unsigned pivot = 0, best = 0;
        for (unsigned i = 0; i < vars.size(); ++i) {
            if (!candidates[i] && !excluded[i]) continue;
            const unsigned score = 1 + (compatible[i] & candidates).count();
            if (score > best) {
                best = score;
                pivot = i;
            }
        }
        const Set branch = candidates & ~compatible[pivot];
        for (unsigned v = 0; v < vars.size(); ++v) {
            if (!branch[v]) continue;
            cover(candidates & compatible[v], excluded & compatible[v], support | hits[vars[v]]);
            candidates.reset(v);
            excluded.set(v);
        }
    }

    template<class Prices>
    void enumerate(Set remaining, const Index &shown, unsigned i, Set support,
                   mpz_class weight, const Prices &price) {
        budget.charge(8 + vars.size());
        if (i == shown.size()) {
            if (choices.size() >= 8192) throw circuit::OutOfBudget{};
            choices.push_back({std::move(weight), {}});
            cover(remaining, {}, support);
            return;
        }
        const unsigned v = shown[i], x = vars[v];
        const bool available = remaining[v];
        remaining.reset(v);
        enumerate(remaining, shown, i + 1, support, weight * price[x].off, price);
        if (available)
            enumerate(remaining & compatible[v], shown, i + 1, support | hits[x],
                      weight * price[x].on, price);
    }
};

// A clique of k requirements that cannot be met in pairs in any of
// the k components needs one hit from each. Any such clique suffices;
// missing a clique only misses a reduction.
bool prune(std::vector<Table> &blocks, unsigned rows, Budget &budget) {
    const unsigned k = blocks.size();
    if (k > rows || k < 2) return false;
    Set all;
    for (unsigned i = 0; i < rows; ++i) all.set(i);
    std::vector<Set> disjoint(rows, all);
    for (unsigned i = 0; i < rows; ++i) disjoint[i].reset(i);
    for (auto &t : blocks)
        for (auto &choice : t)
            for (auto s : choice.options) {
                budget.charge(rows);
                for (unsigned i = 0; i < rows; ++i)
                    if (s[i]) disjoint[i] &= ~s;
            }
    bool found = false;
    uint32_t mix = 1;
    for (unsigned attempt = 0; attempt < 768; ++attempt) {
        Set clique, next = all;
        while (clique.count() < k && next.count() + clique.count() >= k) {
            budget.charge(rows);
            unsigned best = 0, at = 0;
            for (unsigned i = 0; i < rows; ++i) {
                if (!next[i]) continue;
                // Perturb the greedy priority to find different cliques.
                mix = mix * 1664525u + 1013904223u;
                unsigned score = 1 + (disjoint[i] & next).count() * 256 + (mix >> 21);
                if (score > best) {
                    best = score;
                    at = i;
                }
            }
            clique.set(at);
            next &= disjoint[at];
        }
        if (clique.count() < k) continue;
        found = true;
        for (auto &t : blocks)
            for (auto &choice : t) {
                budget.charge(choice.options.size() + 1);
                std::erase_if(choice.options, [&](Set s) { return (s & clique).none(); });
            }
    }
    return found;
}

// A state is a downward-closed family of row sets that the prefix can
// satisfy simultaneously. Represent its indicator by a reduced BDD, so
// prefixes with identical families have the same key.
class Families {
    Budget &budget;
    Bdd bdd;
    struct Entry { unsigned stamp = 0; Ref result = 0; };
    std::vector<Entry> memo;
    unsigned stamp = 0;

    // For next support S, the prefix must supply G minus S. Force rows
    // whose last supplier has passed into G before this subtraction.
    Ref restrict_rows(Ref root, Set supplied, Set done) {
        if (root <= 1) return root;
        auto &e = memo[root];
        if (e.stamp == stamp) return e.result;
        e.stamp = stamp;
        budget.charge();
        const unsigned i = bdd.level(root);
        if (supplied[i]) return e.result = restrict_rows(bdd.low(root), supplied, done);
        if (done[i]) return e.result = restrict_rows(bdd.high(root), supplied, done);
        Ref lo = restrict_rows(bdd.low(root), supplied, done);
        Ref hi = restrict_rows(bdd.high(root), supplied, done);
        return e.result = bdd.ite(bdd.variable(i), hi, lo);
    }

  public:
    Families(unsigned rows, Budget &b) : budget(b), bdd(rows, 1'600'000, b) {}

    std::optional<mpz_class> count(const std::vector<Table> &blocks, Set live) {
        Ref initial = Bdd::True;
        for (unsigned i = 0; i < bdd.levels(); ++i)
            if (live[i]) initial = bdd.land(initial, bdd.lnot(bdd.variable(i)));
        std::vector<Set> future(blocks.size() + 1);
        for (size_t j = blocks.size(); j; --j) {
            future[j - 1] = future[j];
            for (const auto &choice : blocks[j - 1])
                for (auto s : choice.options) future[j - 1] |= s;
        }
        if ((live & ~future[0]).any()) return mpz_class(0);
        std::map<Ref, mpz_class> states{{initial, 1}}, next;
        for (size_t j = 0; j < blocks.size(); ++j) {
            const Set done = future[j] & ~future[j + 1];
            next.clear();
            for (const auto &[root, weight] : states) {
                if (memo.size() < bdd.size()) memo.resize(bdd.size());
                for (auto &choice : blocks[j]) {
                    budget.charge(1 + choice.options.size());
                    Ref out = Bdd::False;
                    for (auto s : choice.options) {
                        ++stamp;
                        out = bdd.lor(out, restrict_rows(root, s, done));
                    }
                    if (bdd.over() || next.size() >= 100'000) return {};
                    // OR alternative hidden witnesses, add distinct visible
                    // valuations. This prevents projected double counting.
                    if (out) next[out] += weight * choice.weight;
                }
            }
            states.swap(next);
        }
        return states[Bdd::True];
    }
};

template<class Prices>
std::optional<mpz_class> count(const std::vector<Index> &edges, const std::vector<Index> &needs,
                               const std::vector<bool> &shown, const Prices &prices, Budget &budget) {
    const unsigned n = edges.size();
    unsigned rows = needs.size();
    if (rows > width) return {};
    std::vector<Set> hits(n);
    for (unsigned i = 0; i < rows; ++i)
        for (unsigned v : needs[i]) hits[v].set(i);

    std::vector<Table> blocks;
    std::vector<int> index(n, -1);
    size_t terms = 0;
    for (unsigned v = 0; v < n; ++v) {
        if (index[v] != -1) continue;
        Index vars{v};
        index[v] = 0;
        for (size_t i = 0; i < vars.size(); ++i)
            for (unsigned w : edges[vars[i]]) {
                if (index[w] != -1) continue;
                if (vars.size() == width) return {};
                index[w] = int(vars.size());
                vars.push_back(w);
            }
        Set domain;
        Index visible;
        std::vector<Set> compatible(vars.size());
        for (unsigned i = 0; i < vars.size(); ++i) {
            const unsigned u = vars[i];
            if (shown[u]) visible.push_back(i);
            if (shown[u] || hits[u].any()) domain.set(i);
            compatible[i].set();
            compatible[i].reset(i);
            for (unsigned w : edges[u]) compatible[i].reset(index[w]);
        }
        Generator gen{budget, vars, hits, compatible, {}};
        gen.enumerate(domain, visible, 0, {}, 1, prices);
        for (const auto &choice : gen.choices) terms += choice.options.size();
        if (terms > 60'000) return {};
        blocks.push_back(std::move(gen.choices));
    }

    bool tight = prune(blocks, rows, budget);
    Set live;
    for (unsigned i = 0; i < rows; ++i) live.set(i);
    if (tight) {
        // If every support meeting i also meets j, we need only i.
        std::vector<Set> implied(rows, live);
        for (auto &t : blocks) {
            std::erase_if(t, [](const auto &a) { return a.options.empty(); });
            if (t.empty()) return mpz_class(0);
            for (auto &a : t)
                for (auto s : a.options) {
                    budget.charge(rows);
                    for (unsigned i = 0; i < rows; ++i)
                        if (s[i]) implied[i] &= s;
                }
        }
        for (unsigned i = 0; i < rows; ++i)
            if (live[i]) live &= ~implied[i] | Set().set(i);
    }
    if (tight) {
        // Put related requirements near each other in the BDD. Start
        // with a row having few co-suppliers and group its peers with it.
        std::vector<Set> peers(rows);
        for (auto &t : blocks)
            for (auto &a : t)
                for (auto s : a.options) {
                    budget.charge(rows);
                    for (unsigned i = 0; i < rows; ++i)
                        if (s[i]) peers[i] |= s;
                }
        Index order;
        while (live.any()) {
            unsigned next = 0, least = rows + 1;
            for (unsigned i = 0; i < rows; ++i) {
                unsigned degree = (peers[i] & live).count();
                if (live[i] && degree < least) {
                    least = degree;
                    next = i;
                }
            }
            order.push_back(next);
            live.reset(next);
            for (unsigned i = 0; i < rows; ++i)
                if (live[i] && peers[next][i]) {
                    live.reset(i);
                    order.push_back(i);
                }
        }
        rows = order.size();
        for (unsigned i = 0; i < rows; ++i) live.set(i);
        for (auto &t : blocks)
            for (auto &a : t)
                for (auto &s : a.options) {
                    Set renamed;
                    for (unsigned i = 0; i < rows; ++i) renamed[i] = s[order[i]];
                    s = renamed;
                }
    }
    auto scope = [&](const Table &t) {
        Set s;
        for (auto &a : t)
            for (auto &bits : a.options) s |= bits;
        return s.count();
    };
    for (auto &t : blocks)
        for (auto &a : t)
            for (auto &s : a.options) s &= live;

    // A wide block early lets short requirements expire. With a tight
    // clique prefer few visible alternatives, delaying state branching.
    std::stable_sort(blocks.begin(), blocks.end(), [&](const Table &a, const Table &b) {
        if (tight && a.size() != b.size()) return a.size() < b.size();
        return scope(a) > scope(b);
    });
    return Families(rows, budget).count(blocks, live);
}
} // namespace
} // namespace GanakInt::coverage::projected
