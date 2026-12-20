// SPDX-License-Identifier: MIT
#pragma once

#include "problem.hpp"

#include <map>
#include <tuple>

namespace GanakInt::relations::detail {

// In a clique of q rows, q disjoint nonempty subsets of q labels must
// all be singletons. This is a local capacity proof, so the cliques need
// not form a disjoint cover or even cover all the rows.
struct Anchors {
    List chosen;
    std::vector<bool> single;

    Anchors(const Problem& p, Work& w) : single(p.m, p.exact) {
        List order(p.m);
        std::iota(order.begin(), order.end(), 0u);
        auto rank = [&](unsigned a, unsigned b) {
            return p.adj[a].size() > p.adj[b].size();
        };
        std::stable_sort(order.begin(), order.end(), rank);
        for (auto v : order) {
            if (single[v] && !chosen.empty()) continue;
            if (p.adj[v].size()+1 < p.q) continue;
            List clique{v};
            w.pay(1 + p.m*p.q);
            for (auto u : order) {
                if (std::all_of(clique.begin(), clique.end(), [&](auto x) { return p.edges[u][x]; }))
                    clique.push_back(u);
                if (clique.size() == p.q) break;
            }
            if (clique.size() != p.q) continue;
            for (auto u : clique) single[u] = true;
            if (chosen.empty()) chosen = std::move(clique);
        }
    }
};

// The graph search uses abstract label slots. A fixed subset must hit
// the eligible labels after the slots are named. For an isolated row,
// count every subset of its surviving slots with at least one such hit.
enum class Mode : uint8_t { Fixed, Subset, Singleton };
struct Rule {
    Mask slots, eligible;
    Mode mode;
    auto operator<=>(const Rule&) const = default;
};
using Rules = std::vector<Rule>;
using Polynomial = std::map<Rules, mpz_class>;

inline mpz_class mass(const Rule& rule, int hits) {
    if (!hits) return 0;
    if (rule.mode == Mode::Fixed) return 1;
    if (rule.mode == Mode::Singleton) return hits;
    int d = std::popcount(rule.slots);
    mpz_class result = mpz_class(1) << d;
    result -= mpz_class(1) << (d-hits);
    return result;
}

// Sum over bijections from labels to slots. As each label is placed,
// slots still unused are interchangeable exactly when they occur in
// the same outstanding rules. Multiply by their remaining multiplicity.
// A completed rule can be priced and forgotten, merging more classes.
inline mpz_class assign(unsigned q, const Rules& rules, Work& w) {
    mpz_class factor = 1;
    Rules active;
    List order(q), uses(q);
    std::iota(order.begin(), order.end(), 0u);
    for (auto r : rules) {
        if (r.eligible == full(q) || r.slots == full(q)) {
            factor *= mass(r, std::popcount(r.slots & r.eligible));
        } else {
            active.push_back(r);
            for (unsigned j = 0; j < q; ++j) uses[j] += bool(r.eligible & bit(j));
        }
    }
    if (active.empty()) {
        for (unsigned j = 2; j <= q; ++j) factor *= j;
        return factor;
    }
    std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) { return uses[a] > uses[b]; });
    const unsigned nr = active.size();
    List last(nr);
    for (unsigned i = 0; i < nr; ++i) for (unsigned k = 0; k < q; ++k)
        if (active[i].eligible & bit(order[k])) last[i] = k;

    // First nr entries are hit counts. Remaining q entries store unused
    // slot counts at a canonical representative of each class.
    using State = std::string;
    State initial(nr + q, 0);
    for (unsigned j = 0; j < q; ++j) initial[nr+j] = 1;
    std::map<State, mpz_class> states{{initial, 1}};
    for (unsigned k = 0; k < q; ++k) {
        w.pay((nr+q)*q);
        std::map<State, unsigned> classes;
        List rep(q);
        for (unsigned j = 0; j < q; ++j) {
            State key;
            for (unsigned i = 0; i < nr; ++i)
                if (last[i] > k) key.push_back(bool(active[i].slots & bit(j)));
            rep[j] = classes.emplace(key, j).first->second;
        }
        std::map<State, mpz_class> next;
        for (const auto& [state, weight] : states) {
            w.pay(q);
            for (unsigned j = 0; j < q; ++j) if (state[nr+j]) {
                w.pay(nr + q);
                State dst = state;
                mpz_class mult = int(dst[nr+j]--);
                for (unsigned i = 0; i < nr; ++i) if (last[i] >= k) {
                    const auto& r = active[i];
                    if ((r.eligible & bit(order[k])) && (r.slots & bit(j))) ++dst[i];
                    if (last[i] == k) {
                        mult *= mass(r, dst[i]);
                        dst[i] = 0;
                        if (!mult) break;
                    }
                }
                if (!mult) continue;
                for (unsigned u = 0; u < q; ++u) if (rep[u] != u) {
                    dst[nr+rep[u]] += dst[nr+u];
                    dst[nr+u] = 0;
                }
                next[dst] += weight*mult;
                require(next.size() <= 50000);
            }
        }
        states.swap(next);
        if (states.empty()) return 0;
    }
    require(states.size() == 1);
    return factor * states.begin()->second;
}

struct Search {
    const Problem& p;
    const Anchors& anchor;
    Work& w;
    using Domains = std::vector<Mask>;

    void combine(Polynomial& out, const Rules& left, const Rules& right, const mpz_class& weight) {
        w.pay(1 + left.size() + right.size());
        Rules both = left;
        both.insert(both.end(), right.begin(), right.end());
        std::sort(both.begin(), both.end());
        out[both] += weight;
        require(out.size() <= 4096);
    }

    Polynomial solve(Domains d) {
        w.pay(p.m);
        Rules rules;
        mpz_class factor = 1;
        List units;
        for (unsigned i = 0; i < p.m; ++i) if (std::has_single_bit(d[i])) units.push_back(i);
        while (!units.empty()) {
            auto u = units.back();
            units.pop_back();
            auto slot = d[u];
            d[u] = 0;
            if (p.eligible[u] != full(p.q)) rules.push_back({slot, p.eligible[u], Mode::Fixed});
            w.pay(p.adj[u].size());
            for (auto v : p.adj[u]) if (d[v] & slot) {
                if (!(d[v] &= ~slot)) return {};
                if (std::has_single_bit(d[v])) units.push_back(v);
            }
        }
        std::vector<bool> seen(p.m);
        Lists parts;
        for (unsigned i = 0; i < p.m; ++i) if (d[i] && !seen[i]) {
            List part{i};
            seen[i] = true;
            for (size_t j = 0; j < part.size(); ++j) {
                auto u = part[j];
                w.pay(1 + p.adj[u].size());
                for (auto v : p.adj[u]) if (!seen[v] && (d[u] & d[v])) {
                    seen[v] = true;
                    part.push_back(v);
                }
            }
            if (part.size() > 1) { parts.push_back(std::move(part)); continue; }
            Rule r{d[i], p.eligible[i], anchor.single[i] ? Mode::Singleton : Mode::Subset};
            if (r.eligible == full(p.q)) factor *= mass(r, std::popcount(r.slots));
            else rules.push_back(r);
        }
        Polynomial result{{rules, factor}};
        for (const auto& part : parts) {
            Domains here(p.m);
            unsigned pivot = part.front();
            auto rank = [&](unsigned v) {
                auto width = std::popcount(d[v]);
                return std::pair{anchor.single[v] ? width : (1 << std::min(width, 20))-1,
                                 -int(p.adj[v].size())};
            };
            for (auto v : part) {
                here[v] = d[v];
                if (rank(v) < rank(pivot)) pivot = v;
            }
            Mask slots = here[pivot];
            here[pivot] = 0;
            Polynomial local;
            require(anchor.single[pivot] || std::popcount(slots) <= 16);
            for (Mask t = slots; t; t = anchor.single[pivot] ? t&(t-1) : (t-1)&slots) {
                w.pay(1 + p.m + p.adj[pivot].size());
                Mask selected = anchor.single[pivot] ? t&-t : t;
                Domains next = here;
                bool ok = true;
                for (auto v : p.adj[pivot]) if (next[v] && !(next[v] &= ~selected)) { ok = false; break; }
                if (!ok) continue;
                Rules fixed;
                if (p.eligible[pivot] != full(p.q)) fixed.push_back({selected, p.eligible[pivot], Mode::Fixed});
                for (const auto& [term, weight] : solve(std::move(next)))
                    combine(local, fixed, term, weight);
            }
            if (local.empty()) return {};
            Polynomial product;
            for (const auto& [a, u] : result) for (const auto& [b, v] : local)
                combine(product, a, b, u*v);
            result.swap(product);
        }
        return result;
    }

    mpz_class run() {
        require(anchor.chosen.size() == p.q);
        for (auto v : p.requires_singleton) require(anchor.single[v]);
        Domains d(p.m, full(p.q));
        for (unsigned i = 0; i < p.q; ++i) d[anchor.chosen[i]] = bit(i);
        mpz_class total = 0;
        for (const auto& [rules, weight] : solve(std::move(d)))
            total += weight*assign(p.q, rules, w);
        return total;
    }
};

} // namespace GanakInt::relations::detail
