// SPDX-License-Identifier: MIT
#pragma once

#include "permutations.hpp"

#include <map>
#include <utility>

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

using Polynomial = std::map<Rules, mpz_class>;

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
            total += weight * count_permutations(p.q, rules, w);
        return total;
    }
};

} // namespace GanakInt::relations::detail
