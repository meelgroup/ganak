// SPDX-License-Identifier: MIT
#pragma once

#include "count.hpp"
#include "../relations/anchor.hpp"

namespace GanakInt::labels::anchor {
namespace rel = GanakInt::relations::detail;

// A q-clique turns q nonempty sets into q different singleton slots.
// Reuse the relation engine's residual component factorization. For a
// chain of eligible sets, count the resulting slot permutations backwards.
// A singleton restriction becomes a deadline. Process labels q..1, so a
// slot whose deadline has arrived remains available until it is chosen.
// Slots with identical incidence in the other rules are interchangeable
// once available, even when their original deadlines were different.
inline mpz_class price(unsigned q, const rel::Rules &rules, rel::Work &work) {
    rel::Rules active;
    rel::List deadline(q, q);
    mpz_class fixed = 1;
    for (auto r : rules) {
        work.pay(q);
        unsigned k = std::popcount(r.eligible);
        if (!k) return 0;
        if (std::has_single_bit(r.slots)) {
            auto &d = deadline[std::countr_zero(r.slots)];
            d = std::min(d, k);
        } else if (r.slots == rel::full(q) || k == q) {
            fixed *= rel::mass(r, std::popcount(r.slots & r.eligible));
        } else
            active.push_back(r);
    }
    if (active.empty()) {
        std::sort(deadline.begin(), deadline.end());
        for (unsigned i = 0; i < q; ++i) {
            if (deadline[i] <= i) return 0;
            fixed *= deadline[i] - i;
        }
        return fixed;
    }
    // Compute each slot's history-free class and release time.
    using State = std::string;
    std::map<State, unsigned> groups;
    rel::List classes(q);
    std::vector<rel::Mask> slots;
    for (unsigned j = 0; j < q; ++j) {
        State key;
        work.pay(1 + active.size());
        for (auto r : active) key.push_back((r.slots >> j) & 1);
        auto [it, added] = groups.emplace(key, groups.size());
        if (added) slots.push_back(0);
        classes[j] = it->second;
        slots[classes[j]] |= rel::bit(j);
    }
    std::map<State, mpz_class> states{{State(groups.size(), 0), fixed}};
    for (unsigned k = q; k; --k) {
        std::map<State, mpz_class> next;
        for (const auto &[state, value] : states) {
            work.pay(q + active.size() * (q + slots.size()));
            State open = state;
            for (unsigned j = 0; j < q; ++j)
                if (deadline[j] == k) ++open[classes[j]];
            // Before placing k, the remaining k names are exactly the
            // eligible set of every rule with prefix length k. A slot not
            // yet released is guaranteed to be among those k names.
            mpz_class mass = value;
            for (auto r : active)
                if (unsigned(std::popcount(r.eligible)) == k) {
                    unsigned hits = 0;
                    for (unsigned j = 0; j < slots.size(); ++j)
                        if (slots[j] & r.slots) hits += state[j];
                    for (unsigned j = 0; j < q; ++j)
                        if (deadline[j] <= k && (r.slots & rel::bit(j))) ++hits;
                    mass *= rel::mass(r, hits);
                }
            if (!mass) continue;
            for (unsigned j = 0; j < slots.size(); ++j)
                if (open[j]) {
                    work.pay(1 + slots.size());
                    State dst = open;
                    --dst[j];
                    next[dst] += mass * unsigned(open[j]);
                    // Cap both live layers, including the worst-case GMP payload.
                    rel::require(next.size() * (256 + rules.size() * 8) <= 48000000);
                }
        }
        states.swap(next);
        if (states.empty()) return 0;
    }
    return states.begin()->second;
}

inline std::optional<mpz_class> run(const Problem &p, circuit::Budget &budget, std::string &detail) {
    if (p.q < 2 || p.q > 64 || p.neighbors.size() < p.q || p.neighbors.size() > 256) return {};
    try {
        rel::Work w{budget, 16000000};
        unsigned n = p.neighbors.size();
        w.pay(n * (n + p.q));
        rel::require(p.eligible.size() == n && p.tight.size() == n);
        rel::Problem r(n, p.q, false);
        for (unsigned u = 0; u < n; ++u) {
            rel::require(p.neighbors[u].size() < n && p.eligible[u].size() == p.q && p.tight[u] <= 1);
            for (unsigned j = 0; j < p.q; ++j) {
                rel::require(p.eligible[u][j] <= 1);
                if (p.eligible[u][j]) r.eligible[u] |= rel::bit(j);
            }
            for (unsigned v : p.neighbors[u]) {
                rel::require(v < n && v != u && !r.edges[u][v]);
                r.edges[u][v] = true;
            }
        }
        for (unsigned u = 0; u < n; ++u)
            for (unsigned v : p.neighbors[u]) rel::require(r.edges[v][u]);
        r.adj = p.neighbors;
        auto masks = r.eligible;
        std::sort(masks.begin(), masks.end());
        for (unsigned i = 1; i < n; ++i) rel::require(!(masks[i - 1] & ~masks[i]));

        rel::Anchors a(r, w);
        rel::require(a.chosen.size() == p.q);
        for (unsigned i = 0; i < n; ++i)
            if (p.tight[i]) a.single[i] = true;
        rel::Search::Domains domains(n, rel::full(p.q));
        for (unsigned j = 0; j < p.q; ++j) domains[a.chosen[j]] = rel::bit(j);
        auto terms = rel::Search{r, a, w}.solve(std::move(domains));
        mpz_class result = 0;
        for (const auto &[rules, weight] : terms) result += weight * price(p.q, rules, w);
        detail = "label deadlines terms=" + std::to_string(terms.size());
        return result;
    } catch (const rel::Miss &) {
        return {};
    }
}
} // namespace GanakInt::labels::anchor
