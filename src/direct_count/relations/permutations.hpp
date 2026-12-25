// SPDX-License-Identifier: MIT
#pragma once

#include "problem.hpp"

#include <compare>
#include <map>
#include <string>

namespace GanakInt::relations::detail {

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
inline mpz_class count_permutations(unsigned q, const Rules& rules, Work& w) {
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

} // namespace GanakInt::relations::detail
