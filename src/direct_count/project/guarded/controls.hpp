// SPDX-License-Identifier: MIT
#pragma once

#include "domain.hpp"

namespace GanakInt::guarded::detail {
// With no projection to identify the selector words, use operands of
// repeated short XOR comparisons as candidate controls. This heuristic
// only proposes a partition. Counting still requires proof of a schedule
// and of unique extension for every other variable.
inline void guess_controls(Formula &f, Metrics &m) {
    using Inputs = std::pair<int,int>;
    std::vector<Inputs> inputs(f.n+1);
    std::vector<bool> parity;
    parity.reserve(f.rows.size());
    for (const auto &cl : f.rows) {
        m.charge(m.proof, cl.size()+1);
        parity.push_back(parity_definition(f.rows, cl));
        if (!parity.back()) continue;
        for (int i = 0; i < 3; ++i) {
            int a = abs(cl[(i+1)%3]), b = abs(cl[(i+2)%3]);
            Inputs args = std::minmax(a,b);
            auto &known = inputs[abs(cl[i])];
            if (!known.first) known = args;
            else if (known != args) known = {-1,-1};
        }
    }
    Row uses(f.n+1);
    size_t index = 0;
    for (const auto &cl : f.rows) {
        m.charge(m.proof, cl.size()+1);
        if (parity[index++] || cl.size() < 2 || cl.size() > 6) continue;
        auto inspect = [&](int head) {
            m.charge(m.proof, cl.size());
            for (int x : cl) if (x != head) {
                if (inputs[abs(x)].first <= 0) return;
                if (head && cl.size() < 4 && !f.rows.contains({std::min(-head,-x), std::max(-head,-x)})) return;
            }
            for (int x : cl) if (x != head) {
                auto [a,b] = inputs[abs(x)];
                ++uses[a];
                ++uses[b];
            }
        };
        // A hard comparison uses only XORs. An implication can use a
        // single other literal even without a defined disjunction.
        if (cl.size() <= 5) inspect(0);
        if (cl.size() >= 3)
            for (int head : cl) if (inputs[abs(head)].first <= 0) inspect(head);
    }
    // Dense selector comparisons have high incidence. Discard sparse
    // arithmetic patterns with accidentally similar XORs.
    int threshold = std::max(2, (*std::max_element(uses.begin(), uses.end()) - 1) / 2);
    unsigned count = 0;
    for (int v = 1; v <= f.n; ++v) {
        f.shown[v] = uses[v] >= threshold;
        count += f.shown[v];
    }
    require(count > 0 && count <= 192, "no-control-words");
}
} // namespace GanakInt::guarded::detail
