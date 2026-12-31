// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <numeric>
#include <map>
#include <tuple>

namespace GanakInt::project_horn {
using namespace circuit;

// For SAT order only. The literal colors never prove equalities. Replacing
// every occurrence with the same signed bijection preserves all extensions.
struct Ordered {
    Clauses rows;
    Projection visible;
    Clause original;
};

struct RuleOrder {
    int n;
    const Clauses &source;
    const Projection &shown;
    Budget &budget;

    int slot(int l) const { return (l > 0 ? l : n - l) - 1; }

    Clause rank(const Clauses &keys) const {
        Clause order(keys.size()), ids(keys.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            budget.charge();
            return keys[a] < keys[b];
        });
        int id = 0, prev = -1;
        for (int i : order) {
            if (prev < 0 || keys[i] != keys[prev]) ++id;
            ids[i] = id;
            prev = i;
        }
        return ids;
    }

    // One round colors clauses by their multisets of literal colors and
    // literals by the previous colors of both signs and the multiset of
    // incident clause colors. A renaming or flip transports every color
    // to the corresponding signed vertex by induction.
    Clause refine(Clause colors) const {
        for (;;) {
            budget.charge(2 * n + source.size());
            Clauses keys(source.size());
            for (size_t i = 0; i < source.size(); ++i) {
                budget.charge(2 * source[i].size());
                for (int l : source[i]) keys[i].push_back(colors[slot(l)]);
                std::sort(keys[i].begin(), keys[i].end());
            }
            auto group = rank(keys);
            keys.clear();
            keys.resize(2 * n);
            for (int i = 0; i < 2 * n; ++i)
                keys[i] = {colors[i], colors[(i+n) % (2*n)]};
            for (size_t i = 0; i < source.size(); ++i)
                for (int l : source[i]) keys[slot(l)].push_back(group[i]);
            for (auto &key : keys) std::sort(key.begin()+2, key.end());
            auto next = rank(keys);
            if (colors == next) return colors;
            colors.swap(next);
        }
    }

    using Pair = std::pair<int, int>;
    Pair key(const Clause &colors, int v) const {
        return std::minmax(colors[slot(v)], colors[slot(-v)]);
    }
    Ordered apply(const Clause &colors) const {
        budget.charge(4*n + source.size());
        Ordered out{source, Projection(n+1), Clause(n+1)};
        Clause forward(n+1);
        std::iota(out.original.begin(), out.original.end(), 0);
        std::stable_sort(out.original.begin()+1, out.original.end(), [&](int a, int b) {
            return key(colors,a) < key(colors,b);
        });
        for (int i = 1; i <= n; ++i) {
            int v = out.original[i];
            int sign = colors[slot(v)] <= colors[slot(-v)] ? 1 : -1;
            out.original[i] *= sign;
            forward[v] = sign*i;
            out.visible[i] = shown[v];
        }
        for (Clause &row : out.rows) {
            budget.charge(row.size());
            for (int &l : row) l = l > 0 ? forward[l] : -forward[-l];
            std::sort(row.begin(), row.end());
        }
        std::sort(out.rows.begin(), out.rows.end());
        return out;
    }

    Ordered run() const {
        Clause initial(2*n);
        for (int v = 1; v <= n; ++v)
            initial[slot(v)] = initial[slot(-v)] = shown[v] ? 1 : 2;
        auto colors = refine(std::move(initial));
        std::map<Pair, Clause> groups;
        for (int v = 1; v <= n; ++v) groups[key(colors,v)].push_back(v);
        // Try both ways to split a single tied pair. This bounds refinement
        // to three runs. Residual ties can affect search work only.
        for (const auto &[pair, group] : groups) {
            if (group.size() != 2) continue;
            auto split = [&](int v) {
                auto copy = colors;
                copy[slot(v)] = copy[slot(-v)] = 2*n+1;
                return apply(refine(std::move(copy)));
            };
            auto a = split(group[0]), b = split(group[1]);
            if (std::tie(a.rows,a.visible) < std::tie(b.rows,b.visible)) return a;
            return b;
        }
        return apply(colors);
    }
};
} // namespace GanakInt::project_horn
