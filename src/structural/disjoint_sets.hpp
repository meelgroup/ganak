// SPDX-License-Identifier: MIT
#pragma once
#include <algorithm>
#include <vector>

namespace Structural {

// Unsigned connectivity only. Signed literal equivalences require parity.
class DisjointSets {
    // Negative entries store negated component sizes for representatives.
    std::vector<int> parent;

public:
    explicit DisjointSets(unsigned count) : parent(count, -1) {}
    int root(int v) {
        while (parent[v] >= 0) {
            if (parent[parent[v]] >= 0) parent[v] = parent[parent[v]];
            v = parent[v];
        }
        return v;
    }
    int size(int v) { return -parent[root(v)]; }
    void join(int u, int v) {
        u = root(u);
        v = root(v);
        if (u == v) return;
        if (parent[u] > parent[v]) std::swap(u, v);
        parent[u] += parent[v];
        parent[v] = u;
    }
    // A linear row can contain a constant term with index zero.
    template <class Row> void join_variables(const Row& row) {
        int first = 0;
        for (int v : row)
            if (v) {
                if (first)
                    join(first, v);
                else
                    first = v;
            }
    }
};

} // namespace Structural
