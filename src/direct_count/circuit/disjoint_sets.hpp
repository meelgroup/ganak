// SPDX-License-Identifier: MIT
#pragma once

#include <numeric>
#include <vector>

namespace GanakInt::circuit {

template <class T>
T find_root(std::vector<T> &parent, T x) {
    while (parent[x] != x)
        x = parent[x] = parent[parent[x]];
    return x;
}

class DisjointSets {
    std::vector<unsigned> parent;

public:
    explicit DisjointSets(size_t size) : parent(size) {
        std::iota(parent.begin(), parent.end(), 0u);
    }
    unsigned find(unsigned x) { return find_root(parent, x); }
    void join(unsigned a, unsigned b) { parent[find(a)] = find(b); }
};

} // namespace GanakInt::circuit
