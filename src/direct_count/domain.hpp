// SPDX-License-Identifier: MIT
#pragma once
#include <array>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <vector>
#include <unordered_set>

namespace GanakInt::root::projected_csp {
struct Edge {
    unsigned char v;
    std::array<unsigned char,8> forbid{};
};

struct Search {
    using Masks = std::array<unsigned char,256>;
    int n = 0;
    Masks initial{};
    std::array<std::vector<Edge>,256> adj;
    std::vector<std::pair<int,int>> show;
    std::vector<int> order;
    uint64_t nodes = 0, conflicts = 0;
    std::unordered_set<uint64_t> seen;

    // A branch copies one byte per domain. An assignment can enqueue a
    // vertex only once, on the transition to a singleton.
    bool propagate(Masks &d, int u) {
        unsigned char pending[256];
        int end = 0;
        pending[end++] = u;
        while (end) {
            u = pending[--end];
            int value = std::countr_zero(unsigned(d[u]));
            for (auto &e : adj[u]) {
                unsigned next = d[e.v] & ~e.forbid[value];
                if (next == d[e.v]) continue;
                if (!next) return false;
                d[e.v] = next;
                if (!(next & (next - 1))) pending[end++] = e.v;
            }
        }
        return true;
    }
    bool visit(const Masks &d, uint64_t limit) {
        if (++nodes > limit) return false;
        int u = -1, best = 9;
        for (int i : order) {
            int k = std::popcount(unsigned(d[i]));
            if (k > 1 && k < best) {
                best = k;
                u = i;
                if (k == 2) break;
            }
        }
        if (u == -1) {
            uint64_t code = 0;
            for (auto [v,b] : show)
                code = code * 2 + ((std::countr_zero(unsigned(d[v])) >> b) & 1);
            seen.insert(code);
            return seen.size() <= 4000000;
        }
        for (unsigned m = d[u]; m; m &= m-1) {
            Masks child = d;
            child[u] = m & -m;
            if (!propagate(child,u)) ++conflicts;
            else if (!visit(child, limit)) return false;
        }
        return true;
    }
    bool run(uint64_t limit, bool reverse) {
        for (int i = 0; i < n; ++i) {
            if (!initial[i] || (std::has_single_bit(initial[i]) && !propagate(initial,i)))
                return true;
            order.push_back(i);
        }
        if (reverse) std::reverse(order.begin(),order.end());
        std::stable_sort(order.begin(), order.end(), [&](int a,int b) {
            return adj[a].size() > adj[b].size();
        });
        return visit(initial,limit);
    }
};
}
