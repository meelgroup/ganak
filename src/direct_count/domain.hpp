// SPDX-License-Identifier: MIT
#pragma once
#include "circuit/formula.hpp"
#include <array>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <vector>
#include <unordered_set>

namespace GanakInt::root::projected_csp {
inline constexpr uint64_t trial_limit = 100'000'000;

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

    uint64_t used = 0;
    uint64_t retry = 0;
    const char *reason = "image limit";
    // A branch copies one byte per domain. An assignment can enqueue a
    // vertex only once, on the transition to a singleton.
    bool propagate(Masks &d, int u, circuit::Budget &budget) {
        unsigned char pending[256];
        int end = 0;
        pending[end++] = u;
        while (end) {
            u = pending[--end];
            budget.charge(1 + adj[u].size());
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
    // Estimate DFS progress once, after a prefix of actual search. At
    // each choice give its children equal shares of the parent's interval.
    // The left endpoint of the current path is the share already closed.
    // A skewed tree can make this estimate wrong. Use it only to decline
    // a long retry, never to prune branches or return partial counts.
    struct Step { unsigned char done, choices; };
    std::array<Step,256> path{};
    static constexpr uint64_t sample = 32'768;
    uint64_t sample_work = 0;
    int sample_depth = 0;
    bool unlikely_to_fit(uint64_t limit) const {
        int depth = sample_depth;
        constexpr uint64_t scale = 1u << 30;
        uint64_t progress = 0;
        while (depth) {
            const auto [done, choices] = path[--depth];
            progress = (done * scale + progress) / choices;
        }
        // Allow an eightfold overestimate for expensive first witnesses.
        // Multiply after dividing to avoid overflow at large work limits.
        const uint64_t expected = (limit / scale) * progress
                                + (limit % scale) * progress / scale;
        return sample_work / 8 > expected;
    }

    // A false return means stop searching, never a proof of UNSAT.
    bool visit(const Masks &d, circuit::Budget &budget, int depth = 0) {
        ++nodes;
        if (nodes == sample) {
            // The path freezes here. A cheap trial only records its prefix,
            // so even its last work unit remains available to the search.
            sample_depth = depth;
            sample_work = budget.used();
            const uint64_t limit = budget.used() + budget.remaining();
            if (limit > trial_limit) {
                // A long fallback can also run without a preliminary trial.
                budget.charge(depth);
                if (unlikely_to_fit(limit)) {
                    reason = "path estimate";
                    return false;
                }
            }
        }
        budget.charge(n);
        int u = -1, best = 9;
        for (int i : order) {
            int k = std::popcount(unsigned(d[i]));
            if (k > 1 && k < best) {
                best = k;
                u = i;
                if (k == 2) break;
            }
        }
        // Once all visible domains are fixed, any witness below
        // this node has the same image. Never enumerate its siblings.
        uint64_t code = 0;
        bool fixed = true;
        for (auto [v,b] : show) {
            budget.charge();
            if (!std::has_single_bit(d[v])) {
                fixed = false;
                break;
            }
            code = code * 2 + ((std::countr_zero(unsigned(d[v])) >> b) & 1);
        }
        if (u == -1) {
            seen.insert(code);
            return seen.size() <= 4'000'000;
        }
        if (fixed && seen.contains(code)) return true;
        unsigned char done = 0;
        for (unsigned m = d[u]; m; m &= m-1) {
            if (nodes < sample) path[depth] = {done++, static_cast<unsigned char>(best)};
            budget.charge(n);
            Masks child;
            std::copy_n(d.begin(), n, child.begin());
            child[u] = m & -m;
            if (!propagate(child,u,budget)) ++conflicts;
            else if (!visit(child,budget,depth + 1)) return false;
            if (fixed && seen.contains(code)) return true;
            if (show.size() < 64 && seen.size() == (uint64_t{1} << show.size())) return true;
        }
        return true;
    }

    bool run(uint64_t limit, bool reverse, uint64_t reserve = 0) {
        circuit::Budget budget(limit);
        try {
            for (int i = 0; i < n; ++i) {
                if (!initial[i] || (std::has_single_bit(initial[i]) && !propagate(initial,i,budget))) {
                    used = budget.used();
                    return true;
                }
                order.push_back(i);
            }
            if (reverse) std::reverse(order.begin(),order.end());
            std::stable_sort(order.begin(), order.end(), [&](int a,int b) {
                return adj[a].size() > adj[b].size();
            });
            bool ok = visit(initial,budget);
            used = budget.used();
            return ok;
        } catch (const circuit::OutOfBudget &) {
            used = budget.used();
            reason = "work limit";
            retry = reserve;
            if (nodes >= sample && retry > trial_limit) {
                // Charge the forecast to the retry, after the trial has
                // exhausted its allowance. No partial images escape.
                retry -= sample_depth;
                used += sample_depth;
                if (unlikely_to_fit(retry)) {
                    reason = "work limit, retry skipped by path estimate";
                    retry = 0;
                }
            }
            return false;
        }
    }
};
}
