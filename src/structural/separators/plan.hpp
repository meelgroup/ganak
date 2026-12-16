// SPDX-License-Identifier: MIT
#pragma once
#include "../api.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <random>
#include <utility>

namespace Structural::separators {
using Mask = __uint128_t;
inline int bits(Mask x) {
    return std::popcount(uint64_t(x)) + std::popcount(uint64_t(x >> 64));
}
inline int first(Mask x) {
    return uint64_t(x) ? std::countr_zero(uint64_t(x)) : 64 + std::countr_zero(uint64_t(x >> 64));
}
struct Decline {};
inline void check(Deadline end) {
    if (std::chrono::steady_clock::now() >= end) throw Decline{};
}
inline constexpr int bucket_count = 8;
inline constexpr int max_width = 22;
inline constexpr int max_fixed = 12;
inline constexpr double max_work = 0x1p39;

struct Clause {
    Mask vars = 0, forbidden = 0;
};

// Search a coarse decomposition. A bucket contains arbitrary clauses.
// Its boundary is the intersection of its variables with all other buckets.
// The cost combines the number of table entries with the multiplication work.
class Buckets {
    static constexpr int bins = bucket_count;
    const std::vector<Clause>& input;
    std::array<Mask, 2*bins> vars{};
    int count[bins][128]{};
    double cost[129];
    std::vector<int> placed;
    std::mt19937 random{0};

    void move(int i, int to) {
        const int from = placed[i];
        placed[i] = to;
        for (Mask m = input[i].vars; m; m &= m-1) {
            const int v = first(m);
            if (from >= 0 && !--count[from][v]) vars[bins + from] ^= Mask(1) << v;
            if (!count[to][v]++) vars[bins + to] |= Mask(1) << v;
        }
    }

    // Heap indices 1..bins-1 are joins, bins..2*bins-1 are buckets.
    // A softened exponential estimates work while allowing early moves.
    double score(double penalty) {
        for (int i = bins-1; i; --i) vars[i] = vars[2*i] | vars[2*i+1];
        Mask out[2*bins]{};
        double sum = 0;
        for (int i = 2; i < 2*bins; ++i) {
            out[i] = out[i/2] | vars[i^1];
            sum += cost[bits(out[i] & vars[i])];
        }
        for (int i = 2; i < bins; ++i) {
            Mask joint = (out[i] & vars[i]) | (vars[2*i] & vars[2*i+1]);
            sum += cost[bits(joint)] * penalty;
        }
        for (int i = bins; i < 2*bins; ++i) sum += cost[bits(vars[i])] * 0.08;
        return sum;
    }
public:
    explicit Buckets(const std::vector<Clause>& cs): input(cs), placed(cs.size(), -1) {
        for (int i = 0; i <= 128; ++i) cost[i] = std::exp2((i-24.) * 0.35);
        for (int i = 0; i < int(input.size()); ++i) move(i, random()%bins);
    }
    std::vector<int> improve(Deadline end, double penalty = 1.0) {
        double s = score(penalty), best = s;
        auto incumbent = placed;
        constexpr int rounds = 120000;
        for (int i = 0; i < rounds; ++i) {
            if (!(i & 1023)) check(end);
            int k = int(random()%input.size()), prev = placed[k], to = random()%bins;
            if (to == prev) continue;
            move(k, to);
            double candidate = score(penalty), t = std::exp2(-3. - 9.*i/rounds)*s;
            if (candidate <= s || random()*0x1p-32 < std::exp((s-candidate)/t)) {
                s = candidate;
                if (s < best - 1e-6) {
                    best = s;
                    incumbent = placed;
                }
            } else move(k, prev);
        }
        for (int i = 0; i < int(input.size()); ++i) move(i, incumbent[i]);
        return placed;
    }
};

struct Node {
    Mask vars, open = 0, joint = 0;
    int left = -1, right = -1;
};

struct Plan {
    std::vector<Node> nodes;
    Mask fixed = 0;
    int width = 0, peak = 0;
    double work = 0;
    size_t storage = 0;

    // Inside each bucket greedily merge pairs having a small union.
    int merge(int a, int b) {
        if (a < 0 || b < 0) return std::max(a,b);
        nodes.push_back({nodes[a].vars | nodes[b].vars, 0, 0, a, b});
        return int(nodes.size()) - 1;
    }
    int pack(std::vector<int> ids, Deadline end) {
        if (ids.empty()) return -1;
        while (ids.size() > 1) {
            check(end);
            int best = 129, x = 0, y = 0;
            for (int i = 0; i < int(ids.size()); ++i)
                for (int j = 0; j < i; ++j) {
                    const int cost = bits(nodes[ids[i]].vars | nodes[ids[j]].vars);
                    if (cost < best) {
                        best = cost;
                        x = i;
                        y = j;
                    }
                }
            ids[y] = merge(ids[x], ids[y]);
            ids[x] = ids.back();
            ids.pop_back();
        }
        return ids[0];
    }
    void expose(int v, Mask outside) {
        auto& p = nodes[v];
        p.open = p.vars & outside;
        p.joint = p.open;
        if (p.left < 0) return;
        auto& a = nodes[p.left];
        auto& b = nodes[p.right];
        expose(p.left, outside | b.vars);
        expose(p.right, outside | a.vars);
        p.joint = a.open | b.open;
    }
    // Slice a few variables to cap the table footprint. Estimate all slices,
    // including work repeated on nodes not meeting the chosen variables.
    double measure(Mask slice) {
        double penalty = 0;
        work = 0;
        width = peak = 0;
        for (const auto& p : nodes) {
            int w = bits(p.open & ~slice), j = bits(p.joint & ~slice);
            width = std::max(width, w);
            peak = std::max(peak, j);
            work += std::ldexp(1., j) + std::ldexp(1., w+2);
            if (w > max_width) penalty += std::ldexp(1., w+16);
        }
        work = std::ldexp(work, bits(slice));
        return work + penalty;
    }

    // During the right recursion its left sibling remains live. The parent
    // table is built alongside both inputs, then permuted after freeing them.
    size_t table_size(int id) const {
        const auto& p = nodes[id];
        int local = bits(p.vars & ~(fixed | p.open));
        size_t bytes = local < 32 ? 4 : local < 64 ? 8 : 16;
        return bytes << bits(p.open & ~fixed);
    }
    size_t memory(int id) const {
        size_t own = table_size(id);
        const auto& p = nodes[id];
        if (p.left < 0) return own;
        size_t l = table_size(p.left);
        return std::max({2*own, memory(p.left), l + memory(p.right), l + table_size(p.right) + own});
    }

    Plan(const std::vector<Clause>& cs, const std::vector<int>& assignment,
         Deadline end = Deadline::max()) {
        std::vector<int> buckets[bucket_count];
        int roots[2*bucket_count];
        nodes.reserve(2*cs.size() - 1);
        for (size_t i = 0; i < cs.size(); ++i) {
            nodes.push_back({cs[i].vars});
            buckets[assignment[i]].push_back(int(i));
        }
        for (int i = 0; i < bucket_count; ++i)
            roots[bucket_count+i] = pack(std::move(buckets[i]), end);
        for (int i = bucket_count-1; i; --i) roots[i] = merge(roots[2*i], roots[2*i+1]);
        expose(roots[1], 0);
        measure(fixed);
        while (width > max_width && bits(fixed) < max_fixed) {
            Mask choices = 0, bestBit = 0;
            for (const auto& p : nodes)
                if (bits(p.open & ~fixed) == width) choices |= p.open & ~fixed;
            double best = 1e100;
            for (; choices; choices &= choices-1) {
                check(end);
                Mask bit = choices & -choices;
                double trial = measure(fixed | bit);
                if (trial < best) {
                    best = trial;
                    bestBit = bit;
                }
            }
            fixed |= bestBit;
            measure(fixed);
        }
        if (width <= max_width) storage = memory(roots[1]);
        if (width > max_width || storage > (size_t(384) << 20)) work = 1e100;
    }
};
} // namespace Structural::separators
