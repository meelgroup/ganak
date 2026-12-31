// SPDX-License-Identifier: MIT
// This standalone test needs the private BDD, estimator and sweep in one
// translation unit. It links only GMP, keeping those types out of the API.
#include <iostream>
#include <random>
#include "direct_count/polarity/count.cpp"

using namespace GanakInt::polarity;

namespace {

u32 random_function(Bdd &bdd, std::mt19937 &rng, u32 n) {
    u32 root = 1;
    const u32 rows = rng() % 6;
    for (u32 j = 0; j < rows; ++j) {
        u32 row = 0;
        const u32 terms = 1 + rng() % 5;
        for (u32 i = 0; i < terms; ++i) {
            const u32 v = rng() % n;
            row = bdd.disj(row, bdd.literal(v, rng() & 1));
        }
        root = bdd.conj(root, row);
    }
    // A false function stops the production counter before forecasting.
    return root ? root : 1;
}

u32 brute(const Bdd &bdd, const std::vector<u32> &roots, u32 n) {
    u32 count = 0;
    for (u32 mask = 0; mask < (1u << n); ++mask) {
        bool ok = true;
        for (u32 node : roots) {
            while (node >= 2) {
                const auto &test = bdd.nodes[node];
                node = (mask >> test.var) & 1 ? test.hi : test.lo;
            }
            if (!node) {
                ok = false;
                break;
            }
        }
        if (ok) ++count;
    }
    return count;
}

// Repeating a parity root gives a deliberately loose product bound.
// Its first few levels fit. A prefix of the root list already suffices
// to rule out the proposed bound, regardless of the remaining factors.
bool wide_prefix(Bdd &bdd) {
    constexpr u32 n = 32;
    u32 root = 1;
    for (u32 j = n; j--;) root = bdd.choose(j, root, bdd.neg(root));
    std::vector<u32> roots(40, root);
    SweepBound bound(n, bdd.nodes.size());
    u64 peak = 0;
    for (u32 r : roots) {
        const u64 next = bound.include(bdd, r);
        if (next < peak) return false;
        peak = next;
    }
    Stats stats;
    stats.visible = n;
    const PolynomialJoin::Forecast plan{0, 100'000'000, 0};
    const auto selected = choose_sweep(bdd, roots, stats, 1'000'000'000, plan, nullptr);
    const u64 per_root = n + bdd.nodes.size();
    return !selected && !bound.estimate().second && stats.work > 0 &&
           stats.work < roots.size() * per_root && stats.work % per_root == 0;
}

} // namespace

int main() {
    constexpr u32 seed = 233, cases = 1000;
    std::mt19937 rng(seed);
    u64 built = 0;
    Bdd bdd(built, UINT64_MAX);
    u64 actual = 0, predicted = 0;
    for (u32 t = 0; t < cases; ++t) {
        const u32 n = 1 + rng() % 12, k = 1 + rng() % 8;
        std::vector<u32> roots;
        for (u32 j = 0; j < k; ++j) {
            if (j && rng() % 5 == 0) roots.push_back(roots[rng() % j]);
            else roots.push_back(random_function(bdd, rng, n));
        }
        std::vector<u32> first, last;
        variable_ranges(bdd, roots, built, UINT64_MAX, first, last);
        SweepBound bound(n, bdd.nodes.size());
        for (u32 root : roots) bound.include(bdd, root);
        const auto [work, fits] = bound.estimate();
        Stats stats;
        auto got = Sweep(bdd, roots, bound.first, bound.last, n, stats.work, UINT64_MAX, stats).run();
        if (!fits || stats.slices || first != bound.first || last != bound.last ||
            got != brute(bdd, roots, n) || stats.work > work) {
            std::cerr << "failure at seed " << seed << " case " << t << '\n';
            return 1;
        }
        actual += stats.work;
        predicted += work;
    }
    if (!wide_prefix(bdd)) {
        std::cerr << "failed to stop at a wide prefix\n";
        return 1;
    }
    std::cout << cases << " random BDD tuples matched exhaustive enumeration, variable ranges and "
              << "per-instance work bounds. Seed " << seed << ". Total work " << actual
              << ", total bound " << predicted << ".\n";
}
