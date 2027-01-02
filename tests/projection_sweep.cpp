// SPDX-License-Identifier: MIT
#include "projected_reference.hpp"
#include "src/direct_count/circuit/sweep.hpp"

#include <iostream>

using namespace GanakInt::circuit;
using projected_test::brute;
using projected_test::scramble;

namespace {
unsigned accepted = 0, trials = 0;

void require(bool ok, const char *why) {
    if (!ok) {
        std::cerr << why << " in trial " << trials << '\n';
        std::exit(1);
    }
}

void check(const Clauses &cs, const Projection &visible, bool force = false) {
    ++trials;
    unsigned n = unsigned(visible.size() - 1);
    std::string detail;
    auto run = [&](uint64_t limit, uint64_t &work) {
        return with_budget(limit, detail, &work,
                           [&](Budget &b) { return count_projection_sweep(n, cs, visible, b, detail); });
    };
    uint64_t work = 0;
    auto result = run(32'000'000, work);
    if (force) {
        require(result && detail.find("projected sweep") != std::string::npos, "Missing projection sweep");
        uint64_t replay = 0;
        require(run(work, replay) == result && work == replay, "Nonreproducible work");
        require(!run(work - 1, replay), "Completed past the work limit");
    }
    if (!result) return;
    if (!detail.empty()) ++accepted;
    require(brute(cs, visible) == *result, "Wrong projected count");
}
} // namespace

int main() {
    std::mt19937 rng(24981);
    // Each cut polarity fixes a different pair of visible bits. Joining
    // branch counts by addition double counts the all-true tuple.
    const Clauses base = {{1, 2}, {1, 3}, {-1, 4}, {-1, 5}};
    Projection show = {0, 0, 1, 1, 1, 1, 1, 1, 1};
    check(base, show, true);
    for (int sign : {1, -1}) {
        auto cs = base;
        // A signed visible alias, plus two conditional aliases.
        cs.push_back({6, sign * 7});
        cs.push_back({-6, -sign * 7});
        cs.push_back({1, -6, 8});
        cs.push_back({1, 6, -8});
        cs.push_back({-1, -6, -8});
        cs.push_back({-1, 6, 8});
        auto mask = show;
        check(cs, mask, true);
        scramble(cs, mask, rng);
        check(cs, mask, true);
    }
    for (unsigned trial = 0; trial < 400; ++trial) {
        int n = 7 + int(rng() % 5);
        Projection mask(n + 1, 1);
        mask[0] = mask[1] = mask[6] = 0;
        for (int x = 7; x <= n; ++x) mask[x] = rng() & 1;
        Clauses cs = base;
        // Require an actual elimination when neither branch simplifies
        // away this hidden variable.
        cs.push_back({-6, 2, 4});
        cs.push_back({6, -3, -5});
        for (unsigned j = rng() % 12; j; --j) {
            auto &row = cs.emplace_back();
            for (unsigned k = 1 + rng() % 5; k; --k) {
                int x = 1 + int(rng() % n);
                row.push_back(rng() & 1 ? x : -x);
            }
        }
        check(cs, mask);
        scramble(cs, mask, rng);
        check(cs, mask);
    }
    require(accepted > 250, "Too few projected unions");
    std::cout << accepted << " projected unions verified in " << trials << " trials\n";
}
