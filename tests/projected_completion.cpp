// SPDX-License-Identifier: MIT
#include "projected_reference.hpp"
#include "src/direct_count/circuit/completion.hpp"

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

void check(const Clauses &cs, const Projection &visible, const char *route = nullptr) {
    ++trials;
    const unsigned n = unsigned(visible.size() - 1);
    const auto expected = brute(cs, visible);
    std::string detail;
    auto run = [&](uint64_t limit, uint64_t &used) {
        return with_budget(limit, detail, &used,
                           [&](Budget &b) { return completion::count(n, cs, visible, b, detail); });
    };
    uint64_t work = 0;
    auto result = run(12'000'000, work);
    if (route) {
        require(result && detail.find(route) != std::string::npos, "Expected witness missing");
        uint64_t replay = 0;
        require(run(work, replay) == result && work == replay, "Work changed");
        require(!run(work - 1, replay), "Completed past the budget");
    }
    if (result) {
        ++accepted;
        require(*result == expected, "Wrong projected count");
    }
    // Exercise the circuit route directly even when blocking solved it.
    GanakInt::count_proof::Problem p;
    p.vars.resize(n);
    std::iota(p.vars.begin(), p.vars.end(), 1);
    std::vector<int> marks(n + 1);
    for (auto c : cs) {
        if (!normalize_clause(c, marks)) continue;
        if (c.empty()) return;
        p.rows.push_back(std::move(c));
    }
    Budget b(12'000'000);
    completion::Search search{b};
    unsigned rounds = 0;
    const bool full = completion::synthesize(int(n), p, visible, search, rounds);
    if (route && n == 3) require(full && rounds >= 1, "Failed to learn a witness");
    if (full)
        require(expected == (1u << std::count(visible.begin(), visible.end(), 1)),
                "Circuit certificate was not total");
}

Clauses parity(int x, int y, int z) {
    return {{x, y, -z}, {-x, y, z}, {x, -y, z}, {-x, -y, -z}};
}
} // namespace

int main() {
    std::mt19937 rng(173759);
    check({{1, 2}, {-1, -2}}, {0, 1, 0}, "uniform");
    check({{1, 2}, {1, -2}}, {0, 1, 0}); // Only a visible pivot could remove these.
    check({{1, -1}, {-2}, {2}}, {0, 1, 0});
    check({{}, {-1, 2}}, {0, 1, 0});
    for (int sign : {-1, 1}) {
        auto cs = parity(1, 2, 3);
        cs.push_back({sign * 3});
        Projection show{0, 1, 0, 0};
        for (int i = 0; i < 10; ++i) {
            check(cs, show, "uniform");
            scramble(cs, show, rng);
        }
    }

    // Every success must cover exactly the set of visible tuples from
    // exhaustive enumeration. A decline is allowed even on a full set.
    for (unsigned trial = 0; trial < 1200; ++trial) {
        int n = 3 + int(rng() % 7);
        Projection show(n + 1);
        show[1] = 1;
        for (int i = 4; i <= n; ++i) show[i] = rng() & 1;
        Clauses cs;
        if (trial % 2) {
            cs = parity(1, 2, 3);
            cs.push_back({rng() & 1 ? -3 : 3});
            if (n >= 5) {
                show[4] = 1;
                show[5] = 0;
                for (auto c : parity(4, 2, 5)) cs.push_back(c);
                cs.push_back({rng() & 1 ? -5 : 5});
            }
        }
        // Include repetitions, opposite signs and unused variables.
        for (unsigned j = rng() % 12; j; --j) {
            auto &c = cs.emplace_back();
            for (unsigned k = 1 + rng() % 5; k; --k) {
                int x = 1 + int(rng() % n);
                c.push_back(rng() & 1 ? x : -x);
            }
        }
        check(cs, show);
        scramble(cs, show, rng);
        check(cs, show);
    }
    require(accepted > 100, "Too few positive cases");
    std::cout << accepted << " full projections verified in " << trials << " trials\n";
}
