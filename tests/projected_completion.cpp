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
    detail.clear();
    auto result2 = completion::synthesize(int(n), p, visible, search, detail);
    if (route && n == 3)
        require(result2 && detail.find("one-bit witnesses") != std::string::npos,
                "Failed to learn a witness");
    if (result2) require(*result2 == expected, "Wrong witness cover");
}

Clauses parity(int x, int y, int z) { return {{x, y, -z}, {-x, y, z}, {x, -y, z}, {-x, -y, -z}}; }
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

    // Two separate output pins, with a choice of one hidden leaf.
    // The projected relation has exactly one rejected cube. Check
    // both signs and force the fixed-witness route directly.
    for (int sign : {-1, 1}) {
        Clauses cs = {{3, -1, -2}, {-3, 1}, {-3, 2}, {-3}, {5, -4, -1}, {-5, 4}, {-5, 1}, {sign * 5}};
        Projection show{0, 1, 1, 0, 0, 0};
        for (int i = 0; i < 20; ++i) {
            GanakInt::count_proof::Problem p;
            p.vars = {1, 2, 3, 4, 5};
            p.rows = cs;
            Budget b(12'000'000);
            completion::Search search{b};
            forward::Circuit c(p, b, &show, 5);
            c.recover();
            c.orient();
            std::string label;
            auto z = completion::cover(5, c, show, search, label);
            if (sign < 0) require(bool(z), "Missing fixed witness certificate");
            if (z) require(*z == brute(cs, show), "Wrong projected complement");
            check(cs, show);
            scramble(cs, show, rng);
        }
    }

    // The two minimal rejected cubes intersect at one point.
    {
        Clauses cs{{1, 2, 4}, {1, 2, -4}, {1, 3, 4}, {1, 3, -4},
                   {5, -1, -2}, {-5, 1}, {-5, 2}};
        Projection show{0, 1, 1, 1, 0, 0};
        for (int i = 0; i < 16; ++i) {
            check(cs, show, "rejected cubes 2");
            scramble(cs, show, rng);
        }
    }

    // Independently check the complement of random unions by evaluating
    // the CNF that forbids each cube. Include contradictory and empty cubes.
    for (unsigned trial = 0; trial < 400; ++trial) {
        const int n = 1 + int(rng() % 9);
        Clauses cubes;
        for (unsigned j = rng() % 10; j; --j) {
            auto &cube = cubes.emplace_back();
            for (unsigned k = rng() % 6; k; --k) {
                int x = 1 + int(rng() % n);
                cube.push_back(rng() & 1 ? x : -x);
            }
        }
        Budget b(1'000'000);
        auto z = completion::complement(n, n, cubes, b);
        for (auto &row : cubes)
            for (int &l : row) l = -l;
        Projection show(n + 1, 1);
        show[0] = 0;
        require(z && *z == brute(cubes, show), "Wrong union of rejected cubes");
    }
    {
        Budget b(1'000'000);
        require(!completion::complement(1, 1, Clauses(17, Clause{1}), b), "Exceeded intersection limit");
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
    std::cout << accepted << " projection counts verified in " << trials << " trials\n";
}
