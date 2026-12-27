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

    // The guard depends on a shared bit (2), a private pair (1, 3),
    // and a constant proved by complementary binaries. The residual
    // has its own hidden variable (9) and the free bit 10 never occurs.
    // Extra copies exercise the wide residual route through count().
    for (int sign : {-1, 1}) {
        Clauses cs{{6, -1, -2}, {-6, 1}, {-6, 2}, {11, 3}, {11, -3},
                   {8, -6, -7, -11}, {-8, 6}, {-8, 7}, {-8, 11}, {sign * 8, 4, 9}};
        for (auto c : parity(2, 3, 7)) cs.push_back(c);
        for (int i = 0; i < 64; ++i) cs.push_back({sign * 8, 5, -9});
        Projection show{0, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1, 0};
        for (int i = 0; i < 8; ++i) {
            check(cs, show, "guarded projection");
            scramble(cs, show, rng);
        }
    }

    // Exercise guarded counting directly with both signs of the guard,
    // arbitrary residual tests and sometimes no private or shared inputs.
    unsigned guards = 0;
    for (unsigned trial = 0; trial < 240; ++trial) {
        Clauses cs{{6, -1, -2}, {-6, 1}, {-6, 2}};
        for (auto row : parity(2, 3, 7)) cs.push_back(row);
        if (trial % 2) {
            for (auto row : parity(6, 7, 8)) cs.push_back(row);
        } else {
            for (auto row : Clauses{{8, -6, -7}, {-8, 6}, {-8, 7}}) cs.push_back(row);
        }
        const int guard = rng() & 1 ? 8 : -8;
        for (unsigned i = 2 + rng() % 6; i; --i) {
            Clause row{guard, rng() & 1 ? 9 : -9};
            for (int x = 1; x <= 5; ++x)
                if (rng() % 4 == 0) row.push_back(rng() & 1 ? x : -x);
            cs.push_back(row);
        }
        Projection show{0, 1, 1, 1, 1, 1, 0, 0, 0, 0};
        scramble(cs, show, rng);
        GanakInt::count_proof::Problem p;
        p.vars = {1, 2, 3, 4, 5, 6, 7, 8, 9};
        p.rows = cs;
        Budget b(12'000'000);
        completion::Search search{b};
        forward::Circuit c(p, b, &show, 9);
        c.recover(true);
        c.orient();
        std::string label;
        auto z = completion::guarded(9, c, show, search, label);
        if (z) {
            require(*z == brute(cs, show), "Wrong guarded projection");
            ++guards;
        }
    }
    require(guards > 100, "Too few guarded projections");

    // The local projection certificate must agree with exhaustive
    // evaluation on small canonical components, also for empty support.
    for (unsigned trial = 0; trial < 240; ++trial) {
        const unsigned n = 1 + rng() % 9;
        const unsigned shown = rng() % (n + 1);
        Projection show(n + 1);
        for (unsigned i = 1; i <= shown; ++i) show[i] = 1;
        Clauses cs;
        for (unsigned j = rng() % 15; j; --j) {
            Clause row;
            for (int x = 1; x <= int(n); ++x)
                if (rng() % 3 == 0) row.push_back(rng() & 1 ? x : -x);
            cs.push_back(row);
        }
        Budget b(1'000'000);
        bool all = completion::copies::total(cs, n, shown, b);
        require(all == (brute(cs, show) == (1u << shown)), "Wrong component projection");
    }

    // Try to share two witnesses. Opposite pins, different visible
    // supports and changes to the linking clause can invalidate sharing.
    unsigned copied = 0, declined = 0;
    for (unsigned trial = 0; trial < 160; ++trial) {
        const int x = (trial % 4) ? 1 : 2;
        Clauses cs{{-6}, {trial % 3 ? -7 : 7}, {-8, trial % 5 ? 9 : -9}};
        if (trial % 11 == 0) cs.push_back({6});
        for (const auto &gate : {parity(1, 4, 6), parity(x, 5, 7), parity(4, 3, 8), parity(5, 3, 9)})
            for (const auto &row : gate) cs.push_back(row);
        Projection show{0, 1, 1, 1, 0, 0, 0, 0, 0, 0};
        scramble(cs, show, rng);
        GanakInt::count_proof::Problem p;
        p.vars = {1, 2, 3, 4, 5, 6, 7, 8, 9};
        p.rows = cs;
        Budget b(3'000'000);
        completion::Search search{b};
        forward::Circuit c(p, b, &show, 9);
        c.recover();
        c.orient(true);
        auto ext = completion::copies::prepare(c, show, Clause{0, 1, 2, 3, 4, 5, 6, 7, 8, 9});
        if (ext && completion::links(*ext, search)) {
            require(brute(cs, show) == 8, "Invalid copied witnesses");
            ++copied;
        } else
            ++declined;
    }
    require(copied > 20 && declined > 20, "Missing witness copy cases");

    // Equality of reduced rows and signed endpoints must preserve each
    // individual projected tuple, including fixed and aliased endpoints.
    unsigned matched = 0;
    for (unsigned trial = 0; trial < 240; ++trial) {
        const int n = 2 + int(rng() % 6), k = 1 + int(rng() % (n - 1));
        Projection show(n + 1);
        Clause image(n + 1);
        std::iota(image.begin(), image.end(), 0);
        std::shuffle(image.begin() + k + 1, image.end(), rng);
        for (int x = 1; x <= n; ++x) {
            show[x] = x <= k;
            if (x > k && (rng() & 1)) image[x] = -image[x];
        }
        Clauses left, right;
        for (unsigned i = 1 + rng() % 12; i; --i) {
            Clause row;
            for (int x = 1; x <= n; ++x)
                if (rng() & 1) row.push_back(rng() & 1 ? x : -x);
            if (row.empty()) continue;
            left.push_back(row);
            for (int &l : row) l = completion::copies::rename(l, image);
            std::shuffle(row.begin(), row.end(), rng);
            right.push_back(row);
        }
        if (trial % 3 == 0) right.push_back({1});
        Budget b(1'000'000);
        auto a = completion::relation(left, show, b);
        auto z = completion::relation(right, show, b);
        if (!a || a != z) continue;
        ++matched;
        for (int mask = 0; mask < (1 << k); ++mask) {
            Clauses l = left, r = right;
            for (int x = 1; x <= k; ++x) {
                Clause pin{mask & (1 << (x - 1)) ? x : -x};
                l.push_back(pin);
                r.push_back(pin);
            }
            require(brute(l, show) == brute(r, show), "Mismatched projected endpoints");
        }
    }
    require(matched > 40, "Too few matching projections");

    // Two equality comparators read the same visible word. Pin two
    // independent gates and require that one comparator succeeds.
    {
        Clauses cs{{23, 26}};
        for (int i = 0; i < 8; ++i)
            for (auto row : parity(1 + i % 4, 5 + i, 13 + i)) cs.push_back(row);
        auto gate = [&](int z, int x, int y) {
            cs.push_back({z, -x, -y});
            cs.push_back({-z, x});
            cs.push_back({-z, y});
        };
        for (int base : {0, 1}) {
            int z = 21 + 3 * base, v = 13 + 4 * base;
            gate(z, -v, -v - 1);
            gate(z + 1, -v - 2, -v - 3);
            gate(z + 2, z, z + 1);
        }
        // Add a wide guard. When the guard is active, bit 1 must be
        // true. This is exactly the shared relation of the first
        // comparator with its hidden input pinned true.
        {
            GanakInt::count_proof::Problem p;
            p.rows.assign(cs.begin() + 1, cs.end());
            Projection show(1053);
            for (int x = 1; x <= 4; ++x) show[x] = 1;
            int previous = 1;
            for (int x = 27; x <= 539; ++x) {
                show[x] = 1;
                const int z = x + 513;
                p.rows.push_back({z, -x, -previous});
                p.rows.push_back({-z, x});
                p.rows.push_back({-z, previous});
                previous = z;
            }
            for (int j = 0; j < 65; ++j) p.rows.push_back({-previous, 23});
            p.rows.push_back({-previous, 5});
            p.vars.resize(1052);
            std::iota(p.vars.begin(), p.vars.end(), 1);
            Budget b(3'000'000);
            completion::Search search{b};
            std::string label;
            auto z = completion::synthesize(1052, p, show, search, label);
            require(z && *z == (mpz_class(1) << 517) && label.find("matching projections") != std::string::npos,
                    "Missed matching projection");
        }

        for (int x : {27, 29}) {
            for (auto row : parity(1, x, x + 1)) cs.push_back(row);
            for (int i = 0; i < 33; ++i) cs.push_back({-x - 1});
        }
        Projection show(31);
        for (int x = 1; x <= 4; ++x) show[x] = 1;
        for (int i = 0; i < 8; ++i) {
            GanakInt::count_proof::Problem p;
            p.vars.resize(30);
            std::iota(p.vars.begin(), p.vars.end(), 1);
            p.rows = cs;
            Budget b(3'000'000);
            completion::Search search{b};
            std::string label;
            auto z = completion::synthesize(30, p, show, search, label);
            require(z && *z == 16 && label.find("copied witnesses") != std::string::npos,
                    "Missed comparator witnesses");
            scramble(cs, show, rng);
        }
    }

    // The binary link can exclude a cube subject to signed equivalences.
    // A compatible hidden choice, or another user of a hidden variable,
    // can invalidate either inclusion. Test all cases against enumeration.
    unsigned links = 0;
    for (unsigned trial = 0; trial < 240; ++trial) {
        Clauses cs{{-6, 7}, {6, -1, -2, 8}, {-6, 1}, {-6, 2}, {-6, -8}};
        for (auto row : parity(3, 4, 8)) cs.push_back(row);
        if (trial % 3 != 1) cs.push_back({-7});
        if (trial % 3 == 2) {
            for (unsigned j = 1 + rng() % 6; j; --j) {
                Clause row;
                for (int x = 1; x <= 8; ++x)
                    if (rng() % 3 == 0) row.push_back(rng() & 1 ? x : -x);
                if (!row.empty()) cs.push_back(row);
            }
        }
        Projection show{0, 1, 1, 1, 1, 1, 0, 0, 0};
        scramble(cs, show, rng);
        std::vector<int> marks(9);
        for (auto &row : cs) require(normalize_clause(row, marks), "Unexpected tautology");
        Budget b(1'000'000);
        completion::Search search{b};
        std::string label;
        auto z = completion::link::count(8, cs, show, b, label, [&](auto &sat) { return search.solve(sat); });
        if (trial % 3 == 0) require(bool(z), "Missed binary link");
        if (z) {
            require(*z == brute(cs, show), "Wrong projected link count");
            ++links;
        }
    }
    require(links >= 80, "Too few binary links");
    {
        // Check the public size dispatch and exact budget boundary.
        Clauses cs{{-6, 7}, {-7}, {6, -1, -2}, {-6, 1}, {-6, 2}};
        Projection show(20002);
        show[1] = 1;
        show[2] = 255; // Any nonzero mask entry is visible.
        std::string label;
        auto run = [&](uint64_t limit, uint64_t &work) {
            return with_budget(limit, label, &work, [&](Budget &b) {
                return completion::count(20001, cs, show, b, label);
            });
        };
        uint64_t work = 0, used = 0;
        auto z = run(3'000'000, work);
        require(z && *z == 3 && label.find("binary link") != std::string::npos, "Missed large link");
        require(run(work, used) == z && used == work && !run(work - 1, used), "Link budget changed");
    }

    // Build small circuits from signed conjunctions. The two implication
    // pairs suggest simultaneous substitutions, possibly cyclic. Trust
    // them only if all visible tuples extend in the original CNF.
    auto conjunction = [](Clauses &rows, int out, const Clause &args) {
        Clause back{out};
        for (int l : args) {
            rows.push_back({-out, l});
            back.push_back(-l);
        }
        rows.push_back(std::move(back));
    };
    unsigned cofactors = 0, misses = 0;
    for (unsigned trial = 0; trial < 180; ++trial) {
        Clauses cs;
        conjunction(cs, 6, {1, trial % 4 ? -2 : -5});
        conjunction(cs, 7, {3, trial % 3 ? 2 : 4});
        conjunction(cs, -8, {4, -6});
        conjunction(cs, -9, {-4, 6});
        conjunction(cs, -10, {5, -7});
        conjunction(cs, -11, {-5, 7});
        conjunction(cs, 12, {8, 9, 10, 11});
        cs.push_back({12});
        if (trial % 2) cs.push_back({trial % 5 ? 4 : -5});
        if (trial % 7 == 0) cs.push_back({-12});
        Projection show(13);
        show[1] = show[2] = show[3] = 1;
        scramble(cs, show, rng);
        GanakInt::count_proof::Problem p;
        p.vars.resize(12);
        std::iota(p.vars.begin(), p.vars.end(), 1);
        p.rows = cs;
        Clause marks(13);
        for (auto &row : p.rows) require(normalize_clause(row, marks), "Unexpected tautology");
        Budget b(1'000'000);
        completion::Search search{b};
        auto solve = [&](auto &sat, int limit) { return search.solve(sat, limit); };
        std::string label;
        bool ok = completion::cofactor::prove(12, p, show, b, label, solve);
        const auto count = brute(cs, show);
        if (ok) {
            require(count == 8, "Invalid cofactor cover");
            ++cofactors;
        } else if (count < 8) ++misses;
    }
    require(cofactors > 20 && misses > 20, "Missing cofactor cases");

    // Failing both wide conjunctions is impossible when one selector
    // forces the first and its complement forces the second. Dropping
    // either last implication makes the joint failure satisfiable.
    for (unsigned omit : {0, 130, 258}) {
        Budget b(2'000'000);
        completion::Search search{b};
        completion::cofactor::Graph g(259, b);
        Clause a, d, goals;
        for (int x = 1; x <= 258; ++x) {
            (x <= 130 ? a : d).push_back(x);
            if (unsigned(x) != omit) goals.push_back(g.land({x <= 130 ? 259 : -259, -x}));
        }
        goals.push_back(-g.land({-g.land(a), -g.land(d)}));
        auto solve = [&](auto &sat, int limit) { return search.solve(sat, limit); };
        require(g.covered(goals, solve) == (omit == 0), "Wrong conjunct split");
    }

    // Exercise the size dispatch and a wide cover without parameters.
    for (unsigned i = 0; i < 3; ++i) {
        Clauses cs;
        Clause links;
        Projection show(522);
        for (int x = 1; x <= 130; ++x) {
            show[x] = 1;
            const int y = x + 130, u = x + 260, v = x + 390;
            conjunction(cs, -u, {y, -x});
            conjunction(cs, -v, {-y, x});
            links.insert(links.end(), {u, v});
        }
        conjunction(cs, 521, links);
        cs.push_back({521});
        scramble(cs, show, rng);
        Budget b(2'000'000);
        std::string label;
        auto z = completion::count(521, cs, show, b, label);
        require(z && *z == mpz_class(1) << 130 && label.find("cofactor cover") != std::string::npos,
                "Missing wide cofactor count");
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
