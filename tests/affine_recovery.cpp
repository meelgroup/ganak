// SPDX-License-Identifier: MIT
// Standalone differential tests of full solution-set and projection
// preservation. Run without NDEBUG assumptions or a Ganak executable.
#include "src/direct_count/circuit/affine_recovery.hpp"
#include "src/direct_count/circuit/image.hpp"
#include "src/direct_count/circuit/methods.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>
#include <set>

using namespace GanakInt::circuit;
namespace {
std::mt19937 rng(114123);
unsigned cases = 0, recovered = 0, assignments = 0;

void require(bool ok, const char *why) {
    if (!ok) {
        std::fprintf(stderr, "case %u: %s\n", cases, why);
        std::exit(1);
    }
}

Clause forbid(const Clause &scope, unsigned point) {
    Clause cl = scope;
    for (size_t j = 0; j < cl.size(); ++j)
        if ((point >> j) & 1)
            cl[j] = -cl[j];
    return cl;
}

bool accepts(const Clauses &cs, unsigned word) {
    for (const auto &cl : cs) {
        bool ok = false;
        for (int l : cl)
            ok |= bool(word >> (var_of(l) - 1) & 1) == (l > 0);
        if (!ok)
            return false;
    }
    return true;
}

bool accepts(const affine_recovery::Result &system, unsigned word) {
    if (system.inconsistent || !accepts(system.residual, word))
        return false;
    for (const auto &eq : system.equations) {
        bool value = eq.constant;
        for (int v : eq.vars)
            value ^= (word >> (v - 1)) & 1;
        if (value)
            return false;
    }
    return true;
}

affine_recovery::Result check(const Formula &f, unsigned mask) {
    ++cases;
    Budget extraction(default_work_limit);
    auto system = affine_recovery::recover(f, extraction);
    Projection visible(f.n + 1);
    for (unsigned i = 1; i <= f.n; ++i)
        visible[i] = uint8_t(mask >> (i - 1) & 1);
    std::set<unsigned> image;
    unsigned count = 0;
    for (unsigned word = 0; word < (1u << f.n); ++word) {
        const bool ok = accepts(f.clauses, word);
        require(ok == accepts(system, word), "recovery changed a satisfying assignment");
        ++assignments;
        if (ok) {
            ++count;
            image.insert(word & mask);
        }
    }

    std::string detail;
    Budget ordinary(default_work_limit);
    auto result = count_affine(f, ordinary, detail);
    if (result) {
        require(*result == count, "incorrect ordinary count");
        ++recovered;
    } else {
        require((system.equations.empty() || system.residual.size() > 64) && !system.inconsistent,
                "unexpected ordinary decline");
    }
    Budget projected(default_work_limit);
    auto got = count_image(f, visible, projected, detail);
    require(got && *got == (unsigned long)image.size(), "incorrect projected count");
    return system;
}

void small_tables() {
    // All ternary relations, including the empty and complete tables.
    for (unsigned relation = 0; relation < 256; ++relation) {
        Formula f{3, {}};
        for (unsigned x = 0; x < 8; ++x)
            if ((relation >> x) & 1)
                f.clauses.push_back(forbid({3, -1, 2}, x));
        check(f, relation & 7);
    }

    // Two equations on proper subscopes. Add a single nonlinear hole.
    Formula joint{5, {}};
    for (unsigned x = 0; x < 32; ++x)
        if (x == 0 || (std::popcount(x & 11u) & 1) || (std::popcount(x & 22u) & 1))
            joint.clauses.push_back(forbid({-4, 3, 5, 1, -2}, x));
    joint.clauses.push_back(joint.clauses.front());
    auto system = check(joint, 17);
    require(system.hulls == 1 && system.equations.size() == 2 && system.residual.size() == 1 &&
                system.residual.front().size() == 3,
            "nonlinear hole or sub-scope equation missing");
    check({4, {{2, 1, 2}, {-1, -2}, {1, -1, 3}, {4, 4}}}, 13);
    check({3, {{}, {1, 2}}}, 3);
}

void guards() {
    // Shared guards have fanout, can become free, and may be projected.
    for (const auto &tails : {Clauses{{4}, {5}, {-4, -5}}, Clauses{{4}, {-4, 5}, {-5, 6}, {-6}},
                              Clauses{{4, 5}, {-4, 5}, {4, -5}, {-4, -5}}}) {
        Formula f{7, {}};
        for (unsigned x : {1u, 2u, 4u, 7u})
            for (const auto &tail : tails) {
                Clause c = forbid({-2, 3, 1}, x);
                c.insert(c.end(), tail.begin(), tail.end());
                f.clauses.push_back(c);
            }
        for (unsigned mask : {0u, 11u, 65u, 127u}) {
            auto r = check(f, mask);
            require(r.equations.size() == 1 && r.residual.empty(), "guarded parity was missed");
        }
        f.clauses.push_back({-4, 7});
        check(f, 80);
        // Missing one tail makes the corresponding point satisfiable.
        f.clauses.erase(f.clauses.begin());
        check(f, 127);
    }
    // The binary tails demand a two-colouring of a triangle. There
    // are no initial units and no pair of tails suffices for a proof.
    Formula triangle{6, {{1, 2, 3, 4}, {1, 2, -3, -4}, {1, 2, 4, 5},
                         {1, 2, -4, -5}, {1, 2, 5, 3}, {1, 2, -5, -3}}};
    auto binary = check(triangle, 23);
    require(binary.shortened == 6 && binary.residual == Clauses{{1, 2}}, "binary proof missed");
    auto r = check({6, {{3, 2, 1, -4}, {1, 2, 3, 5}, {-5, 4, 3, 2, 1}}}, 55);
    require(r.shortened == 3 && r.residual == Clauses{{1, 2, 3}}, "guard conflict was missed");
    r = check({6, {{3, 2, 1, -4}, {1, 2, 3, 5}, {-5, -4, 3, 2, 1}}}, 55);
    require(!r.shortened, "satisfiable guards were dropped");
}

void random_tables() {
    for (unsigned i = 0; i < 400; ++i) {
        Formula f{5u + unsigned(rng() % 5), {}};
        Clause vars(f.n);
        std::iota(vars.begin(), vars.end(), 1);
        for (int &v : vars)
            if (rng() & 1)
                v = -v;
        const unsigned groups = 1 + rng() % 3;
        for (unsigned j = 0; j < groups; ++j) {
            std::shuffle(vars.begin(), vars.end(), rng);
            const unsigned k = 2 + rng() % (f.n - 3);
            const unsigned limit = 1u << k;
            const unsigned a = 1 + rng() % (limit - 1), b = rng() % limit;
            const unsigned rhs = rng() & 1;
            const bool guarded = (rng() % 4 == 0);
            Clause scope(vars.begin(), vars.begin() + k);
            for (unsigned x = 0; x < limit; ++x) {
                if ((std::popcount(a & x) & 1u) == rhs && !(std::popcount(b & x) & 1) && rng() % 6)
                    continue;
                Clause c = forbid(scope, x);
                if (guarded) {
                    const int u = vars[k], v = vars[k + 1];
                    for (auto tail : {Clause{u}, Clause{v}, Clause{-u, -v}}) {
                        auto row = c;
                        row.insert(row.end(), tail.begin(), tail.end());
                        f.clauses.push_back(std::move(row));
                    }
                } else {
                    f.clauses.push_back(std::move(c));
                }
            }
        }
        for (auto &row : f.clauses)
            std::shuffle(row.begin(), row.end(), rng);
        std::shuffle(f.clauses.begin(), f.clauses.end(), rng);
        check(f, rng());
    }
}

void limits() {
    Formula f{16, {}};
    Clause vars(f.n);
    std::iota(vars.begin(), vars.end(), 1);
    for (unsigned x = 0; x < (1u << f.n); ++x)
        if (x == 0 || (std::popcount(x & 0x7fffu) & 1))
            f.clauses.push_back(forbid(vars, x));
    std::string detail;
    Budget first(default_work_limit);
    auto expected = count_affine(f, first, detail);
    require(expected && *expected == 32767, "width-16 table count");
    Budget replay(first.used());
    require(count_affine(f, replay, detail) == expected && replay.used() == first.used(),
            "budget replay changed");
    Budget shortfall(first.used() - 1);
    try {
        count_affine(f, shortfall, detail);
        require(false, "exceeded the budget");
    } catch (const OutOfBudget &) {
        require(shortfall.used() == first.used() - 1, "failed attempt was uncharged");
    }
    vars.push_back(17);
    Budget wide(default_work_limit);
    auto r = affine_recovery::recover({17, {vars}}, wide);
    require(r.residual == Clauses{vars} && r.equations.empty(), "wide clause changed");

    // An implication ring is easy after splitting on any coordinate,
    // even with many local exclusions inside the corresponding XORs.
    Formula ring{160, {}};
    for (int x = 1; x <= 80; ++x) {
        const Clause scope{x, x % 80 + 1, x + 80};
        for (unsigned point : {1u, 2u, 4u, 7u, 5u})
            ring.clauses.push_back(forbid(scope, point));
    }
    Budget extract_ring(default_work_limit);
    const auto compact = affine_recovery::recover(ring, extract_ring);
    require(compact.residual.size() == 80, "lost an implication");
    for (const auto &cl : compact.residual)
        require(cl.size() == 2 && var_of(cl[0]) <= 80 && var_of(cl[1]) <= 80,
                "dependent private output remained in an implication");
    Budget extended(default_work_limit);
    auto two = count_affine(ring, extended, detail);
    require(two && *two == 2, "large residual");
    Budget replay_ring(extended.used());
    require(count_affine(ring, replay_ring, detail) == two && replay_ring.used() == extended.used(),
            "extended trial did not debit the parent budget");

    // A component with many independent sets should leave a budget for
    // fallback methods even when its bounded search declines.
    Formula cycle{192, {}};
    for (int x = 1; x <= 96; ++x) {
        cycle.clauses.push_back({x, -x - 96});
        cycle.clauses.push_back({-x, x + 96});
        cycle.clauses.push_back({x, x % 96 + 1});
    }
    Budget before(default_work_limit);
    affine_recovery::recover(cycle, before);
    Budget trial(default_work_limit);
    auto result = count_affine(cycle, trial, detail);
    require(trial.used() > before.used() && trial.used() <= before.used() + 4000000,
            "search work not bounded or not charged");
    if (result) {
        mpz_class independent;
        mpz_lucnum_ui(independent.get_mpz_t(), 96);
        require(*result == independent, "independent set count");
    }
}

} // namespace

int main() {
    small_tables();
    guards();
    random_tables();
    limits();
    std::printf("%u cases, %u assignment checks, %u ordinary counts, %u projected counts\n",
                cases, assignments, recovered, cases);
}
