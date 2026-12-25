// SPDX-License-Identifier: MIT
#include "src/direct_count/elimination/diagram.hpp"
#include <cstdlib>
#include <random>

using namespace GanakInt;
using namespace GanakInt::circuit;

void check(const Formula &f, const mpz_class &expected) {
    Budget budget(default_work_limit);
    auto result = elimination::diagram::count(f, budget);
    if (!result || *result != expected) std::abort();
}

int main() {
    check({8, {{1, 2}, {-1, -2}, {1, 3}}}, 3 * 32);
    check({3, {{1, 2}, {-1, 3}}}, 4);
    check({4, {{}}}, 0);
    check({3, {{1}, {-1}}}, 0);
    check({199, {}}, mpz_class(1) << 199);
    Formula star{190, {}};
    for (int i = 2; i <= 190; ++i) star.clauses.push_back({1, i});
    check(star, (mpz_class(1) << 189) + 1);
    // A wide clique forces the branch fallback. Either all variables
    // are positive, or exactly one of them is negative.
    Formula clique{30, {}};
    for (int i = 1; i <= 30; ++i)
        for (int j = 1; j < i; ++j) clique.clauses.push_back({i, j});
    check(clique, 31);
    Budget validation(10000);
    for (auto row : Clauses{{1, 1}, {-1, 1}, {0}, {-2}}) {
        if (elimination::diagram::count({1, {row}}, validation)) std::abort();
    }
    std::mt19937 rng(9145);
    for (unsigned round = 0; round < 500; ++round) {
        Formula f{unsigned(1 + rng() % 11), {}};
        Clause marks(f.n + 1);
        for (int i = rng() % 38; i; --i) {
            Clause c;
            for (int j = 2 + rng() % 5; j; --j) {
                int v = 1 + rng() % f.n;
                c.push_back(rng() & 1 ? v : -v);
            }
            if (normalize_clause(c, marks)) f.clauses.push_back(c);
        }
        int expected = 0;
        for (unsigned mask = 0; mask < (1u << f.n); ++mask) {
            bool valid = true;
            for (auto &row : f.clauses) {
                bool sat = false;
                for (int x : row) sat |= ((mask >> (var_of(x) - 1)) & 1) == (x > 0);
                valid &= sat;
            }
            expected += valid;
        }
        check(f, expected);
        if (std::none_of(f.clauses.begin(), f.clauses.end(), [](const auto &row) { return row.empty(); })) {
            Budget b(default_work_limit);
            auto seq = elimination::diagram::order(f, b);
            std::shuffle(seq.begin(), seq.end(), rng);
            elimination::diagram::ADD graph(f.n, b);
            if (graph.count(f, seq) != expected) std::abort();
        }
    }
    // Disjoint four-bit blocks share just two guards. Enumerate
    // one block at each guard setting, then raise its count to the
    // number of blocks. This exercises multi-limb weights and resets.
    for (unsigned n : {41, 121, 251}) {
        Formula g{4 * n + 2, {}};
        for (int i = 0; i < int(n); ++i) {
            int x = 4 * i + 3;
            g.clauses.push_back({1, x, x + 1});
            g.clauses.push_back({-2, x + 1, x + 2});
            g.clauses.push_back({1, 2, -x - 2, x + 3});
            g.clauses.push_back({-1, -2, x, -x - 3});
        }
        mpz_class answer = 0;
        for (int a : {0, 1})
            for (int b : {0, 1}) {
                unsigned count = 0;
                for (int pattern = 0; pattern < 16; ++pattern) {
                    bool x = pattern & 1, y = pattern & 2, z = pattern & 4, w = pattern & 8;
                    count += (a || x || y) && (!b || y || z) && (a || b || !z || w) && (!a || !b || x || !w);
                }
                mpz_class part;
                mpz_ui_pow_ui(part.get_mpz_t(), count, n);
                answer += part;
            }
        Budget first(default_work_limit), repeat(default_work_limit);
        auto z = elimination::diagram::count(g, first);
        auto again = elimination::diagram::count(g, repeat);
        if (z != answer || again != answer || first.used() != repeat.used()) std::abort();
    }
    Budget tiny(1);
    try {
        elimination::diagram::count(star, tiny);
        std::abort();
    } catch (const OutOfBudget &) {
    }
}
