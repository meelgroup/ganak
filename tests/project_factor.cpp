// SPDX-License-Identifier: MIT
#include "../src/direct_count/project/factor.hpp"
#include <iostream>
#include <random>

using namespace GanakInt::circuit;
using GanakInt::project_factor::factor;
namespace {
bool satisfies(const Formula &f, unsigned mask) {
    for (const auto &row : f.clauses) {
        bool ok = false;
        for (int l : row) ok |= bool(mask & (1U << (var_of(l)-1))) == (l > 0);
        if (!ok) return false;
    }
    return true;
}
bool verify(Formula f, unsigned expected) {
    Formula input = f;
    Budget work(1U << 18);
    if (factor(f, work) != expected || input.n + expected != f.n || !work.used()) return false;
    for (unsigned a = 0; a < (1U << input.n); ++a) {
        bool exists = false;
        for (unsigned b = 0; b < (1U << expected); ++b) exists |= satisfies(f, a | (b << input.n));
        if (exists != satisfies(input, a)) return false;
    }
    return true;
}
}
int main() {
    // A non-unique extension is legal only under existential projection.
    if (!verify({8, {{1,2,-3,4,5,6,7}, {6,1,2,-3,4,5,8}}}, 1)) return 1;
    if (!verify({8, {{1,2,-3,4,5,6,7}, {6,1,2,-3,4,5,7}}}, 0)) return 1;
    if (!verify({8, {{1,2,-3,4,5,6}, {6,1,2,-3,4,8}}}, 0)) return 1;
    std::mt19937 rng(173);
    for (int trial = 0; trial < 400; ++trial) {
        Clause lits{1,2,3,4,5,6,7,8,9,10};
        std::shuffle(lits.begin(), lits.end(), rng);
        for (int &l : lits) if (rng() & 1) l = -l;
        Formula f{10, {}};
        unsigned prefix = 6 + rng()%3;
        for (unsigned t = 0; t < 2; ++t) {
            Clause c(lits.begin(), lits.begin()+prefix);
            c.push_back(lits[prefix + t]);
            std::shuffle(c.begin(), c.end(), rng);
            f.clauses.push_back(c);
        }
        // Arbitrary context, including literals opposite to the common part.
        for (int j = 0; j < trial % 6; ++j)
            f.clauses.push_back({lits[rng()%10], -lits[rng()%10], lits[rng()%10]});
        if (!verify(f, 1)) return 1;
    }
    try {
        Budget none(0);
        Formula f{7, {{1,2,3,4,5,6,7}}};
        factor(f, none);
        return 1;
    } catch (const OutOfBudget &) {}
    std::cout << "Projected factoring passed\n";
}
