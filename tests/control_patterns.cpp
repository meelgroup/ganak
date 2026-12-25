// SPDX-License-Identifier: MIT
// Optional test, links CaDiCaL in addition to the standalone counter.
#include "src/direct_count/control/enumerate.hpp"

#include <algorithm>
#include <cstdlib>
#include <numeric>
#include <random>

using namespace GanakInt;
using namespace GanakInt::circuit;
namespace {
void require(bool ok) {
    if (!ok) std::abort();
}

unsigned brute(const Formula &f) {
    unsigned result = 0;
    for (unsigned j = 0; j < (1u << f.n); ++j) {
        bool valid = true;
        for (const auto &row : f.clauses) {
            bool sat = false;
            for (int l : row) sat |= bool(j >> (var_of(l) - 1) & 1) == (l > 0);
            if (!sat) {
                valid = false;
                break;
            }
        }
        result += valid;
    }
    return result;
}
} // namespace

int main() {
    // Shared inputs, duplicate triggers, both gate polarities and
    // many control assignments corresponding to the same pattern.
    std::mt19937 rng(9154);
    unsigned nonzero = 0;
    for (unsigned i = 0; i < 500; ++i) {
        Formula f{10,
                  {{4, 1, -2, 3},
                   {-4, -1},
                   {-4, 2},
                   {-4, -3},
                   {-5, -1, 2, 3},
                   {5, 1},
                   {5, -2},
                   {5, -3},
                   {4, 6, 7},
                   {5, 6, 7},
                   {-5, 6, -8},
                   {-4, 7, 9}}};
        for (unsigned j = 0; j < i % 12; ++j) {
            Clause row;
            for (unsigned k = 0; k < 3; ++k) row.push_back((rng() & 1 ? -1 : 1) * int(1 + rng() % 9));
            f.clauses.push_back(row);
        }
        Clause p(f.n + 1);
        std::iota(p.begin(), p.end(), 0);
        std::shuffle(p.begin() + 1, p.end(), rng);
        for (auto &v : p)
            if (rng() & 1) v = -v;
        for (auto &row : f.clauses)
            for (auto &l : row) l = l < 0 ? -p[-l] : p[l];
        std::shuffle(f.clauses.begin(), f.clauses.end(), rng);
        Budget budget(default_work_limit);
        std::string info;
        auto answer = control::count_patterns(f.n, f.clauses, budget, info);
        require(answer && *answer == brute(f));
        nonzero += *answer > 0;
    }
    require(nonzero > 200);

    // Every indicator assignment extends. Truncating the enumeration
    // must decline rather than return a partial sum.
    Formula many{17, {{4, 1, 2, 3}, {-4, -1}, {-4, -2}, {-4, -3}}};
    for (int x = 5; x <= 17; ++x) many.clauses.push_back({4, x});
    Budget budget(default_work_limit);
    std::string info;
    require(!control::count_patterns(many.n, many.clauses, budget, info));
}
