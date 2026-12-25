// SPDX-License-Identifier: MIT
// Optional test, links CaDiCaL in addition to the standalone counter.
#include "src/direct_count/control/prefix.hpp"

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
    std::mt19937 rng(481);
    std::string info;
    for (unsigned i = 0; i < 400; ++i) {
        // Variable 9 represents a removed output. Variable 10 is genuinely free.
        Formula f{10, {{1, -2}, {3, 4, 5}, {-6, -7, 8}}};
        Clause vars{1, 2, 3, 4, 5, 6, 7, 8};
        for (unsigned j = 0; j < i % 24; ++j) {
            std::shuffle(vars.begin(), vars.end(), rng);
            Clause row(vars.begin(), vars.begin() + 1 + rng() % 5);
            for (int &l : row)
                if (rng() & 1) l = -l;
            f.clauses.push_back(std::move(row));
        }
        Budget b(default_work_limit);
        auto z = control::prefix::count(f, vars, 1, b, info);
        require(z && *z * 2 == brute(f));
        if (b.used()) {
            Budget small(b.used() - 1);
            try {
                require(!control::prefix::count(f, vars, 1, small, info));
            } catch (const OutOfBudget &) {
            }
        }
    }

    // A signed copy disrupts just one clause of a wide AND proof.
    // Contract it and retain the independent variable 9 in the count.
    for (int copy : {7, -7}) {
        Formula f{
            9,
            {{1, -5}, {2, -5}, {3, -5}, {4, -5}, {-copy, -2, -3, -4, 5}, {5, 6, 8}, {-1, copy}, {1, -copy}}};
        Budget b(default_work_limit);
        auto z = control::extend(f.n, f.clauses, b, info, control::prefix::extended);
        require(z && *z == brute(f));
        require(info.find("aliases=1") != std::string::npos);
        // A one-way implication leaves an independent choice.
        f.clauses.pop_back();
        z = control::extend(f.n, f.clauses, b, info, control::prefix::extended);
        require(!z || *z == brute(f));
    }

    // Both parity signs, each output position, and both signs of a
    // guarded use. An incomplete parity proof must keep its clauses.
    for (int mask : {0x96, 0x69, 0x68}) {
        for (int x : {-3, -2, -1, 1, 2, 3}) {
            Formula f{8, {{x, 4}, {-x, 5}, {1}, {-4, 6}, {-5, -6}}};
            if (var_of(x) == 1) f.clauses[2] = {2};
            for (int i = 0; i < 8; ++i)
                if (mask & (1 << i)) f.clauses.push_back({i & 4 ? -1 : 1, i & 2 ? -2 : 2, i & 1 ? -3 : 3});
            Budget b(default_work_limit);
            unsigned holes = 1;
            auto inlined = control::prefix::inline_parities(f, {4, 5}, holes, b);
            require(holes == (mask == 0x68 ? 1u : 2u));
            require(brute(inlined) == (brute(f) << (holes - 1)));
            auto z = control::prefix::count(f, {4, 5}, 1, b, info);
            require(z && *z * 2 == brute(f));
        }
    }

    // Signed renaming can change the free factor, which must stay
    // outside the key. A failure at any point discards the entire sum.
    {
        Formula f{8, {{1, 2, 3}, {-1, -4, 5}, {6, 7}}};
        Clauses patterns{{1}, {-1}};
        Budget b(default_work_limit);
        auto total = control::cofactors::count(f, patterns, 1, b, info);
        require(total && *total * 2 == brute(f));
        require(info.find("hits=1") != std::string::npos);
        Budget short_by_one(b.used() - 1);
        try {
            auto bad = control::cofactors::count(f, patterns, 1, short_by_one, info);
            require(!bad);
        } catch (const OutOfBudget &) {
        }
    }

    // Over a million distinct extendible guard patterns collapse to
    // 32 disjoint counted prefixes. The two unused bits include a hole.
    Formula many{42, {}};
    Clause order;
    for (int x = 1; x <= 20; ++x) {
        many.clauses.push_back({x, 20 + x});
        order.push_back(x);
    }
    Budget b(default_work_limit);
    auto z = control::prefix::count(many, order, 1, b, info);
    mpz_class expected;
    mpz_ui_pow_ui(expected.get_mpz_t(), 3, 20);
    require(z && *z == expected * 2);
    require(info.find("prefixes=32 ") != std::string::npos);
    require(!control::prefix::count(many, order, 3, b, info));
    many.clauses.push_back({-43, 4});
    require(!control::prefix::count(many, order, 1, b, info));
}
