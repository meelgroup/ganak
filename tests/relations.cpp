// SPDX-License-Identifier: MIT
#include "src/direct_count/relations/count.hpp"

#include <algorithm>
#include <iostream>
#include <random>
#include <stdexcept>

namespace {
using namespace GanakInt;
using circuit::Formula;
using circuit::Clause;

std::mt19937 rng(42407);

void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

void scramble(Formula& f) {
    Clause names;
    for (int i = 1; i <= int(f.n); ++i) names.push_back(rng()%2 ? i : -i);
    std::shuffle(names.begin(), names.end(), rng);
    std::shuffle(f.clauses.begin(), f.clauses.end(), rng);
    for (auto& c : f.clauses) {
        for (auto& x : c) x = names[std::abs(x)-1] * (x < 0 ? -1 : 1);
        std::shuffle(c.begin(), c.end(), rng);
    }
}

unsigned exhaustive(const Formula& f) {
    unsigned models = 0;
    for (unsigned assignment = 0; assignment < (1u<<f.n); ++assignment) {
        auto holds = [&](int x) {
            return bool(assignment & (1u << (std::abs(x)-1))) == (x > 0);
        };
        bool sat = true;
        for (auto& row : f.clauses) if (!std::any_of(row.begin(), row.end(), holds)) {
            sat = false;
            break;
        }
        models += sat;
    }
    return models;
}

Formula subsets(int m, int q) {
    Formula f{unsigned(m*q), {}};
    for (int i = 0; i < m; ++i) {
        Clause c;
        for (int j = 1; j <= q; ++j) c.push_back(i*q+j);
        f.clauses.push_back(c);
    }
    auto edge = [&](int i, int j) {
        for (int k = 1; k <= q; ++k) f.clauses.push_back({-i*q-k, -j*q-k});
    };
    for (int i = 0; i < q; ++i) for (int j = 0; j < i; ++j) edge(i, j);
    for (int i = q; i < m; ++i) {
        for (int j = 0; j < std::max(1, q-4); ++j) edge(i, j);
        if ((i-q)%2) edge(i, i-1);
    }
    return f;
}

void small() {
    unsigned solved = 0;
    for (unsigned seed = 0; seed < 90; ++seed) {
        Formula f = subsets(5, 3);
        // Variables removed from a cover remain genuine model choices.
        for (unsigned i = 1; i < 5; ++i) {
            auto& row = f.clauses[i];
            std::shuffle(row.begin(), row.end(), rng);
            row.resize(1 + rng()%3);
        }
        if (seed % 3 == 0) f.clauses.erase(f.clauses.begin() + 5 + rng()%15);
        scramble(f);
        circuit::Budget budget(circuit::default_work_limit);
        std::string info;
        auto got = relations::count(f.n, f.clauses, budget, info);
        if (got) {
            check(*got == exhaustive(f), "optional label or malformed edge miscount");
            ++solved;
        }
    }
    check(solved >= 50, "too many partial eligibility declines");
}

void large() {
    Formula f = subsets(50, 10);
    scramble(f);
    // Each residual pair chooses disjoint nonempty subsets of four labels.
    mpz_class expected = 3628800;
    for (int i = 0; i < 20; ++i) expected *= 81-2*16+1;
    circuit::Budget budget(circuit::default_work_limit);
    std::string info;
    check(relations::count(f.n, f.clauses, budget, info) == expected, "large subset count");
    circuit::Budget repeat(budget.used());
    check(relations::count(f.n, f.clauses, repeat, info) == expected &&
          repeat.used() == budget.used(), "nondeterministic budget");
    circuit::Budget shortfall(budget.used()-1);
    try {
        check(!relations::count(f.n, f.clauses, shortfall, info), "partial result escaped");
    } catch (const circuit::OutOfBudget&) {}
    f.clauses.push_back({1, -1});
    check(!relations::count(f.n, f.clauses, budget, info), "inconsistent sign component accepted");
}

void grid(int q, int height, const char* expected, bool explicit_cells,
          bool compact = false, const Clause& clues = {}) {
    Formula f{unsigned(q*q*q), {}};
    auto var = [=](int i, int j, int a) { return 1+(i*q+j)*q+a; };
    auto scope = [&](const Clause& c, bool cover, bool upper) {
        if (cover) f.clauses.push_back(c);
        if (upper) for (int x : c) for (int y : c) if (x < y) f.clauses.push_back({-x, -y});
    };
    for (int i = 0; i < q; ++i) for (int j = 0; j < q; ++j) {
        Clause cell, row, column, region;
        for (int a = 0; a < q; ++a) {
            cell.push_back(var(i,j,a));
            row.push_back(var(i,a,j));
            column.push_back(var(a,i,j));
            if (height) {
                int width = q/height;
                region.push_back(var(i/height*height+a/width, i%height*width+a%width, j));
            }
        }
        scope(cell, !compact, explicit_cells);
        scope(row, explicit_cells, !compact);
        scope(column, explicit_cells, !compact);
        if (height) scope(region, explicit_cells, !compact);
    }
    // Signed one-based labels constrain consecutive cells of the first row.
    for (unsigned j = 0; j < clues.size(); ++j) {
        int x = var(0, j, std::abs(clues[j])-1);
        f.clauses.push_back({clues[j] < 0 ? -x : x});
    }
    scramble(f);
    circuit::Budget budget(circuit::default_work_limit);
    std::string info;
    auto answer = relations::count(f.n, f.clauses, budget, info);
    check(answer && *answer == mpz_class(expected), "partition count");
    check(info.starts_with("partition transfer"), "partition transfer not exercised");
}
} // namespace

int main() {
    small();
    large();
    grid(4, 2, "288", false);
    grid(4, 2, "288", true, true);
    grid(4, 2, "48", true, true, {1, -2});
    grid(4, 2, "0", true, true, {1, 1});
    // 9 of the 24 permutations of a four-label row are derangements.
    grid(4, 2, "108", true, true, {-1, -2, -3, -4});
    grid(5, 0, "161280", true);
    grid(6, 2, "28200960", true);
    grid(7, 0, "61479419904000", false);
    std::cout << "relation counts verified\n";
}
