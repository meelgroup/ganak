// SPDX-License-Identifier: MIT
#include "src/direct_count/control/count.hpp"
#include "src/direct_count/control/fold.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>

using namespace GanakInt;
using namespace GanakInt::circuit;
namespace {
std::mt19937 rng(34987);

void require(bool ok) {
    if (!ok) std::abort();
}

int equality(Formula &f, int first, int second, unsigned width) {
    int out = ++f.n;
    Clause reverse{out};
    for (unsigned j = 0; j < width; ++j) {
        int a = first + int(j), b = second + int(j), x = ++f.n;
        for (int l : {a, -a})
            for (int r : {b, -b}) f.clauses.push_back({l, r, (l < 0) == (r < 0) ? -x : x});
        f.clauses.push_back({-out, -x});
        reverse.push_back(x);
    }
    f.clauses.push_back(reverse);
    return out;
}

// Adjacent words on a path must match exactly when the corresponding
// control is true. Auxiliary copies may replace individual guard uses.
Formula path(unsigned edges, unsigned width, bool copies = false) {
    Formula f{(edges + 1) * width + edges, {}};
    for (unsigned i = 0; i < edges; ++i) {
        int g = i + 1, start = edges + i * width + 1;
        int e = equality(f, start, start + int(width), width);
        if (copies) {
            int aux = ++f.n;
            f.clauses.push_back({-g, aux});
            f.clauses.push_back({g, -aux});
            g = aux;
        }
        f.clauses.push_back({-g, e});
        f.clauses.push_back({g, -e});
    }
    return f;
}

void permute(Formula &f) {
    std::vector<int> p(f.n + 1);
    std::iota(p.begin(), p.end(), 0);
    std::shuffle(p.begin() + 1, p.end(), rng);
    for (auto &v : p)
        if (rng() & 1) v = -v;
    for (auto &c : f.clauses) {
        for (auto &l : c) l = l < 0 ? -p[-l] : p[l];
        std::shuffle(c.begin(), c.end(), rng);
    }
    std::shuffle(f.clauses.begin(), f.clauses.end(), rng);
}

void check(const Formula &f, const mpz_class &expected, bool verbose = false) {
    Budget budget(default_work_limit);
    std::string detail;
    auto answer = control::count(f.n, f.clauses, budget, detail);
    if (verbose || !answer || *answer != expected)
        std::cout << f.n << " variables, " << detail << ", work " << budget.used() << std::endl;
    require(answer && *answer == expected);
}

unsigned brute(const Formula &f) {
    unsigned solutions = 0;
    for (unsigned m = 0; m < (1u << f.n); ++m) {
        bool ok = true;
        for (const auto &row : f.clauses) {
            bool sat = false;
            for (int l : row) sat |= bool(m >> (var_of(l) - 1) & 1) == (l > 0);
            if (!sat) {
                ok = false;
                break;
            }
        }
        solutions += ok;
    }
    return solutions;
}
} // namespace

int main() {
    // Two inlined comparisons, including a complemented input. Mutations
    // remove one cofactor or introduce an unrelated clause on the same
    // support. Either way the full integer count must stay unchanged.
    for (unsigned t = 0; t < 320; ++t) {
        Formula f{8, {{1, -2, 7}, {-1, 2, 7}, {3, 4, 8}, {-3, -4, 8}}};
        for (int a : {-1, 1})
            for (int b : {-1, 1}) f.clauses.push_back({a, 2 * a, 3 * b, -4 * b, 5, 6, -7, -8});
        if (t % 4 == 1) f.clauses.pop_back();
        if (t % 4 == 2) f.clauses.push_back({1, -2, 3, 4, 5, -6, 7, 8});
        if (t % 4 == 3) f.clauses.push_back(f.clauses.back());
        permute(f);
        const auto expected = brute(f);
        Clause marks(f.n + 1);
        for (auto &row : f.clauses) require(normalize_clause(row, marks));
        Budget b(1'000'000);
        f.n = control::Comparisons(f.n, b).run(f.clauses);
        require(f.n > 8 && f.n <= 12 && brute(f) == expected);
    }
    for (unsigned t = 0; t < 300; ++t) {
        auto f = path(1, 3, t & 1);
        for (unsigned j = 0; j < t % 12; ++j) {
            Clause row;
            for (unsigned k = 0; k < 1 + rng() % 5; ++k)
                row.push_back((rng() & 1 ? -1 : 1) * int(1 + rng() % f.n));
            f.clauses.push_back(row);
        }
        permute(f);
        check(f, brute(f));
    }
    for (unsigned edges : {10, 20, 40, 80}) {
        for (bool copies : {false, true}) {
            auto f = path(edges, 32, copies);
            if (copies) permute(f);
            check(f, mpz_class(1) << (32 * (edges + 1)), true);
        }
    }
}
