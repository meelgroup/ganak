// SPDX-License-Identifier: MIT
// Build with -std=c++17 -Isrc/direct_count and link ganak-direct, gmpxx, gmp.
#include "projected_forcing.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <set>

using namespace GanakInt;

static unsigned brute(int n, const circuit::Clauses &rows, const circuit::Clause &show) {
    std::set<int> projections;
    for (int mask = 0; mask < (1 << n); ++mask) {
        auto lit = [mask](int x) { return ((mask >> (abs(x) - 1)) & 1) == (x > 0); };
        bool sat = true;
        for (auto &row : rows)
            if (!std::any_of(row.begin(), row.end(), lit)) {
                sat = false;
                break;
            }
        if (!sat) continue;
        int projection = 0;
        for (int x : show) projection = 2 * projection + lit(x);
        projections.insert(projection);
    }
    return projections.size();
}

int main() {
    // Both rows are blocked on the hidden variable 2. Clause IDs must
    // stay one-based and a decline must not publish a partial trace.
    {
        circuit::Clauses rows{{2, 1}, {-2, -1}};
        mpz_class answer;
        std::string trace = "untouched";
        projected_forcing::Counter c;
        if (c.count(2, rows, {1, 2}, answer, &trace) || trace != "untouched")
            return 1;
        if (!c.count(2, rows, {1}, answer, &trace) || answer != 2 ||
            trace != "X 1 2 0\nX 2 -2 0\n")
            return 1;
    }
    std::mt19937 rnd(1909);
    int counted = 0, exhausted = 0;
    for (int test = 0; test < 1000; ++test) {
        int n = 5 + rnd() % 6;
        int p = 1 + rnd() % (n - 2);
        circuit::Clause show(p);
        std::iota(show.begin(), show.end(), 1);
        circuit::Clauses rows;
        // A random core with optional dangling AND definitions. Some
        // variables may be unused. Include repeated and opposite literals.
        const int core = test % 2 ? p : n;
        int m = rnd() % 10;
        while (m--) {
            circuit::Clause row;
            int width = 1 + rnd() % 4;
            while (width--) row.push_back((1 + int(rnd() % core)) * (rnd() % 2 ? 1 : -1));
            rows.push_back(row);
        }
        for (int x = core + 1; x <= n; ++x) {
            int a = 1 + rnd() % (x - 1), b = 1 + rnd() % (x - 1);
            rows.push_back({x, -a, -b});
            rows.push_back({-x, a});
            rows.push_back({-x, b});
        }
        if (test % 17 == 0) rows.emplace_back();
        unsigned expected = brute(n, rows, show);
        circuit::Clause rename(n + 1);
        std::iota(rename.begin(), rename.end(), 0);
        std::shuffle(rename.begin() + 1, rename.end(), rnd);
        for (int &v : show) v = rename[v];
        for (auto &row : rows) {
            for (int &x : row) x = x > 0 ? rename[x] : -rename[-x];
            std::shuffle(row.begin(), row.end(), rnd);
        }
        std::shuffle(rows.begin(), rows.end(), rnd);
        for (unsigned limit : {1U, 20U + unsigned(rnd() % 300), 60'000'000U}) {
            mpz_class answer;
            try {
                if (!projected_forcing::Counter(limit).count(n, rows, show, answer)) continue;
                if (answer != expected) {
                    std::cerr << "wrong count in case " << test << " expected " << expected
                              << " got " << answer << '\n';
                    return 1;
                }
                ++counted;
            } catch (const projected_forcing::Stop &) {
                ++exhausted;
            }
        }
    }
    std::cout << counted << " counts checked, " << exhausted << " budget stops\n";
    return counted < 100 || exhausted < 1000;
}
