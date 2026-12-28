// SPDX-License-Identifier: MIT
#include "src/direct_count/elimination/count.hpp"
#include "src/direct_count/elimination/dense.hpp"

#include <algorithm>
#include <climits>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>

namespace {
using namespace GanakInt;
using circuit::Budget;
using circuit::Clause;
using circuit::Clauses;

void check(bool ok, const std::string &message) {
    if (!ok) throw std::runtime_error(message);
}

uint64_t compare(unsigned n, const Clauses &rows, const mpz_class &expected, bool search = false) {
    Budget budget(100'000'000);
    std::string detail;
    auto answer = elimination::count(n, rows, budget, detail);
    check(answer && *answer == expected, "wrong or incomplete count: " + detail);
    Budget reductions(100'000'000);
    std::string other;
    auto second = elimination::count(n, rows, reductions, other, elimination::Branching::reduction);
    check(second && *second == expected, "wrong or incomplete count using local reductions: " + other);
    if (search) {
        check(detail.find("branches=0") == std::string::npos, "expected residual search");
        check(detail.find("hits=0") == std::string::npos, "expected component reuse");
    }
    return budget.used();
}

unsigned brute(unsigned n, const Clauses &rows) {
    unsigned count = 0;
    for (unsigned m = 0; m < (1u << n); ++m) {
        auto sat = [&](const Clause &row) {
            for (int l : row)
                if (((m >> (std::abs(l) - 1)) & 1u) == unsigned(l > 0)) return true;
            return false;
        };
        count += std::all_of(rows.begin(), rows.end(), sat);
    }
    return count;
}

void check_dense(unsigned n, const Clauses &rows, const mpz_class &expected) {
    circuit::Formula f{n, {}};
    Clause marks(n + 1);
    for (auto row : rows)
        if (circuit::normalize_clause(row, marks)) f.clauses.push_back(std::move(row));
    Budget budget(2'000'000'000);
    auto answer = elimination::count_dense(f, budget);
    check(answer && *answer == expected, "wrong or incomplete dense count");
}

void fuzz() {
    std::mt19937 rand(271828);
    for (int trial = 0; trial < 1200; ++trial) {
        int n = 1 + int(rand() % 12);
        Clauses rows(rand() % (3 * n + 1));
        for (auto &row : rows) {
            int length = 1 + int(rand() % (trial % 4 ? 4 : 12));
            while (length--) {
                int v = 1 + int(rand() % n);
                row.push_back(rand() % 2 ? v : -v);
            }
        }
        auto expected = brute(n, rows);
        compare(n, rows, expected);
        Clause names(n);
        std::iota(names.begin(), names.end(), 1);
        std::shuffle(names.begin(), names.end(), rand);
        for (int &v : names)
            if (rand() % 2) v = -v;
        for (auto &row : rows) {
            for (int &l : row) l = names[std::abs(l) - 1] * (l > 0 ? 1 : -1);
            std::shuffle(row.begin(), row.end(), rand);
        }
        std::shuffle(rows.begin(), rows.end(), rand);
        compare(n, rows, expected);
        check_dense(n, rows, expected);
    }
}

// One leaf contributes weights (1,2), and the opposite sign swaps them.
// The dense components force search. Repeated scopes with unequal tables
// must remain distinct, repeated identical components should hit the cache.
void handoff() {
    Clauses rows;
    mpz_class expected = 1;
    for (int copy = 0; copy < 6; ++copy) {
        int start = copy * 21;
        for (int x = 1; x <= 20; ++x)
            for (int y = 1; y < x; ++y) rows.push_back({-(start + x), -(start + y)});
        rows.push_back({(copy % 2 ? -1 : 1) * (start + 1), start + 21});
        expected *= copy % 2 ? 41 : 22;
    }
    auto work = compare(129, rows, expected * 8, true);
    std::string detail;
    Budget shortfall(work - 1), exact(work);
    auto saved = rows;
    check(!elimination::count(129, rows, shortfall, detail) && !shortfall.remaining(),
          "partial search escaped budget");
    auto result = elimination::count(129, rows, exact, detail);
    check(result && *result == expected * 8 && !exact.remaining() && rows == saved, "budget replay");
}

// All edges are carried entirely by generated, non-Boolean factors.
// Each pair with a true endpoint frees both private witnesses.
void weighted_pairs() {
    constexpr int n = 18;
    Clauses rows;
    int total = n;
    for (int x = 1; x <= n; ++x)
        for (int y = 1; y < x; ++y)
            for (int k = 0; k < 2; ++k) rows.push_back({x, y, ++total});
    mpz_class answer = 0, choose = 1;
    for (int zeros = 0; zeros <= n; ++zeros) {
        answer += choose << (n * (n - 1) - zeros * (zeros - 1));
        choose = choose * (n - zeros) / (zeros + 1);
    }
    compare(total, rows, answer, true);
    check_dense(total, rows, answer);
}

// Independent reference DP over complete legal rows.
void strip(int cols, int height) {
    Clauses rows;
    for (int i = 1; i <= cols * height; ++i) {
        if (i > cols) rows.push_back({-i, cols - i});
        if ((i - 1) % cols) rows.push_back({-i, 1 - i});
    }
    Clause masks;
    for (int m = 0; m < (1 << cols); ++m)
        if (!(m & (m >> 1))) masks.push_back(m);
    std::vector<mpz_class> ways(masks.size(), 1);
    for (int i = 1; i < height; ++i) {
        std::vector<mpz_class> next(masks.size());
        for (size_t j = 0; j < masks.size(); ++j)
            for (size_t k = 0; k < masks.size(); ++k)
                if (!(masks[j] & masks[k])) next[j] += ways[k];
        ways.swap(next);
    }
    mpz_class answer = std::accumulate(ways.begin(), ways.end(), mpz_class(0));
    auto work = compare(cols * height, rows, answer);
    std::cout << cols << "x" << height << " independent sets " << answer << " work " << work << '\n';
}
} // namespace

int main() {
    check_dense(0, {}, 1);
    check_dense(0, {{}}, 0);
    check_dense(257, {{1, -2}, {2, -1}}, mpz_class(1) << 256);
    // Both signs of a variable occur, but only one assignment is free
    // of all forbidden tuples. Exhausting the budget must discard it.
    circuit::Formula pinned{2, {{1, 2}, {-1, 2}, {1, -2}}};
    Budget full(10000);
    check(elimination::count_dense(pinned, full) == 1, "unique assignment");
    Budget shortfall(full.used() - 1);
    bool declined = false;
    try {
        elimination::count_dense(pinned, shortfall);
    } catch (const circuit::OutOfBudget &) {
        declined = true;
    }
    check(declined && !shortfall.remaining(), "dense work limit");
    Budget excess(100000);
    check(!elimination::count_dense({2, {{0}}}, excess), "zero literal");
    check(!elimination::count_dense({2, {{1, 1}}}, excess), "repeated coordinate");
    check(!elimination::count_dense({2, {{INT_MIN}}}, excess), "invalid literal");
    Clause clique(21);
    std::iota(clique.begin(), clique.end(), 1);
    check(!elimination::count_dense({21, {clique}}, excess), "width limit");
    compare(0, {}, 1);
    compare(0, {{}}, 0);
    compare(99, {{1, -1}, {-2, -2}}, mpz_class(1) << 98);
    compare(4, {{1}, {-1}}, 0);
    compare(5, {{1, 2}, {-2, -3}, {-2, -4}, {-3, -4}}, 10);
    Clause wide(128);
    std::iota(wide.begin(), wide.end(), 1);
    compare(128, {wide}, (mpz_class(1) << 128) - 1);
    for (int l : {0, 3, INT_MIN, INT_MAX}) {
        Budget budget(1000);
        std::string detail;
        check(!elimination::count(2, {{l}}, budget, detail), "invalid literal");
    }
    fuzz();
    handoff();
    weighted_pairs();
    for (int w : {6, 8, 10, 12, 14}) strip(w, 25);
    std::cout << "elimination checks passed\n";
}
