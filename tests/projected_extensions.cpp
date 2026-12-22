// SPDX-License-Identifier: MIT
#include "src/circuit/projected.hpp"
#include "projected_reference.hpp"
#include "src/circuit/projected_separators.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <random>

namespace {
using namespace GanakInt::circuit;
using projected_test::brute;
using projected_test::scramble;
std::mt19937 rng(173759);
unsigned checked = 0;

void require(bool ok, const std::string &message) {
    if (!ok) {
        std::cerr << message << '\n';
        std::exit(1);
    }
}

void check(const Clauses &rows, const Projection &mask, const mpz_class &expected, std::string route = "",
           bool replay = false) {
    Budget budget(default_work_limit);
    std::string detail;
    unsigned n = mask.size() - 1;
    auto answer = count_projected(n, rows, mask, budget, detail);
    require(answer && *answer == expected && detail.find(route) != std::string::npos,
            "Expected " + expected.get_str() + " via " + route + ", got " +
                (answer ? answer->get_str() : "declined") + " via " + detail);
    if (replay) {
        Budget exact(budget.used()), short_by_one(budget.used() - 1);
        std::string other;
        require(count_projected(n, rows, mask, exact, other) == answer && detail == other &&
                    exact.used() == budget.used(),
                "Replay changed result or work");
        require(!count_projected(n, rows, mask, short_by_one, other) && !short_by_one.remaining(),
                "Retry did not respect shared budget");
    }
    ++checked;
}

// For each choice of the two hidden inputs exactly one of the four
// visible literals is required. Shared and private tuples stress the join.
void cycles() {
    for (bool shared : {false, true})
        for (int copies = 1; copies <= 8; ++copies) {
            int stride = shared ? 5 : 6, n = stride * copies + shared;
            Projection mask(n + 1);
            Clauses rows;
            for (int i = 0; i < copies; ++i) {
                int h = i * stride + 1, t = h + 1;
                for (int j = 0; j < 4; ++j) {
                    int x = shared && j == 3 ? n : t + j + 1;
                    mask[x] = 1;
                    rows.push_back({x, (j & 1) ? -h : h, (j & 2) ? -t : t});
                }
            }
            mpz_class a = 1, b = 1;
            for (int i = 0; i < copies; ++i) {
                a *= shared ? 7 : 15;
                b *= 8;
            }
            if (shared)
                a += b;
            for (int trial = 0; trial < 5; ++trial) {
                check(rows, mask, a, "hidden roots", !trial);
                scramble(rows, mask, rng);
            }
        }
    check({{1, 2}, {-1, 2}, {1, -2}, {-1, -2}}, {0, 0, 0, 1}, 0, "hidden roots");
    // Disconnected hidden-only cycles with several extensions each.
    check({{1, 2}, {-2, 3}, {-3, -1}, {4, 5}, {-5, 6}, {-6, -4}}, {0, 0, 0, 0, 0, 0, 0, 1}, 2,
          "hidden roots");

    // The first factor is already complete and the second has taken
    // one step when scheduling stalls on 2 and 3. Restoring the active
    // factor must preserve both its pending literals and earlier checks.
    Clauses partial{{1, 5}, {-1, 6}, {-4, 7}, {4, 2, 3}, {2, 3, 8}, {-2, 3, 9},
                    {2, -3, 10}, {-2, -3, 11}};
    Projection show(12, 1);
    std::fill(show.begin(), show.begin() + 5, 0);
    check(partial, show, brute(partial, show), "hidden roots", true);

    // Force several cycles inside the same part. Opposite literals in
    // each direction block the one-sided schedule until a root is added.
    for (int h = 3; h <= 7; ++h) {
        Projection mask(h + 5);
        std::fill(mask.begin() + h + 1, mask.end(), 1);
        Clauses rows;
        for (int i = 1; i <= h; ++i) {
            int j = i % h + 1;
            rows.push_back({i, -j, h + 1 + (i % 4)});
            rows.push_back({-i, j, -h - 1 - ((i + 1) % 4)});
        }
        rows.push_back({1, 2, 3});
        rows.push_back({-1, -2, -3});
        for (int trial = 0; trial < 6; ++trial) {
            scramble(rows, mask, rng);
            check(rows, mask, brute(rows, mask), "hidden roots");
        }
    }
}

// Exercise the public dispatch too. Replacing every long clause by a tree
// of equivalences should preserve the projected count after renumbering.
void or_trees(Clauses rows, Projection mask, int k, const mpz_class &expected) {
    for (int i = 0; i < k; ++i) {
        auto inputs = rows[i];
        while (inputs.size() > 2) {
            int x = inputs[0], y = inputs[1], z = int(mask.size());
            mask.push_back(0);
            rows.push_back({-z, x, y});
            rows.push_back({z, -x});
            rows.push_back({z, -y});
            inputs.erase(inputs.begin(), inputs.begin() + 2);
            inputs.push_back(z);
        }
        rows[i] = inputs;
    }
    for (int trial = 0; trial < 4; ++trial) {
        scramble(rows, mask, rng);
        std::string info;
        auto answer = count_cnf(mask.size() - 1, rows, default_work_limit, info, &mask);
        require(answer && *answer == expected, "Projected OR tree mismatch via " + info);
        ++checked;
    }
}

// For each true input exactly one of k hidden labels is chosen. Every
// label is required somewhere, so at least k visible inputs must be true.
void choices() {
    for (int k : {2, 3, 4})
        for (int m : {10, 16, 24, 48, 96, 512}) {
            Projection mask(m * (1 + k) + 1);
            Clauses rows(k);
            for (int x = 1; x <= m; ++x) {
                mask[x] = 1;
                Clause selected{-x};
                for (int j = 1; j <= k; ++j) {
                    int h = x + m * j;
                    rows[j - 1].push_back(h);
                    selected.push_back(h);
                    rows.push_back({x, -h});
                    for (int i = 1; i < j; ++i)
                        rows.push_back({-h, -(x + m * i)});
                }
                rows.push_back(selected);
            }
            mpz_class expected = mpz_class(1) << m;
            for (int i = 0; i < k; ++i) {
                mpz_class binomial;
                mpz_bin_uiui(binomial.get_mpz_t(), m, i);
                expected -= binomial;
            }
            if (m == 24)
                or_trees(rows, mask, k, expected);
            for (int trial = 0; trial < 5; ++trial) {
                check(rows, mask, expected, std::to_string(k) + " cut clauses", !trial);
                scramble(rows, mask, rng);
            }
        }
}

void check_cuts(const Clauses &rows, const Projection &mask, unsigned width) {
    Budget budget(default_work_limit);
    std::string detail;
    auto result = projected_cuts::count(mask.size() - 1, rows, mask, budget, detail, width);
    auto expected = brute(rows, mask);
    require(result && *result == expected, "Projected separator mismatch");
    check(rows, mask, expected);
}

// Small block widths force real separator joins on exhaustively checkable
// inputs. Repeated literals, unused variables, unit pins and conflicting
// hidden assignments all occur in this generator.
void random_cuts() {
    for (int trial = 0; trial < 1000; ++trial) {
        int n = 5 + rng() % 6, width = 1 + rng() % 3;
        Projection mask(n + 1);
        for (int i = 1; i <= n; ++i)
            mask[i] = rng() & 1;
        Clauses rows;
        auto lit = [](int v) { return (rng() & 1) ? v : -v; };
        for (int i = 1; i <= n; i += width) {
            int span = std::min(n - i + 1, width);
            for (int j = rng() % (span + 1); j > 0; --j) {
                Clause c;
                for (int t = 1 + rng() % 4; t > 0; --t)
                    c.push_back(lit(i + rng() % span));
                rows.push_back(c);
            }
        }
        for (int j = 1 + trial % 4; j > 0; --j) {
            Clause c;
            for (int v = 1; v <= n; ++v)
                if (rng() & 1)
                    c.push_back(lit(v));
            if (!c.empty())
                rows.push_back(c);
        }
        scramble(rows, mask, rng);
        check_cuts(rows, mask, width);
    }

    Clauses saved{{-11, -12}, {1, -10}, {-3, 10}, {9, -11}, {7, -12, 13}, {5, -12, -13}, {4, 11},
                  {2, 12, -13}, {-2, 12, 13}, {-5, -12, 13}, {-6, -10}, {8, -13}, {-1, 11}, {10, 12}};
    Projection mask(14);
    std::fill(mask.begin() + 1, mask.begin() + 10, 1);
    require(brute(saved, mask) == 80, "Wrong projected regression reference");
    check_cuts(saved, mask, 9);
}

void clause_frontier() {
    // At width one every link must be cut. One or two additional long
    // clauses keep slots live while the links close and reuse other slots.
    std::mt19937 gen(202605);
    for (int trial = 0; trial < 500; ++trial) {
        int n = 6 + gen() % 6;
        Projection mask(n + 1);
        Clauses rows(trial % 3);
        auto lit = [&](int v) { return gen() & 1 ? v : -v; };
        for (auto &row : rows)
            for (int v = 1; v <= n; ++v)
                row.push_back(lit(v));
        for (int v = 1; v <= n; ++v) {
            mask[v] = gen() & 1;
            if (v < n)
                rows.push_back({lit(v), lit(v + 1)});
        }
        rows.push_back(rows.back());
        rows.back().push_back(rows.back().front());
        rows.push_back({1, -1});
        scramble(rows, mask, gen);
        Budget budget(default_work_limit);
        std::string info;
        auto count = projected_cuts::count(n, rows, mask, budget, info, 1);
        require(count && *count == brute(rows, mask) && info.find("clause frontier") != std::string::npos,
                "Projected clause frontier mismatch");
        ++checked;
    }

    // Eliminating each h from (x | h) & (y | !h) gives x | y. A
    // separate witness for each clause would wrongly allow adjacent
    // zeros. Binary words without adjacent zeros number F(m+2).
    for (int m : {400, 512, 1024, 2048, 4096}) {
        Projection mask(2 * m);
        Clauses rows;
        for (int x = 1; x <= m; ++x) {
            mask[x] = 1;
            if (x < m) {
                rows.push_back({x, m + x});
                rows.push_back({x + 1, -m - x});
            }
        }
        mpz_class expected;
        mpz_fib_ui(expected.get_mpz_t(), m + 2);
        scramble(rows, mask, gen);
        check(rows, mask, expected, "clause frontier", m == 400);
        std::string info;
        auto result = count_cnf(mask.size() - 1, rows, default_work_limit, info, &mask);
        require(result && *result == expected, "Projected chain dispatch failed via " + info);
    }

    // Every vertex has degree four but even the second vertex of K5
    // would need three more slots. A partial product cannot escape.
    Clauses clique;
    for (int i = 1; i <= 5; ++i)
        for (int j = i + 1; j <= 5; ++j)
            clique.push_back({i, j});
    Budget budget(default_work_limit);
    std::string info;
    require(!projected_cuts::count(5, clique, {0, 1, 0, 1, 0, 1}, budget, info, 1),
            "Oversize frontier must decline");

    // A long cycle is processed before the clique. Planning should
    // detect the width failure without spending the fallback budget on
    // prefix counts. The cycle has two assignments, K5 has six.
    constexpr int cycle = 8187;
    Clauses rows;
    Projection mask(cycle + 6, 1);
    mask[0] = mask[cycle] = 0;
    for (int v = 1; v <= cycle; ++v)
        rows.push_back({-v, v % cycle + 1});
    for (const auto &edge : clique)
        rows.push_back({cycle + edge[0], cycle + edge[1]});
    auto fallback = count_cnf(cycle + 5, rows, 1'200'000, info, &mask);
    require(fallback && *fallback == 12, "Late frontier failure exhausted fallback budget");
    ++checked;
}

// Each block requires its visible bit and introduces two private hidden
// variables tied to a single common input. The first root is common and
// each block needs another. There is no cut of size four between blocks.
void limits() {
    Budget invalid(100);
    std::string detail;
    require(!count_projected(2, {{1, -3}}, {0, 1, 0}, invalid, detail), "literal outside declaration");
    require(!count_projected(2, {{1, 0}}, {0, 1, 0}, invalid, detail), "zero literal");
    require(!count_projected(2, {{1}}, {0, 1}, invalid, detail), "short projection mask");
    require(!count_projected(2, {{1}}, {1, 1, 0}, invalid, detail), "projection contains variable zero");

    for (int copies : {15, 16}) {
        Projection mask(2 + 3 * copies);
        Clauses rows;
        for (int i = 0; i < copies; ++i) {
            int a = 2 + i * 3, b = a + 1, x = a + 2;
            mask[x] = 1;
            for (int s = 0; s < 8; ++s)
                rows.push_back({s & 1 ? -a : a, s & 2 ? -b : b, s & 4 ? -1 : 1, x});
        }
        if (copies == 15) {
            check(rows, mask, 1, "hidden roots 16");
        } else {
            Budget budget(default_work_limit);
            std::string info;
            require(!count_projected(mask.size() - 1, rows, mask, budget, info),
                    "Unresolved hidden inputs must cause a decline");
        }
    }
}
} // namespace

int main() {
    cycles();
    choices();
    random_cuts();
    clause_frontier();
    limits();
    std::cout << "checked " << checked << " projected extensions\n";
    return 0;
}
