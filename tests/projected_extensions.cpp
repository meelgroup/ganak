// SPDX-License-Identifier: MIT
#include "src/circuit/projected.hpp"
#include "src/circuit/projected_separators.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <set>

namespace {
using namespace GanakInt::circuit;
std::mt19937 rng(173759);
unsigned checked = 0;

void require(bool ok, const std::string &message) {
    if (!ok) {
        std::cerr << message << '\n';
        std::exit(1);
    }
}

unsigned brute(const Clauses &cs, const Projection &visible) {
    unsigned mask = 0;
    for (unsigned v = 1; v < visible.size(); ++v)
        mask |= unsigned(visible[v]) << (v - 1);
    std::set<unsigned> accepted;
    for (unsigned bits = 0; bits < (1u << (visible.size() - 1)); ++bits) {
        auto satisfied = [bits](const Clause &c) {
            for (int l : c)
                if (bool(bits & (1u << (var_of(l) - 1))) == (l > 0))
                    return true;
            return false;
        };
        if (std::all_of(cs.begin(), cs.end(), satisfied))
            accepted.insert(bits & mask);
    }
    return accepted.size();
}

void scramble(Clauses &rows, Projection &mask) {
    std::vector<int> name(mask.size());
    std::iota(name.begin(), name.end(), 0);
    std::shuffle(name.begin() + 1, name.end(), rng);
    Projection renamed(mask.size());
    for (unsigned v = 1; v < mask.size(); ++v) {
        renamed[name[v]] = mask[v];
        if (rng() & 1)
            name[v] = -name[v];
    }
    mask.swap(renamed);
    for (auto &row : rows) {
        for (int &l : row)
            l = l > 0 ? name[l] : -name[-l];
        std::shuffle(row.begin(), row.end(), rng);
    }
    std::shuffle(rows.begin(), rows.end(), rng);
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
                scramble(rows, mask);
            }
        }
    check({{1, 2}, {-1, 2}, {1, -2}, {-1, -2}}, {0, 0, 0, 1}, 0, "hidden roots");
    // Disconnected hidden-only cycles with several extensions each.
    check({{1, 2}, {-2, 3}, {-3, -1}, {4, 5}, {-5, 6}, {-6, -4}}, {0, 0, 0, 0, 0, 0, 0, 1}, 2,
          "hidden roots");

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
            scramble(rows, mask);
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
        scramble(rows, mask);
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
                scramble(rows, mask);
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
        scramble(rows, mask);
        check_cuts(rows, mask, width);
    }

    Clauses saved{{-11, -12}, {1, -10}, {-3, 10}, {9, -11}, {7, -12, 13}, {5, -12, -13}, {4, 11},
                  {2, 12, -13}, {-2, 12, 13}, {-5, -12, 13}, {-6, -10}, {8, -13}, {-1, 11}, {10, 12}};
    Projection mask(14);
    std::fill(mask.begin() + 1, mask.begin() + 10, 1);
    require(brute(saved, mask) == 80, "Wrong projected regression reference");
    check_cuts(saved, mask, 9);
}

// Each block requires its visible bit and introduces two private hidden
// variables tied to a single common input. The first root is common and
// each block needs another. There is no cut of size four between blocks.
void limits() {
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
    limits();
    std::cout << "checked " << checked << " projected extensions\n";
}
