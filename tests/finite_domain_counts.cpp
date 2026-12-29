// SPDX-License-Identifier: MIT
#include "src/direct_count/finite_domain/count.hpp"
#include "src/direct_count/finite_domain/dynamic.hpp"
#include "src/direct_count/finite_domain/subtotal.hpp"
#include <algorithm>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>

namespace fd = GanakInt::finite_domain;

namespace {

void check(bool valid, const char *message) {
    if (!valid)
        throw std::runtime_error(message);
}

unsigned brute(unsigned n, const fd::Clauses &clauses) {
    unsigned count = 0;
    for (unsigned assignment = 0; assignment < (1u << n); ++assignment) {
        const auto satisfies = [&](const auto &clause) {
            return std::any_of(clause.begin(), clause.end(), [&](int literal) {
                return bool(assignment & (1u << (std::abs(literal) - 1))) == (literal > 0);
            });
        };
        count += std::all_of(clauses.begin(), clauses.end(), satisfies);
    }
    return count;
}

fd::Result try_count(unsigned n, const fd::Clauses &clauses) {
    std::string detail;
    return fd::count_cnf(n, clauses, 1000000000, detail);
}

void random_lifts() {
    std::mt19937 rng(81621);
    unsigned accepted = 0;
    // Test a mixture of asymmetric binary relations and clauses that cross
    // three label groups. A fresh signed variable permutation preserves the
    // expected model count and exercises scope and literal-order guesses.
    for (unsigned trial = 0; trial < 400; ++trial) {
        const unsigned n = 9 + rng() % 3;
        fd::Clauses formula;
        for (int first : {1, 4, 7}) {
            formula.push_back({first, first + 1, first + 2});
            for (int x = first; x < first + 3; ++x)
                for (int y = x + 1; y < first + 3; ++y)
                    formula.push_back({-x, -y});
        }
        for (unsigned j = 0, m = rng() % 15; j < m; ++j) {
            const unsigned v = rng() % n + 1, w = rng() % n + 1, x = rng() % n + 1;
            const auto phase = [&](unsigned id) { return rng() % 2 ? int(id) : -int(id); };
            if (j % 4 == 0)
                formula.push_back({phase(v), phase(w), phase(x)});
            else
                formula.push_back({phase(v), phase(w)});
        }
        if (trial % 8 == 0)
            formula.push_back({});
        const auto expected = brute(n, formula);
        std::vector<int> permutation(n);
        std::iota(permutation.begin(), permutation.end(), 1);
        std::shuffle(permutation.begin(), permutation.end(), rng);
        for (auto &index : permutation)
            if (rng() % 2)
                index = -index;
        for (auto &row : formula) {
            for (int &v : row)
                v = (v > 0 ? 1 : -1) * permutation[std::abs(v) - 1];
            std::shuffle(row.begin(), row.end(), rng);
        }
        std::shuffle(formula.begin(), formula.end(), rng);
        if (const auto actual = try_count(n, formula)) {
            check(*actual == expected, "lift disagrees with exhaustive Boolean counting");
            ++accepted;
        }
    }
    check(accepted >= 350, "too few finite-domain lifts completed");
}

// One-hot encoding: variable u * colors + c + 1 says vertex u has color c.
fd::Clauses one_hot_coloring(unsigned n, unsigned colors, const std::vector<std::pair<unsigned, unsigned>> &edges) {
    const auto var = [&](unsigned u, unsigned c) { return int(u * colors + c + 1); };
    fd::Clauses formula;
    for (unsigned u = 0; u < n; ++u) {
        std::vector<int> some;
        for (unsigned c = 0; c < colors; ++c) {
            some.push_back(var(u, c));
            for (unsigned d = c + 1; d < colors; ++d)
                formula.push_back({-var(u, c), -var(u, d)});
        }
        formula.push_back(std::move(some));
    }
    for (auto [u, v] : edges)
        for (unsigned c = 0; c < colors; ++c)
            formula.push_back({-var(u, c), -var(v, c)});
    return formula;
}

void coloring() {
    std::mt19937 rng(182973);
    for (unsigned trial = 0; trial < 240; ++trial) {
        // Up to six colors, so that the label orbits vary. Odd trials contain
        // a triangle, sparse trials split into components during the search.
        const unsigned n = 3 + rng() % 5, colors = 3 + rng() % 4;
        const bool sparse = trial % 4 >= 2;
        std::vector<std::pair<unsigned, unsigned>> edges;
        for (unsigned u = 0; u < n; ++u)
            for (unsigned v = u + 1; v < n; ++v)
                if ((trial % 2 && v < 3) || rng() % 3 > unsigned(sparse))
                    edges.emplace_back(u, v);
        std::vector<unsigned> assignment(n);
        unsigned expected = 0;
        const auto visit = [&](auto &&recurse, unsigned u) -> void {
            if (u == n) {
                for (auto [a, b] : edges)
                    if (assignment[a] == assignment[b])
                        return;
                ++expected;
                return;
            }
            for (unsigned label = 0; label < colors; ++label) {
                assignment[u] = label;
                recurse(recurse, u + 1);
            }
        };
        visit(visit, 0);
        const auto answer = try_count(n * colors, one_hot_coloring(n, colors, edges));
        check(answer && *answer == expected, "coloring count disagrees with labelled enumeration");
    }
    const auto independent = one_hot_coloring(200, 4, {});
    const mpz_class expected = mpz_class(1) << 400;
    check(try_count(800, independent) == expected, "wide coloring count was narrowed");
    std::string ignored;
    check(!fd::count_cnf(800, independent, 100, ignored), "exhausted budget returned a count");
}

// Three domains on a triangle, with optional extra restrictions. Try a
// random signed variable permutation even for domains wider than a word.
fd::Clauses triangle(int q, int kind, int &n) {
    const int bits = kind == 0 ? q : kind == 1 ? q - 1 : std::bit_width(unsigned(q - 1));
    n = 3 * bits;
    fd::Clauses rows;
    auto exclude = [&](int v, int k) {
        std::vector<int> row;
        int offset = v * bits;
        if (kind == 0) row.push_back(-offset - k - 1);
        else if (kind == 1) {
            if (k) row.push_back(offset + k);
            if (k < bits) row.push_back(-offset - k - 1);
        } else {
            for (int j = 0; j < bits; ++j)
                row.push_back(((k >> j) & 1 ? -1 : 1) * (offset + j + 1));
        }
        return row;
    };
    for (int v = 0; v < 3; ++v) {
        int base = v * bits;
        if (kind == 0) {
            std::vector<int> row(bits);
            std::iota(row.begin(), row.end(), base + 1);
            rows.push_back(row);
            for (int x : row)
                for (int y : row)
                    if (x < y) rows.push_back({-x, -y});
        } else if (kind == 1) {
            for (int x = base + 1; x < base + bits; ++x) rows.push_back({-x, x + 1});
        } else {
            for (int k = q; k < (1 << bits); ++k) rows.push_back(exclude(v, k));
        }
        for (int k = 0; k < q; ++k) {
            auto a = exclude(v, k), b = exclude((v + 1) % 3, k);
            a.insert(a.end(), b.begin(), b.end());
            rows.push_back(a);
        }
    }
    return rows;
}

void dynamic_lifts() {
    std::mt19937 rng(456);
    for (int kind = 0; kind < 3; ++kind)
        for (int trial = 0; trial < 102; ++trial) {
            int n, q = trial == 101 ? 129 : trial == 100 ? 65 : 3 + trial % 2;
            auto rows = triangle(q, kind, n);
            if (trial < 100) {
                if (trial % 3 == 1) rows.erase(rows.begin() + rng() % rows.size());
                if (trial % 3 == 2) {
                    const int x = 1 + rng() % n, y = 1 + rng() % n;
                    if (x != y) rows.push_back({x, -y});
                }
            }
            std::vector<int> perm(n), marks(n + 1);
            std::iota(perm.begin(), perm.end(), 1);
            std::shuffle(perm.begin(), perm.end(), rng);
            for (int &x : perm)
                if (rng() & 1) x = -x;
            std::shuffle(rows.begin(), rows.end(), rng);
            for (auto &row : rows) {
                for (int &x : row) x = (x > 0 ? 1 : -1) * perm[std::abs(x) - 1];
                std::shuffle(row.begin(), row.end(), rng);
                check(GanakInt::circuit::normalize_clause(row, marks), "unexpected tautology");
            }
            fd::Budget budget(100000000);
            std::string info;
            auto answer = fd::dynamic::count(n, rows, budget, info);
            if (trial % 3 == 0 || q > 64) check(bool(answer), "dynamic triangle declined");
            if (answer) {
                const unsigned expected = q > 64 ? unsigned(q * (q - 1) * (q - 2)) : brute(n, rows);
                check(*answer == expected, "dynamic miscount");
                if (q > 64) check(try_count(n, rows) == answer, "wide integration failed");
            }
        }
}
void many_irrelevant_pairs() {
    // All non-constant threshold assignments are excluded twice. Every
    // pair of blocks also has a positive row, leaving only all true.
    constexpr int width = 64, blocks = 17, n = width * blocks;
    fd::Clauses rows;
    for (int i = 1; i < n; ++i) {
        rows.push_back({-i, i + 1});
        if (i + 1 < n) {
            rows.push_back({i, -(i + 1), n});
            rows.push_back({i, -(i + 1), -n});
        } else {
            rows.push_back({1, i, -n});
            rows.push_back({-1, i, -n});
        }
    }
    for (int a = 0; a < blocks; ++a)
        for (int b = a + 1; b < blocks; ++b) {
            fd::dynamic::Row row;
            for (int group : {a, b})
                for (int j = 1; j <= width; ++j) row.push_back(group * width + j);
            rows.push_back(std::move(row));
        }
    fd::Budget budget(100000000);
    fd::dynamic::Decoder decoder(n, rows, budget, fd::dynamic::Encoding::order);
    decoder.order(2);
    check(decoder.sizes == fd::dynamic::Row{n + 1}, "irrelevant pairs hid an order chain");
    check(fd::dynamic::Tables(decoder).count() == 1, "order exclusions changed");
}

void subtotals() {
    const fd::Word max = ~fd::Word(0);
    fd::Subtotal sum = max - 1;
    sum.add(1);
    check(sum.integer() == GanakInt::circuit::integer(max), "subtotal changed below the word limit");
    sum.add(1);
    check(sum.integer() == GanakInt::circuit::integer(max) + 1, "subtotal addition overflowed");
    fd::Subtotal copies = max / 2;
    copies.add(fd::Subtotal(max / 2), 3);
    check(copies.integer() == GanakInt::circuit::integer(max / 2) * 4, "subtotal copies overflowed");
    fd::Subtotal product = fd::Word(1) << 40;
    product.multiply(fd::Word(1) << 40);
    check(product.integer() == mpz_class(1) << 80, "subtotal product overflowed");
    product.multiply(fd::Word(0));
    check(product.zero(), "zero product kept a value");
}

} // namespace

int main() try {
    random_lifts();
    dynamic_lifts();
    many_irrelevant_pairs();
    coloring();
    subtotals();
    // Two three-label groups, with 91 additional Boolean variables.
    const fd::Clauses two_rows = {{1, 2, 3}, {4, 5, 6}, {-1, -2}, {-1, -3},   {-2, -3},
                                  {-4, -5},  {-4, -6},  {-5, -6}, {1, -1, 90}};
    const mpz_class expected = mpz_class(9) << 91;
    check(try_count(97, two_rows) == expected, "free variables or tautology miscounted");
    check(try_count(2, {{}}) == 0, "empty clause lost");
    check(try_count(0, {}) == 1, "empty formula miscounted");
    check(!try_count(2, {{3}}), "out-of-range literal accepted");
    std::string ignored;
    check(!fd::count_cnf(97, two_rows, 0, ignored), "budget ignored");
    std::cout << "Finite-domain and coloring counts match exhaustive checks\n";
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
