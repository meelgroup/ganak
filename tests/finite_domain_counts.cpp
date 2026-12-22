// SPDX-License-Identifier: MIT
#include "src/finite_domain/count.hpp"
#include "src/finite_domain/subtotal.hpp"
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

void add_choice(fd::Clauses &cs, const std::vector<int> &row) {
    cs.push_back(row);
    for (size_t i = 0; i < row.size(); ++i)
        for (size_t j = 0; j < i; ++j)
            cs.push_back({-row[i], -row[j]});
}

void choices() {
    // Call the normalized kernel directly so an earlier table success
    // cannot hide a propagation or cache error.
    auto trial = [](unsigned n, const fd::Clauses &cs) {
        fd::Budget budget(1'000'000);
        std::string info;
        return fd::count_choices(n, cs, budget, info);
    };
    fd::Clauses guarded;
    for (int i = 1; i <= 10; i += 3)
        add_choice(guarded, {i, i + 1, i + 2});
    // Picking 1 or 2 leaves the same variables unset. Only 1 requires
    // a witness to the rest of the clause, excluding eight assignments.
    guarded.push_back({-1, 4, 7, 10});
    check(trial(12, guarded) == 73, "side clause missing from memo key");
    guarded.push_back({1, 13});
    check(!trial(13, guarded), "uncovered variable accepted");
    fd::Clauses incomplete;
    add_choice(incomplete, {1, -2, 3});
    incomplete.pop_back();
    check(!trial(3, incomplete), "missing exclusion accepted");

    std::mt19937 rng(37593);
    for (unsigned t = 0; t < 400; ++t) {
        fd::Clauses cs;
        int n = 3 + rng() % 8;
        auto sign = [&](int v) { return rng() % 2 ? v : -v; };
        add_choice(cs, {sign(1), sign(2), sign(3)});
        for (int i = 4; i <= n;) {
            int a = 1 + rng() % (i - 1);
            if (i + 2 <= n && rng() % 3 == 0) {
                add_choice(cs, {sign(i), sign(i + 1), sign(i + 2)});
                i += 3;
            } else if (i + 1 <= n && rng() % 2) {
                add_choice(cs, {sign(a), sign(i), sign(i + 1)});
                i += 2;
            } else {
                int b = a % (i - 1) + 1;
                add_choice(cs, {sign(a), sign(b), sign(i)});
                ++i;
            }
        }
        std::vector<int> vars(n);
        std::iota(vars.begin(), vars.end(), 1);
        for (unsigned i = 0; i < t % 6; ++i) {
            std::shuffle(vars.begin(), vars.end(), rng);
            auto &c = cs.emplace_back();
            int width = 1 + rng() % n;
            for (int j = 0; j < width; ++j) c.push_back(sign(vars[j]));
        }
        std::shuffle(cs.begin(), cs.end(), rng);
        for (auto &row : cs) std::shuffle(row.begin(), row.end(), rng);
        check(trial(n + 1, cs) == brute(n + 1, cs), "overlapping signed choices disagree with brute force");
    }
}

// Tile a line with two colors of monomer and one kind of domino. A domino
// belongs to both adjacent choices. The first tile gives the recurrence.
void dominoes() {
    constexpr int n = 300;
    fd::Clauses cs;
    mpz_class prev = 0, expected = 1;
    for (int i = 0; i < n; ++i) {
        std::vector<int> row = {2 * i + 1, 2 * i + 2};
        if (i) row.push_back(2 * n + i);
        if (i + 1 < n) row.push_back(2 * n + i + 1);
        add_choice(cs, row);
        mpz_class next = 2 * expected + prev;
        prev = expected;
        expected = next;
    }
    cs.front().push_back(1); // duplicate literal
    cs.push_back({3 * n, -3 * n}); // free variable
    expected <<= 1;
    std::string info;
    uint64_t used = 0;
    auto z = fd::count_cnf(3 * n, cs, 10'000'000, info, &used);
    check(z == expected && info.starts_with("choices "), "domino count or choice routing failed");
    uint64_t spent = 0;
    check(!fd::count_cnf(3 * n, cs, used - 1, info, &spent) && spent == used - 1,
          "partial count or wrong budget debit");
}

// For a bijection f modulo n require f(i+j) = f(i)+f(j) whenever i
// and j are distinct and nonzero. Taking j=1 and i=2,...,n-1 forces
// f(2),...,f(n-1),f(0) into an arithmetic progression of step f(1).
// Its n-1 distinct terms imply a step coprime to n. The missing value
// f(2)-f(1) must equal f(1), so f(i) = i*f(1). All units work.
// Put the passive row for f(0) first to exercise the tie breaker.
void conditional_permutations(int n) {
    auto x = [n](int i, int a) {
        int v = 1 + (i % n) * n + a % n;
        return v % 3 ? v : -v;
    };
    fd::Clauses cs;
    for (int i = 0; i < n; ++i) {
        std::vector<int> row, col;
        for (int a = 0; a < n; ++a) {
            row.push_back(x(i, a));
            col.push_back(x(a, i));
        }
        add_choice(cs, row);
        add_choice(cs, col);
    }
    for (int i = 1; i < n; ++i)
        for (int j = 1; j < i; ++j)
            for (int a = 0; a < n; ++a)
                for (int b = 0; b < n; ++b)
                    if (a != b) cs.push_back({-x(i, a), -x(j, b), x(i + j, a + b)});
    unsigned units = 0;
    for (int a = 1; a < n; ++a) units += std::gcd(a, n) == 1;
    fd::Budget budget(50'000'000);
    std::string info;
    check(fd::count_choices(n * n, cs, budget, info) == units, "dense conditional choices miscounted");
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
    coloring();
    choices();
    dominoes();
    conditional_permutations(11);
    conditional_permutations(25);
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
