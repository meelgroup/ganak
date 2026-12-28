// SPDX-License-Identifier: MIT
#include "src/direct_count/labels/anchored.hpp"
#include "src/direct_count/labels/comparisons.hpp"
#include "src/direct_count/labels/decode.hpp"
#include "src/direct_count/labels/histogram.hpp"
#include "src/direct_count/circuit/simplify.hpp"

#include <map>
#include <stdexcept>
#include <source_location>
#include <iostream>
#include <random>

using namespace GanakInt;
using namespace GanakInt::labels;
using circuit::Budget;
using circuit::Clauses;

namespace {
void verify(bool ok, std::source_location where = std::source_location::current()) {
    if (!ok) throw std::runtime_error("label test failed at line " + std::to_string(where.line()));
}

Problem all(unsigned n, unsigned q, bool single) {
    return {q, std::vector<std::vector<unsigned>>(n), std::vector(n, std::vector<uint8_t>(q, 1)),
            std::vector<uint8_t>(n, single)};
}

void edge(Problem &p, unsigned i, unsigned j) {
    p.neighbors[i].push_back(j);
    p.neighbors[j].push_back(i);
}

Clauses encode(const Problem &p) {
    Clauses cnf;
    auto cell = [&](unsigned i, unsigned j) { return int(1 + i * p.q + j); };
    for (unsigned i = 0; i < p.neighbors.size(); ++i) {
        circuit::Clause cover;
        for (unsigned j = 0; j < p.q; ++j) {
            if (p.eligible[i][j]) cover.push_back(cell(i, j));
            if (p.tight[i])
                for (unsigned k = 0; k < j; ++k) cnf.push_back({-cell(i, j), -cell(i, k)});
            for (auto k : p.neighbors[i])
                if (k < i) cnf.push_back({-cell(i, j), -cell(k, j)});
        }
        cnf.push_back(cover);
    }
    return cnf;
}

void shuffle(Clauses &rows, unsigned n, std::mt19937 &rng) {
    std::vector<int> rename(n);
    std::iota(rename.begin(), rename.end(), 1);
    std::shuffle(rename.begin(), rename.end(), rng);
    for (int &v : rename)
        if (rng() % 2) v = -v;
    for (auto &row : rows) {
        std::shuffle(row.begin(), row.end(), rng);
        for (int &x : row) x = x > 0 ? rename[x - 1] : -rename[-x - 1];
    }
    std::shuffle(rows.begin(), rows.end(), rng);
}

unsigned brute(const Clauses &rows, unsigned n) {
    unsigned result = 0;
    for (unsigned x = 0; x < (1u << n); ++x) {
        bool ok = true;
        for (const auto &row : rows) {
            bool hit = false;
            for (int lit : row) hit |= ((x >> (std::abs(lit) - 1)) & 1) == unsigned(lit > 0);
            if (!hit) {
                ok = false;
                break;
            }
        }
        result += ok;
    }
    return result;
}

// Each 2x2 checkerboard is forbidden. The row sets of a legal matrix
// form a chain by inclusion. This family uses neither lattice dimensions
// nor any distinguished sign convention.
Clauses rectangles(int m, int n) {
    Clauses rows;
    auto cell = [&](int i, int j) { return 1 + i * n + j; };
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < i; ++j)
            for (int a = 0; a < n; ++a)
                for (int b = 0; b < a; ++b) {
                    rows.push_back({cell(i, a), cell(j, b), -cell(i, b), -cell(j, a)});
                    rows.push_back({-cell(i, a), -cell(j, b), cell(i, b), cell(j, a)});
                }
    return rows;
}

// The pairs in one bucket agree in intersection and union. Any two
// of them give a complementary clause pair on four distinct variables.
Clauses cube(unsigned n) {
    std::map<std::pair<unsigned, unsigned>, std::vector<std::pair<int, int>>> buckets;
    Clauses out;
    for (unsigned i = 0; i < n; ++i)
        for (unsigned j = 0; j < i; ++j) {
            auto &pairs = buckets[{i & j, i | j}];
            int x = int(i + 1), y = int(j + 1);
            for (auto [a, b] : pairs) {
                out.push_back({x, y, -a, -b});
                out.push_back({-x, -y, a, b});
            }
            pairs.emplace_back(x, y);
        }
    return out;
}

void comparison_tests() {
    std::mt19937 rng(54103);
    std::string detail;
    auto count = [&](unsigned n, const Clauses &cs, uint64_t limit = 10000000) {
        return circuit::with_budget(limit, detail, nullptr,
                                    [&](Budget &b) { return comparisons::count(n, cs, b, detail); });
    };
    // All nonempty subsets of the eight sign patterns modulo reversal.
    // Allow duplicates and free variables. Break symmetries with pins
    // and binary implications before comparing against enumeration.
    for (unsigned mask = 1; mask < 256; ++mask) {
        Clauses cs;
        for (int k = 0; k < 8; ++k)
            if (mask & (1u << k)) {
                circuit::Clause row{1, 2, 3, 4};
                for (int j = 0; j < 3; ++j)
                    if (k & (1 << j)) row[j] = -row[j];
                cs.push_back(row);
                for (auto &x : row) x = -x;
                cs.push_back(row);
            }
        cs.push_back(cs.front());
        if (mask % 3 == 0) cs.push_back({-1});
        if (mask % 5 == 0) cs.push_back({2, 3});
        shuffle(cs, 6, rng);
        auto z = count(6, cs);
        if (z) verify(*z == brute(cs, 6));
    }
    for (int k = 0; k < 80; ++k) {
        auto rows = rectangles(3, 3);
        if (k % 2) rows.push_back({1, -3});
        if (k % 3) rows.push_back({4});
        shuffle(rows, 9, rng);
        verify(count(9, rows) == brute(rows, 9));
    }
    // Signed alias of a variable used on only one occurrence. The
    // equivalence must be proved before restoring the missing pair.
    auto aliases = cube(8);
    int original = aliases.front()[0];
    aliases.front()[0] = -9;
    aliases.push_back({original, 9});
    aliases.push_back({-original, -9});
    Budget alias_work(1'000'000);
    verify(labels::count(9, aliases, alias_work, detail) == brute(aliases, 9));

    auto broken = cube(8);
    broken.pop_back();
    verify(!count(8, broken));
    verify(!count(4, {{1, 2, 3, 3}, {-1, -2, -3, -3}}));
    verify(!count(4, {{1, 2, 3, 5}, {-1, -2, -3, -5}}));
    verify(!count(4, {{1, 2, 3, 0}, {-1, -2, -3, 0}}));

    auto cs = cube(16);
    auto expected = brute(cs, 16);
    for (unsigned i = 0; i < 8; ++i) {
        shuffle(cs, 16, rng);
        verify(count(16, cs) == expected);
    }
    auto large = cube(128);
    shuffle(large, 128, rng);
    Budget work(2000000000);
    auto result = labels::count(128, large, work, detail);
    verify(result && *result == mpz_class("8378070864"));
    verify(detail.find("signed comparisons") != std::string::npos);
    Budget shortfall(work.used() - 1);
    try {
        verify(!labels::count(128, large, shortfall, detail));
    } catch (const circuit::OutOfBudget &) {
    }
    // Tautological binary clauses permit a free variable to take both
    // values. Completely absent variables are factored out in one shift.
    auto small = cube(4);
    small.push_back({5, -5});
    verify(count(130, small) == (mpz_class(14) << 126));
}

void check(Clauses rows, unsigned n, bool required, std::mt19937 &rng) {
    std::string detail;
    Budget b(10000000);
    auto z = labels::count(n, rows, b, detail);
    if (required) verify(z.has_value());
    if (z) verify(*z == brute(rows, n));
    unsigned i = rng() % rows.size();
    if (rng() % 2)
        rows.erase(rows.begin() + i);
    else if (!rows[i].empty())
        rows[i][0] *= -1;
    auto mutated = labels::count(n, rows, b, detail);
    if (mutated) verify(*mutated == brute(rows, n));
}

void random_tests() {
    std::mt19937 rng(62049);
    for (unsigned trial = 0; trial < 1600; ++trial) {
        unsigned n = 1 + rng() % 4, q = 1 + rng() % 4;
        Problem p = all(n, q, false);
        bool full = q >= 3 && trial % 4 == 0;
        for (unsigned i = 0; i < n; ++i) {
            p.tight[i] = rng() % 2;
            if (!full)
                for (auto &v : p.eligible[i]) v = rng() % 2;
            for (unsigned j = 0; j < i; ++j)
                if (rng() % 2) edge(p, i, j);
        }
        auto rows = encode(p);
        Budget b(10000000);
        std::string detail;
        unsigned expected = brute(rows, n * q);
        verify(histogram(p, b, detail) == expected);
        verify(count_decoded(p, b, detail) == expected);
        shuffle(rows, n * q, rng);
        check(rows, n * q, full, rng);
    }

    for (unsigned trial = 0; trial < 200; ++trial) {
        unsigned n = 3 + rng() % 4;
        Clauses rows;
        for (unsigned i = 1; i < n; ++i)
            for (unsigned j = 0; j < i; ++j) {
                if (j + 1 != i && rng() % 2) continue;
                for (int a : {-1, 1})
                    for (int b : {-1, 1})
                        rows.push_back(
                            {a * int(i + 1), b * int(i + 1 + n), a * int(j + 1), b * int(j + 1 + n)});
            }
        shuffle(rows, 2 * n, rng);
        Budget budget(1000000);
        std::string detail;
        auto z = labels::binary::count(2 * n, rows, budget, detail);
        verify(z && *z == brute(rows, 2 * n));
        check(rows, 2 * n, true, rng);
    }
}

void signed_copies() {
    std::mt19937 rng(392541);
    auto p = all(3, 3, true);
    edge(p, 0, 1);
    edge(p, 1, 2);
    // Each copy can be complemented. Preserve the 3 * 2 * 2 paths.
    for (unsigned trial = 0; trial < 80; ++trial) {
        Clauses rows = encode(p);
        // Three negations make variable 12 the complement of old.
        const auto i = rng() % rows.size();
        int last = rows[i].front();
        rows[i].front() = -12;
        for (int v = 10; v <= 12; ++v) {
            rows.push_back({last, v});
            rows.push_back({-last, -v});
            last = v;
        }
        shuffle(rows, 12, rng);
        Budget b(1'000'000);
        std::string info;
        auto z = labels::count(12, rows, b, info);
        verify(z && *z == 12 && *z == brute(rows, 12));
        rows.pop_back();
        z = labels::count(12, rows, b, info);
        if (z) verify(*z == brute(rows, 12));
    }

    // A copy pair alone leaves one free bit, not zero or two.
    Budget b(10000);
    auto f = circuit::coalesce_aliases(2, {{1, -2}, {-1, 2}}, b);
    verify(f && f->n == 1 && f->clauses.empty());
    verify(!circuit::coalesce_aliases(2, {{1, -2}}, b));
    verify(!circuit::coalesce_aliases(2, {{1, -2}, {-1, 2}, {1, 2}, {-1, -2}}, b));
}

void binary_components() {
    // Two disjoint triangles each admit 4*3*2 assignments. The remaining
    // bits have no clauses. Exercise every word of the bitset as well.
    for (unsigned n : {6, 66, 132, 192}) {
        Clauses rows;
        mpz_class answer = 4;
        for (unsigned base = 0; base < n; base += 3) {
            for (int i = base + 1; i < int(base + 4); ++i)
                for (int j = base + 1; j < i; ++j)
                    for (int a : {-1, 1})
                        for (int b : {-1, 1})
                            rows.push_back({a * i, b * (i + int(n)), a * j, b * (j + int(n))});
            answer *= 24;
        }
        Budget budget(10000000);
        std::string detail;
        unsigned vars = 2 * n + (n < 192 ? 2 : 0);
        if (n == 192) answer /= 4;
        verify(labels::count(vars, rows, budget, detail) == answer);
        rows.front()[0] *= -1;
        verify(!labels::binary::count(vars, rows, budget, detail));
    }
}

void stress() {
    Budget b(3000000000);
    std::string detail;
    auto p = all(615, 474, true);
    for (unsigned i = 1; i < p.neighbors.size(); ++i) edge(p, i - 1, i);
    mpz_class answer;
    mpz_ui_pow_ui(answer.get_mpz_t(), 473, 614);
    answer *= 474;
    verify(histogram(p, b, detail) == answer);
    std::cout << detail << '\n';
    for (unsigned q : {49, 80, 474}) {
        p = all(12, q, false);
        for (unsigned i = 0; i < 12; ++i)
            for (unsigned j = 0; j < i; ++j) edge(p, i, j);
        unsigned eligible = q / 2;
        for (unsigned j = eligible; j < q; ++j) p.eligible[5][j] = 0;
        // Exclude empty regular rows and assignments missing the special list.
        mpz_class total = 0, c = 1, all_ways, fail, rest;
        for (unsigned j = 0; j <= 11; ++j) {
            mpz_ui_pow_ui(all_ways.get_mpz_t(), 13 - j, q);
            mpz_ui_pow_ui(fail.get_mpz_t(), 12 - j, eligible);
            mpz_ui_pow_ui(rest.get_mpz_t(), 13 - j, q - eligible);
            total += c * (all_ways - fail * rest);
            c = -c * (11 - j) / (j + 1);
        }
        verify(histogram(p, b, detail) == total);
        std::cout << detail << '\n';
    }
    p.neighbors[0].clear();
    verify(!count_decoded(p, b, detail));
    p = all(1, 1025, false);
    verify(!count_decoded(p, b, detail));
    Budget tiny(1);
    try {
        count_decoded(all(8, 3, false), tiny, detail);
        verify(false);
    } catch (const circuit::OutOfBudget &) {
    }
    verify(tiny.remaining() == 0);
}
} // namespace

namespace permutation_tests {
namespace rel = relations::detail;
using circuit::Budget;
using circuit::Clauses;

static void orders(std::mt19937 &rng) {
    for (unsigned trial = 0; trial < 150; ++trial) {
        unsigned q = 3 + rng() % 5, n = q * q;
        std::vector<int> v(n);
        std::iota(v.begin(), v.end(), 1);
        std::shuffle(v.begin(), v.end(), rng);
        for (auto &x : v)
            if (rng() % 2) x = -x;
        Clauses rows;
        for (unsigned i = 0; i < q; ++i) {
            rows.emplace_back(v.begin() + q * i, v.begin() + q * (i + 1));
            rows.emplace_back();
            for (unsigned j = 0; j < q; ++j) rows.back().push_back(v[j * q + i]);
            for (unsigned x = 0; x < q; ++x)
                for (unsigned y = 0; y < x; ++y) {
                    rows.push_back({-v[i * q + x], -v[i * q + y]});
                    rows.push_back({-v[x * q + i], -v[y * q + i]});
                }
        }
        std::vector<std::pair<unsigned, unsigned>> before;
        for (unsigned i = 0; i < q; ++i)
            for (unsigned j = 0; j < i; ++j)
                if (rng() % 4 == 0 || i == 1) {
                    auto a = i, b = j;
                    if (rng() % 2) std::swap(a, b);
                    before.emplace_back(a, b);
                    for (unsigned x = 0; x < q; ++x)
                        for (unsigned y = 0; y < x; ++y) rows.push_back({-v[a * q + x], -v[b * q + y]});
                }
        std::vector<unsigned> perm(q);
        std::iota(perm.begin(), perm.end(), 0u);
        unsigned expected = 0;
        do {
            bool ok = true;
            for (auto [i, j] : before) ok &= perm[i] < perm[j];
            expected += ok;
        } while (std::next_permutation(perm.begin(), perm.end()));
        std::string detail;
        Budget b(10000000);
        auto missing = rows.back();
        rows.pop_back();
        verify(!labels::order::count(n, rows, b, detail));
        rows.push_back(missing);
        std::shuffle(rows.begin(), rows.end(), rng);
        for (auto &row : rows) std::shuffle(row.begin(), row.end(), rng);
        verify(labels::order::count(n, rows, b, detail) == expected);
    }
}

// Independent oracle for mixed nested permutation rules.
static void permutations(std::mt19937 &rng) {
    for (unsigned t = 0; t < 300; ++t) {
        unsigned q = 2 + rng() % 6;
        rel::List names(q);
        std::iota(names.begin(), names.end(), 0u);
        rel::Rules rules;
        for (unsigned i = 0; i < 9; ++i)
            rules.push_back({1 + rng() % rel::full(q), rel::full(1 + rng() % q), rel::Mode(rng() % 3)});
        mpz_class expected = 0;
        do {
            mpz_class product = 1;
            for (auto r : rules) {
                unsigned hits = 0, choices = 0;
                for (unsigned j = 0; j < q; ++j)
                    if (r.slots & rel::bit(j)) {
                        ++choices;
                        hits += !!(r.eligible & rel::bit(names[j]));
                    }
                if (r.mode == rel::Mode::Fixed) product *= (hits > 0);
                if (r.mode == rel::Mode::Singleton) product *= hits;
                if (r.mode == rel::Mode::Subset) product *= (1u << choices) - (1u << (choices - hits));
            }
            expected += product;
        } while (std::next_permutation(names.begin(), names.end()));
        Budget b(10000000);
        rel::Work w{b, b.remaining()};
        verify(labels::anchor::price(q, rules, w) == expected);
    }
}

struct RawLit {
    int x;
    unsigned var() const { return std::abs(x) - 1; }
    bool sign() const { return x < 0; }
};

#if defined(__SIZEOF_INT128__)
// Independently enumerate Latin squares with the first row fixed.
static void partitions(std::mt19937 &rng) {
    for (unsigned q : {3, 4, 5, 6}) {
        unsigned n = q * q;
        std::vector<std::vector<unsigned>> prior(n);
        for (unsigned i = 0; i < n; ++i)
            for (unsigned j = 0; j < i; ++j) {
                unsigned r = i / q, s = j / q, x = i % q, y = j % q;
                if (r == s || x == y || (q >= 5 && r / 2 == s / 2 && x / 2 == y / 2)) prior[i].push_back(j);
            }
        std::vector<unsigned> color(n, 0);
        auto visit = [&](auto &&self, unsigned i) -> unsigned {
            if (i == n) return 1;
            unsigned ban = 0, ways = 0;
            for (auto v : prior[i]) ban |= 1u << color[v];
            for (unsigned x = 0; x < q; ++x)
                if (!(ban & (1u << x)) && (i >= q || i == x)) {
                    color[i] = x;
                    ways += self(self, i + 1);
                }
            return ways;
        };
        mpz_class answer = visit(visit, 0);
        for (unsigned i = 2; i <= q; ++i) answer *= i;
        std::vector<int> perm(n * q);
        std::iota(perm.begin(), perm.end(), 1);
        std::shuffle(perm.begin(), perm.end(), rng);
        for (auto &x : perm)
            if (rng() % 2) x = -x;
        Clauses rows;
        for (unsigned i = 0; i < n; ++i) {
            rows.emplace_back(perm.begin() + q * i, perm.begin() + q * (i + 1));
            for (unsigned v : prior[i])
                for (unsigned j = 0; j < q; ++j) rows.push_back({-perm[q * i + j], -perm[q * v + j]});
        }
        std::shuffle(rows.begin(), rows.end(), rng);
        std::string detail;
        Budget b(100000000);
        verify(labels::count(n * q, rows, b, detail) == answer);
        verify(detail.find("orbit factors") != std::string::npos);
    }
}
#endif

void checks() {
    std::mt19937 rng(11483);
    permutations(rng);
    orders(rng);
#if defined(__SIZEOF_INT128__)
    partitions(rng);
#endif
    std::string detail;
    for (unsigned trial = 0; trial < 240; ++trial) {
        unsigned q = 3, m = 3 + trial % 3, n = m * q;
        std::vector<int> v(n);
        std::iota(v.begin(), v.end(), 1);
        bool shuffle = trial % 2;
        if (shuffle) std::shuffle(v.begin(), v.end(), rng);
        for (auto &x : v)
            if (rng() % 2) x = -x;
        Clauses rows;
        for (unsigned i = 0; i < m; ++i) {
            unsigned k = shuffle || i >= 2 ? q : 1 + rng() % q;
            rows.emplace_back(v.begin() + q * i, v.begin() + q * i + k);
            if (rng() % 2)
                for (unsigned a = 0; a < q; ++a)
                    for (unsigned b = a + 1; b < q; ++b) rows.push_back({-v[q * i + a], -v[q * i + b]});
            for (unsigned j = 0; j < i; ++j)
                if (i < q || rng() % 2)
                    for (unsigned a = 0; a < q; ++a) rows.push_back({-v[q * i + a], -v[q * j + a]});
        }
        std::shuffle(rows.begin(), rows.end(), rng);
        for (auto &row : rows) std::shuffle(row.begin(), row.end(), rng);
        Budget b(10000000);
        auto answer = labels::count(n, rows, b, detail);
        verify(answer && *answer == brute(rows, n));
        Budget shortfall(b.used() - 1);
        try {
            verify(!labels::count(n, rows, shortfall, detail));
        } catch (const circuit::OutOfBudget &) {
        }
        auto &row = rows[rng() % rows.size()];
        row.front() = -row.front();
        if (auto changed = labels::count(n, rows, b, detail)) verify(*changed == brute(rows, n));
    }

    // One missing exclusion cannot be replaced by a duplicate.
    std::vector<std::vector<RawLit>> raw{{{1}, {2}, {3}}, {{4}, {5}, {6}}, {{7}, {8}, {9}}};
    for (int i = 1; i <= 3; ++i)
        for (int j = i + 3; j <= 9; j += 3) raw.push_back({{-i}, {-j}});
    for (int i = 4; i <= 6; ++i) raw.push_back({{-i}, {-i - 3}});
    Budget b(10000000);
    verify(labels::count_raw(9, raw, b, detail) == 6);
    raw.back() = raw[3];
    verify(!labels::decode(9, raw, b));
    verify(!labels::decode(9, Clauses{{0}}, b));
    verify(!labels::decode(9, Clauses{{-10}}, b));
    verify(!labels::decode(9, Clauses{{}}, b));
    std::cout << "signed label grids and deadline permutations passed\n";
}
} // namespace permutation_tests

int main() {
    comparison_tests();
    permutation_tests::checks();
    signed_copies();
    binary_components();
    random_tests();
    stress();
    std::cout << "label tests passed\n";
}
