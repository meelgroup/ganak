// SPDX-License-Identifier: MIT
// The star counter against brute force and closed forms.
#include "src/direct_count/star/count.hpp"

#include <algorithm>
#include <functional>
#include <iostream>
#include <random>
#include <stdexcept>

namespace {
using GanakInt::circuit::Clause;
using GanakInt::circuit::Clauses;
using GanakInt::circuit::Projection;
namespace star = GanakInt::star;

constexpr uint64_t work = 2'000'000'000, product_work = 20'000'000'000;

void check(bool ok, const std::string &message) {
    if (!ok) throw std::runtime_error(message);
}

std::string dump(unsigned n, const Clauses &rows, const Projection *visible) {
    std::string s = "p cnf " + std::to_string(n) + " " + std::to_string(rows.size()) + "\n";
    if (visible) {
        s += "c p show";
        for (unsigned v = 1; v <= n; ++v)
            if ((*visible)[v]) s += " " + std::to_string(v);
        s += " 0\n";
    }
    for (const auto &r : rows) {
        for (int l : r) s += std::to_string(l) + " ";
        s += "0\n";
    }
    return s;
}

// Distinct restrictions of the models to the visible variables.
mpz_class oracle(unsigned n, const Clauses &rows, const Projection *visible) {
    check(n <= 20, "oracle bound");
    uint32_t mask = 0;
    for (unsigned v = 1; v <= n; ++v)
        if (!visible || (*visible)[v]) mask |= 1u << (v - 1);
    std::vector<bool> seen(size_t(1) << n);
    unsigned long count = 0;
    for (uint32_t m = 0; m < (1u << n); ++m) {
        if (seen[m & mask]) continue;
        bool ok = true;
        for (const auto &row : rows) {
            bool sat = false;
            for (int x : row) sat |= ((m >> (std::abs(x) - 1)) & 1u) == unsigned(x > 0);
            if (!sat) {
                ok = false;
                break;
            }
        }
        if (!ok) continue;
        seen[m & mask] = true;
        ++count;
    }
    return mpz_class(count);
}

Clause random_clause(std::mt19937 &rng, const std::vector<unsigned> &pool, unsigned width) {
    Clause c;
    for (unsigned k = 0; k < width; ++k) {
        const unsigned v = pool[rng() % pool.size()];
        c.push_back(rng() % 2 ? int(v) : -int(v));
    }
    return c;
}

// Any set of visible variables is a valid separator of any CNF.
void given_separators(std::mt19937 &rng, unsigned rounds) {
    for (unsigned round = 0; round < rounds; ++round) {
        const unsigned n = 2 + rng() % 12;
        std::vector<unsigned> all;
        for (unsigned v = 1; v <= n; ++v) all.push_back(v);
        Clauses rows;
        const unsigned m = rng() % (2 * n + 2);
        for (unsigned i = 0; i < m; ++i) rows.push_back(random_clause(rng, all, 1 + rng() % 4));
        if (rng() % 8 == 0) rows.push_back({});
        const bool projected = rng() % 2;
        Projection visible(n + 1, 1);
        if (projected)
            for (unsigned v = 1; v <= n; ++v) visible[v] = rng() % 3 != 0;
        std::vector<unsigned> separator;
        for (unsigned v = 1; v <= n; ++v)
            if (visible[v] && rng() % 3 == 0) separator.push_back(v);
        std::string detail;
        const auto got = star::count_with_separator(n, rows, projected ? &visible : nullptr, separator, work,
                                                    product_work, detail);
        const mpz_class want = oracle(n, rows, projected ? &visible : nullptr);
        check(got.has_value(), "declined with a given separator (" + detail + ")\n" +
                                   dump(n, rows, projected ? &visible : nullptr));
        check(*got == want, "given separator: got " + got->get_str() + ", want " + want.get_str() + "\n" +
                                dump(n, rows, projected ? &visible : nullptr));
    }
}

// A centre and several leaves that share only the centre. The search has to
// find a separator by itself; whatever it answers must be the count.
unsigned stars(std::mt19937 &rng, unsigned rounds) {
    unsigned counted = 0;
    for (unsigned round = 0; round < rounds; ++round) {
        const unsigned centre = 1 + rng() % 3, leaves = 2 + rng() % 3;
        unsigned n = centre;
        Clauses rows;
        std::vector<unsigned> mid;
        for (unsigned v = 1; v <= centre; ++v) mid.push_back(v);
        Projection visible(1, 0);
        visible.resize(centre + 1, 1);
        const bool projected = rng() % 2;
        for (unsigned l = 0; l < leaves && n < 15; ++l) {
            const unsigned size = 2 + rng() % 3;
            std::vector<unsigned> own;
            for (unsigned k = 0; k < size; ++k) {
                own.push_back(++n);
                visible.push_back(!projected || rng() % 2);
            }
            // A chain keeps the leaf connected; the rest is random.
            for (unsigned k = 0; k + 1 < size; ++k) rows.push_back(random_clause(rng, {own[k], own[k + 1]}, 2));
            auto pool = own;
            pool.insert(pool.end(), mid.begin(), mid.end());
            for (unsigned k = 0; k < size + 2; ++k) rows.push_back(random_clause(rng, pool, 2 + rng() % 2));
            for (unsigned v : mid) rows.push_back({rng() % 2 ? int(v) : -int(v), rng() % 2 ? int(own[0]) : -int(own[0])});
        }
        if (rng() % 4 == 0) rows.push_back(random_clause(rng, mid, 2));
        std::shuffle(rows.begin(), rows.end(), rng);
        std::string detail;
        const auto got = star::count(n, rows, projected ? &visible : nullptr, work, product_work, detail);
        if (!got) continue;
        ++counted;
        const mpz_class want = oracle(n, rows, projected ? &visible : nullptr);
        check(*got == want, "star: got " + got->get_str() + ", want " + want.get_str() + " (" + detail + ")\n" +
                                dump(n, rows, projected ? &visible : nullptr));
    }
    return counted;
}

// out = f(inputs) as clauses, one per row of the truth table.
void gate(Clauses &rows, int out, const std::vector<int> &inputs, const std::function<bool(unsigned)> &f) {
    for (unsigned m = 0; m < (1u << inputs.size()); ++m) {
        Clause c;
        for (size_t i = 0; i < inputs.size(); ++i) c.push_back((m >> i) & 1 ? -inputs[i] : inputs[i]);
        c.push_back(f(m) ? out : -out);
        rows.push_back(c);
    }
}

// Leaves m_i = min(x, y_i) over `bits`-bit unsigned words, with y_i hidden.
// The shown count is the sum over x of (x+1)^leaves; with everything shown
// it is 2^(bits * (leaves + 1)).
void minima(unsigned bits, unsigned leaves, std::mt19937 &rng) {
    unsigned n = bits;
    Clauses rows;
    Projection visible(bits + 1, 1);
    auto fresh = [&](bool shown) {
        visible.push_back(shown);
        return int(++n);
    };
    for (unsigned l = 0; l < leaves; ++l) {
        std::vector<int> y, m, less;
        for (unsigned j = 0; j < bits; ++j) y.push_back(fresh(false));
        for (unsigned j = 0; j < bits; ++j) m.push_back(fresh(true));
        for (unsigned j = 0; j < bits; ++j) {
            less.push_back(fresh(false));
            const int x = int(j + 1);
            if (j == 0)
                gate(rows, less[j], {x, y[j]}, [](unsigned v) { return !(v & 1) && (v & 2); });
            else
                gate(rows, less[j], {x, y[j], less[j - 1]}, [](unsigned v) {
                    const bool a = v & 1, b = v & 2, before = v & 4;
                    return (!a && b) || (a == b && before);
                });
        }
        for (unsigned j = 0; j < bits; ++j)
            gate(rows, m[j], {less[bits - 1], int(j + 1), y[j]},
                 [](unsigned v) { return (v & 1) ? bool(v & 2) : bool(v & 4); });
    }
    mpz_class want = 0;
    for (unsigned long x = 0; x < (1ul << bits); ++x) {
        mpz_class term;
        mpz_ui_pow_ui(term.get_mpz_t(), x + 1, leaves);
        want += term;
    }
    std::shuffle(rows.begin(), rows.end(), rng);
    std::string detail;
    star::Stats stats;
    auto got = star::count(n, rows, &visible, work, product_work, detail, &stats);
    check(got.has_value(), "minima declined: " + detail);
    check(*got == want, "minima: got " + got->get_str() + ", want " + want.get_str());
    check(stats.separator == bits && stats.product_rank <= leaves + 1, "minima: " + detail);
    got = star::count(n, rows, nullptr, work, product_work, detail, &stats);
    check(got.has_value(), "full minima declined: " + detail);
    check(*got == mpz_class(1) << (bits * (leaves + 1)), "full minima: got " + got->get_str());
}

void corner_cases() {
    Clauses zero{{1}, {-1}};
    for (auto &row : zero) for (int i = 2; i <= 62; ++i) row.push_back(i);
    for (int i = 63; i <= 123; ++i) zero.push_back({1, i});
    std::string detail;
    check(star::count(123, zero, nullptr, work, product_work, detail) == (mpz_class(1) << 122) - 1, "zero residue");
    const Projection some{0, 1, 0, 1};
    check(star::count(3, {}, nullptr, work, product_work, detail) == mpz_class(8), "no clauses");
    check(star::count(3, {}, &some, work, product_work, detail) == mpz_class(4), "no clauses, projected");
    check(star::count(3, {{1}, {-1}}, nullptr, work, product_work, detail) == mpz_class(0), "contradiction");
    check(star::count(3, {{1}, {-1, 2}}, nullptr, work, product_work, detail) == mpz_class(2), "units");
    check(!star::count(2, {{1, 2}}, nullptr, work, product_work, detail), "nothing to separate");
    check(!star::count(6, {{1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 6}}, nullptr, 3, product_work, detail) &&
              detail.rfind("work limit in ", 0) == 0,
          "work limit");
}
} // namespace

int main(int argc, char **argv) try {
    const unsigned rounds = argc > 1 ? unsigned(std::stoul(argv[1])) : 3000;
    std::mt19937 rng(argc > 2 ? unsigned(std::stoul(argv[2])) : 1);
    corner_cases();
    given_separators(rng, rounds);
    const unsigned counted = stars(rng, rounds);
    check(counted * 4 >= rounds, "the separator search found too few stars: " + std::to_string(counted));
    minima(4, 3, rng);
    minima(6, 5, rng);
    minima(10, 9, rng);
    std::cout << "star counts: " << rounds << " given separators, " << counted << " of " << rounds
              << " stars found and counted, closed forms agree" << std::endl;
    return 0;
} catch (const std::exception &e) {
    std::cerr << "FAILED: " << e.what() << std::endl;
    return 1;
}
