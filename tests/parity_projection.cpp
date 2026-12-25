// SPDX-License-Identifier: MIT
// Differential checks for hidden variables, overlapping affine images,
// and equivalent encodings. Also run as a separate test without Ganak.
#include "src/direct_count/circuit/image.hpp"
#include "src/direct_count/circuit/inline.hpp"

#include <algorithm>
#include <bit>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>
#include <set>

using namespace GanakInt::circuit;
namespace {
std::mt19937 gen(1234981);
unsigned checked = 0, declined = 0, transformed = 0, failed = 0;

void parity(Formula &f, const Clause &xs, bool rhs) {
    for (unsigned a = 0; a < (1u << xs.size()); ++a) {
        if ((std::popcount(a) & 1) == rhs)
            continue;
        Clause c;
        for (size_t j = 0; j < xs.size(); j++)
            c.push_back((a >> j) & 1 ? -xs[j] : xs[j]);
        f.clauses.push_back(c);
    }
}

unsigned brute(const Formula &f, const Projection &visible) {
    std::set<unsigned> result;
    unsigned mask = 0;
    for (unsigned i = 1; i <= f.n; ++i)
        if (visible[i])
            mask |= 1u << (i - 1);
    for (unsigned v = 0; v < (1u << f.n); ++v) {
        bool ok = true;
        for (const auto &cl : f.clauses) {
            if (std::none_of(cl.begin(), cl.end(),
                             [&](int l) { return bool(v >> (var_of(l) - 1) & 1) == (l > 0); })) {
                ok = false;
                break;
            }
        }
        if (ok)
            result.insert(v & mask);
    }
    return unsigned(result.size());
}

void check(const Formula &f, const Projection &visible, const mpz_class &expected, bool required = false) {
    std::string detail;
    Budget b(default_work_limit);
    auto actual = count_image(f, visible, b, detail);
    if (!actual)
        ++declined;
    else
        ++checked;
    if (actual ? *actual != expected : required) {
        ++failed;
        std::fprintf(stderr, "expected %s got %s (%s)\n", expected.get_str().c_str(),
                     actual ? actual->get_str().c_str() : "declined", detail.c_str());
    }
}

void sample() {
    unsigned n = 4u + unsigned(gen() % 7);
    Formula f{n, {}};
    Projection p(n + 1);
    Clause variables(n);
    std::iota(variables.begin(), variables.end(), 1);
    for (unsigned i = 1; i <= n; ++i)
        p[i] = uint8_t(gen() % 2);
    const unsigned rows = 1 + gen() % 5;
    for (unsigned i = 0; i < rows; ++i) {
        std::shuffle(variables.begin(), variables.end(), gen);
        const auto w = 2 + gen() % (std::min(n, 6u) - 1);
        parity(f, Clause(variables.begin(), variables.begin() + w), gen() % 2);
    }
    const unsigned extra = gen() % 10;
    for (unsigned i = 0; i < extra; i++) {
        Clause c;
        const unsigned k = 1 + gen() % 5;
        for (unsigned j = 0; j < k; j++)
            c.push_back((gen() % 2 ? 1 : -1) * int(1 + gen() % n));
        f.clauses.push_back(c);
    }
    if (gen() % 2)
        f.clauses.push_back(f.clauses[gen() % f.clauses.size()]);
    std::shuffle(f.clauses.begin(), f.clauses.end(), gen);
    for (auto &c : f.clauses)
        std::shuffle(c.begin(), c.end(), gen);
    const unsigned expected = brute(f, p);
    check(f, p, expected);
    // Replace two literals with an OR gate, as either sign of a fresh
    // hidden variable. Clauses can be duplicates or tautologies.
    for (auto &c : f.clauses) {
        if (c.size() < 3 || var_of(c[0]) == var_of(c[1]))
            continue;
        int a = c[0], b = c[1], t = (gen() % 2 ? 1 : -1) * int(++f.n);
        c.erase(c.begin());
        c[0] = t;
        f.clauses.insert(f.clauses.end(), {{-t, a, b}, {t, -a}, {t, -b}});
        p.push_back(0);
        std::shuffle(f.clauses.begin(), f.clauses.end(), gen);
        Budget budget(default_work_limit);
        auto g = inline_disjunction_tree(f.n, f.clauses, budget, &p);
        if (!g || brute(*g, p) != expected) {
            ++failed;
            return;
        }
        ++transformed;
        check(*g, p, expected);
        break;
    }
}

void examples() {
    Formula f{5, {{1, 2}}};
    parity(f, {1, 3, 4}, false);
    parity(f, {2, 4, 5}, false);
    check(f, {0, 0, 0, 1, 0, 1}, 4, true);
    check(f, {0, 0, 0, 1, 1, 1}, 6, true);
    check(f, {0, 1, 1, 1, 1, 1}, 6, true);
    check(f, {0, 0, 0, 0, 0, 0}, 1, true);
    Formula g{140, {}};
    parity(g, {1, 2, 3}, true);
    parity(g, {2, 3, 4}, false);
    Projection p(g.n + 1, 1);
    p[0] = p[2] = p[3] = 0;
    check(g, p, mpz_class(1) << 137, true);
    // Both signs of the same visible root and a visible pin must be
    // counted once. Unused hidden variables never multiply an answer.
    check({8, {{1, -2}, {-1, 2}, {2, 3}, {-2, -3}, {4}}}, {0, 1, 1, 1, 1, 1, 0, 0, 0}, 4, true);
    check({4, {{1}, {-1}}}, {0, 0, 0, 0, 0}, 0, true);
    // Dense parity over local implications. Projection forgets several
    // satisfying extensions. Check both long checks and partial families.
    Formula h{12, {}};
    for (int i = 1; i <= 11; i += 2)
        h.clauses.push_back({i, -(i + 1)});
    parity(h, {1, 3, 5, 7, 9, 11}, true);
    parity(h, {2, 4, 6, 8, 10, 12}, false);
    h.clauses.push_back({-1, 3, 5, 7, 9, 11});
    Projection mask{0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 0};
    check(h, mask, brute(h, mask), true);
}
} // namespace
int main(int argc, char **argv) {
    const int trials = argc == 2 ? std::atoi(argv[1]) : 3000;
    examples();
    for (int i = 0; i < trials; ++i)
        sample();
    std::printf("%u direct counts, %u declines, %u OR substitutions, %u failures\n", checked, declined,
                transformed, failed);
    return failed || checked < 100 || transformed < 100;
}
