// SPDX-License-Identifier: MIT
#include "src/direct_count/arc_conflicts.hpp"
#include <iostream>
#include <numeric>
#include <random>

using namespace GanakInt::arc_conflicts;
using Rational = mpq_class;

static Rational brute(unsigned n, const Clauses &cs, const std::vector<Price> &prices) {
    Rational total = 0;
    for (unsigned a = 0; a < (1u << n); ++a) {
        bool valid = true;
        for (auto &row : cs) {
            bool sat = false;
            for (int x : row)
                sat |= bool((a >> (std::abs(x) - 1)) & 1) == (x > 0);
            if (!sat) {
                valid = false;
                break;
            }
        }
        if (valid) {
            Rational product = 1;
            for (unsigned j = 1; j <= n; ++j)
                product *= prices[j][(a >> (j - 1)) & 1];
            total += product;
        }
    }
    return total;
}

int main() {
    std::mt19937 rng(114578);
    unsigned accepted = 0, rejected = 0;
    for (unsigned trial = 0; trial < 750; ++trial) {
        // Three vertices, with optional arbitrary constraints on one
        // outgoing star and up to four additional Boolean variables.
        unsigned n = 9 + rng() % 5;
        auto arc = [](int i, int j) { return 1 + 3 * i + j; };
        Clauses cs;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    if (i != j || j != k) cs.push_back({-arc(i, j), -arc(j, k)});
        for (int j = 0, size = rng() % 7; j < size; ++j) {
            auto &c = cs.emplace_back();
            for (unsigned y = 0, length = 2 + rng() % 4; y < length; ++y) {
                int x = 1 + int(rng() % (n - 6));
                if (x > 3) x += 6;
                c.push_back(rng() % 2 ? x : -x);
            }
        }
        if (trial % 8 == 0) cs.erase(cs.begin() + rng() % cs.size());
        if (trial % 11 == 0) cs.push_back({1, -8, 3});
        if (trial % 13 == 0) cs[rng() % cs.size()].front() *= -1;
        if (n >= 12 && trial % 4 == 1) {
            cs.push_back({10, 11, 12});
            cs.push_back({-10, -11});
            cs.push_back({-10, -12});
            cs.push_back({-11, -12});
        }
        std::vector<int> p(n + 1);
        std::iota(p.begin(), p.end(), 0);
        std::shuffle(p.begin() + 1, p.end(), rng);
        for (auto &x : p)
            if (rng() & 1) x *= -1;
        for (auto &r : cs) {
            for (auto &x : r) x = x > 0 ? p[x] : -p[-x];
            std::shuffle(r.begin(), r.end(), rng);
        }
        std::shuffle(cs.begin(), cs.end(), rng);
        std::vector<Price> price(n + 1, Price{1, 1});
        if (trial & 1)
            for (auto &pair : price)
                for (auto &q : pair) {
                    q = 1 + int(rng() % 5);
                    q /= 1 + int(rng() % 4);
                }
        Budget budget(10000000);
        const auto z = count(n, cs, trial & 1 ? price : std::vector<Price>{}, budget);
        if (!z) {
            ++rejected;
            continue;
        }
        ++accepted;
        if (*z != brute(n, cs, price)) {
            std::cerr << "Mismatch at trial " << trial << "\n";
            return 1;
        }
        Budget tiny(1);
        if (count(n, cs, price, tiny)) return 1;
    }
    std::cout << accepted << " arc formulas counted, " << rejected << " declined\n";
    return accepted < 300 || rejected < 20;
}
