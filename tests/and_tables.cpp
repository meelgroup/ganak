// SPDX-License-Identifier: MIT
#include "src/circuit/and_tables.hpp"
#include <algorithm>
#include <iostream>
#include <random>
#include <stdexcept>
using namespace GanakInt::circuit;
namespace {
void require(bool ok) {
    if (!ok)
        throw std::logic_error("failed AND table equivalence test");
}
Clause forbid(unsigned n, unsigned mask) {
    Clause c;
    for (unsigned j = 0; j < n; ++j) {
        int x = int(j) + 1;
        c.push_back(mask & (1u << j) ? -x : x);
    }
    return c;
}
bool holds(const Clauses &cs, unsigned bits) {
    for (const auto &c : cs) {
        bool ok = false;
        for (int l : c)
            if (bool(bits & (1u << (var_of(l) - 1))) == (l > 0)) {
                ok = true;
                break;
            }
        if (!ok)
            return false;
    }
    return true;
}
void verify(const Clauses &before, const Clauses &after, unsigned n) {
    for (unsigned bits = 0; bits < (1u << n); ++bits)
        require(holds(before, bits) == holds(after, bits));
}
void check_and_tables() {
    Budget budget(default_work_limit);
    // Enumerate all relations, including every choice of output and signs.
    for (unsigned n : {3u, 4u}) {
        unsigned changed = 0;
        for (unsigned subset = 0; subset < (1u << (1u << n)); ++subset) {
            Clauses cs;
            for (unsigned row = 0; row < (1u << n); ++row)
                if (subset & (1u << row))
                    cs.push_back(forbid(n, row));
            if (auto compact = compress_and_tables(cs, budget)) {
                ++changed;
                require(compact->size() == n);
                verify(cs, *compact, n);
            }
        }
        require(changed == n * (1u << n));
    }
    std::mt19937 gen(37);
    for (unsigned n = 3; n <= 9; ++n)
        for (unsigned rep = 0; rep < 16; ++rep) {
            unsigned target = 1u << (gen() % n);
            unsigned exception = gen() % (1u << n);
            Clauses cs;
            for (unsigned row = 0; row < (1u << n); ++row)
                if (!(row & target)) {
                    auto c = forbid(n, (row ? row | target : row) ^ exception);
                    std::shuffle(c.begin(), c.end(), gen);
                    cs.push_back(std::move(c));
                }
            std::shuffle(cs.begin(), cs.end(), gen);
            cs.push_back({1, -2}); // unrelated clause on the same variables
            auto compact = compress_and_tables(cs, budget);
            require(compact && compact->size() == n + 1);
            verify(cs, *compact, n);
            cs[1] = cs[0]; // duplicated row and one missing assignment
            require(!compress_and_tables(cs, budget));
        }
}
} // namespace
int main() {
    check_and_tables();
    std::cout << "65,792 relations, 112 signed gates, 112 incomplete tables passed\n";
}
