// SPDX-License-Identifier: MIT
// Standalone: c++ -std=c++23 -O2 tests/upsets_fuzz.cpp -o fuzz -lgmpxx -lgmp && ./fuzz
#include "../src/direct_count/upsets.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>

namespace {
struct Lit {
    int x;
    Lit(int i) : x(i) {}
    unsigned var() const { return std::abs(x) - 1; }
    bool sign() const { return x < 0; }
};
using Formula = std::vector<std::vector<Lit>>;

// Enumerate satisfying prefixes, evaluating each clause as soon as its
// last variable is assigned. Small non-Boolean products fit as well.
uint64_t brute(unsigned n, const Formula &f) {
    std::vector<Formula> end(n);
    for (auto &row : f) {
        unsigned last = 0;
        for (auto l : row) last = std::max(last, l.var());
        end[last].push_back(row);
    }
    auto dfs = [&](auto &self, unsigned i, uint64_t s) -> uint64_t {
        if (i == n) return 1;
        uint64_t result = 0;
        for (unsigned value : {0,1}) {
            auto t = s | (uint64_t(value) << i);
            bool ok = true;
            for (auto &row : end[i]) {
                bool sat = false;
                for (auto l : row) sat |= ((t >> l.var()) & 1u) != l.sign();
                if (!sat) { ok = false; break; }
            }
            if (ok) result += self(self, i + 1, t);
        }
        return result;
    };
    return dfs(dfs, 0, 0);
}

Formula product(unsigned base, unsigned axes, bool fork) {
    Formula result;
    for (unsigned i = 0; i < (1u << axes); ++i)
        for (unsigned j = 0; j < base; ++j) {
            unsigned x = base * i + j + 1;
            for (unsigned k = 1; k < (1u << axes); k *= 2)
                if (!(k & i)) result.push_back({-int(x), int(x + k * base)});
            if (j) result.push_back({-int(x - (fork ? j : 1)), int(x)});
        }
    return result;
}
} // namespace

int main() {
    using namespace GanakInt;
    std::mt19937 rng(91452);
    for (unsigned trial = 0; trial < 240; ++trial) {
        unsigned base = 1 + trial % 3, n = base * 8;
        auto f = product(base, 3, rng() % 2);
        // Add arbitrary redundant transitive edges.
        for (unsigned i = 0; i < n; ++i) {
            auto a = f[rng() % f.size()], b = f[rng() % f.size()];
            if (a[1].x == -b[0].x) f.push_back({a[0], b[1]});
        }
        std::vector<int> rename(n);
        std::iota(rename.begin(), rename.end(), 1);
        std::shuffle(rename.begin(), rename.end(), rng);
        for (auto &x : rename) if (rng() % 2) x = -x;
        std::shuffle(f.begin(), f.end(), rng);
        for (auto &row : f) {
            for (auto &l : row) l.x = (l.sign() ? -1 : 1) * rename[l.var()];
            std::shuffle(row.begin(), row.end(), rng);
        }
        for (unsigned i = 0; i < 6; ++i) {
            circuit::Budget budget(1'000'000);
            auto z = upsets::count(n, f, budget);
            if ((!i && !z) || (z && *z != circuit::integer(brute(n, f)))) {
                std::fprintf(stderr, "Mismatch at trial %u mutation %u\n", trial, i);
                return 1;
            }
            auto k = rng() % f.size();
            switch (rng() % 5) {
                case 0: f.erase(f.begin() + k); break;
                case 1: f.push_back(f[k]); break;
                case 2: f[k][rng() % f[k].size()].x *= -1; break;
                case 3: f[k].push_back(1 + rng() % n); break;
                default: f[k][0].x = 1 + rng() % n; break;
            }
        }
    }
    // Exercise larger orbits and nontrivial zeta transforms.
    uint64_t expected[] = {7581, 7828354, 2414682040998ULL};
    for (unsigned d = 5; d <= 7; ++d) {
        auto f = product(1, d, false);
        circuit::Budget budget(1'000'000'000), tiny(32);
        auto z = upsets::count(1u << d, f, budget);
        if (!z || *z != circuit::integer(expected[d - 5]) || upsets::count(1u << d, f, tiny)) return 1;
    }
    std::puts("240 signed products and 1200 mutations OK");
}
