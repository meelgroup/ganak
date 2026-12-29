// SPDX-License-Identifier: MIT
// Standalone: c++ -std=c++23 -O2 tests/transversal_fuzz.cpp -o fuzz && ./fuzz
#include "../src/direct_count/transversal.hpp"
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>

namespace {
struct Lit {
    int x;
    Lit(int i) : x(i) {}
    unsigned var() const { return std::abs(x) - 1; }
    bool sign() const { return x < 0; }
};
using Formula = std::vector<std::vector<Lit>>;

unsigned brute(unsigned n, const Formula &f) {
    unsigned models = 0;
    for (unsigned s = 0; s < (1u << n); ++s) {
        bool ok = true;
        for (auto &row : f) {
            bool sat = false;
            for (auto l : row) sat |= ((s >> l.var()) & 1u) != l.sign();
            if (!sat) { ok = false; break; }
        }
        models += ok;
    }
    return models;
}
} // namespace

int main() {
    std::mt19937 rng(518327);
    for (int trial = 0; trial < 400; ++trial) {
        // Two copies of an edge or three overlapping triples.
        int k = 3 + rng() % 2, n = k;
        Formula f;
        std::vector<std::vector<Lit>> demand(k);
        for (int i = 0; i < k; ++i) demand[i].push_back(-i - 1);
        for (int e = 0; e < k - 1; ++e) {
            std::vector<Lit> edge;
            for (int j = 1; j <= k; ++j)
                if (k == 3 || j != e + 1) edge.push_back(j);
            f.push_back(edge);
            for (auto i : edge) {
                int y = ++n;
                demand[i.var()].push_back(y);
                std::vector<Lit> gate{y};
                for (auto j : edge) if (j.x != i.x) {
                    f.push_back({-y, -j.x});
                    gate.push_back(j);
                }
                if (rng() % 2) {
                    gate.push_back(-i.x);
                    f.push_back({-y, i});
                }
                f.push_back(gate);
            }
        }
        f.insert(f.end(), demand.begin(), demand.end());
        if (rng() % 2) f.push_back({++n});
        std::vector<int> rename(n);
        std::iota(rename.begin(), rename.end(), 1);
        std::shuffle(rename.begin(), rename.end(), rng);
        for (auto &x : rename) if (rng() % 2) x = -x;
        std::shuffle(f.begin(), f.end(), rng);
        for (auto &row : f) {
            for (auto &l : row) l.x = (l.sign() ? -1 : 1) * rename[l.var()];
            std::shuffle(row.begin(), row.end(), rng);
        }
        for (unsigned step = 0; step < 6; ++step) {
            GanakInt::transversal::Budget b;
            auto got = GanakInt::transversal::count(n, f, b);
            if ((!step && !got) || (got && *got != brute(n, f))) {
                std::fprintf(stderr, "Mismatch at trial %d mutation %u\n", trial, step);
                return 1;
            }
            auto i = rng() % f.size();
            switch (rng() % 4) {
                case 0: f.erase(f.begin() + i); break;
                case 1: f.push_back(f[i]); break;
                case 2: f[i][rng() % f[i].size()].x *= -1; break;
                default: f[i].push_back(1 + rng() % n); break;
            }
        }
    }
    std::puts("400 signed formulas and 2000 mutations OK");
}
