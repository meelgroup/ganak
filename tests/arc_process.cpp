// SPDX-License-Identifier: MIT
#include "src/direct_count/arc_process.hpp"
#include <iostream>
#include <random>
#include "layered_formula.hpp"

using namespace GanakInt::arc_process;

namespace {
using namespace layered_formula;

// Brute force each labelled Boolean layer. Try all 2^9 edge patterns,
// including incompatible ones, all choices for private actions and all
// initial marks, occupants and guards. Aggregate only equal boundary
// assignments. No symmetry, subset transform or inclusion-exclusion.
Z brute(unsigned steps, unsigned goals) {
    std::vector<unsigned> graphs;
    for (unsigned g = 0; g < (1u << (m * m)); ++g) {
        bool ok = true;
        for (unsigned i = 0; i < m * m; ++i)
            for (unsigned j = 0; j < m * m; ++j)
                if (i != j && i % m == j / m && (g >> i & 1) && (g >> j & 1)) ok = false;
        if (ok) graphs.push_back(g);
    }
    Z total = 0;
    for (unsigned guard = 0; guard < size; ++guard) {
        std::array<std::array<Z, size>, size> states{};
        for (unsigned v = 0; v < size; ++v)
            for (unsigned i = 0; i < m; ++i)
                states[1u << i][v] = 2; // initial summary bit
        for (unsigned t = 0; t < steps; ++t) {
            decltype(states) after{};
            for (unsigned o = 1; o < size; ++o)
                for (auto g : graphs) {
                    unsigned leave = 0, enter = 0;
                    for (unsigned i = 0; i < m; ++i)
                        for (unsigned j = 0; j < m; ++j)
                            if ((o >> i & 1) && (g >> (i * m + j) & 1) &&
                                (i != j || (guard >> i & 1))) {
                                leave |= 1u << i;
                                enter |= 1u << j;
                            }
                    if (leave & enter) continue;
                    for (unsigned a = 0; a < size; ++a)
                        for (unsigned v = 0; v < size; ++v)
                            after[(o & ~leave) | enter][v | enter | (a & o)] += states[o][v];
                }
            states.swap(after);
        }
        for (auto &row : states)
            for (unsigned v = 0; v < size; ++v)
                if ((v & goals) == goals) total += row[v];
    }
    return total;
}

} // namespace

int main() {
    std::mt19937 rng(49701);
    std::map<std::pair<unsigned, unsigned>, Z> oracle;
    for (unsigned trial = 0; trial < 240; ++trial) {
        unsigned steps = 2 + rng() % 3, goals = rng() % size;
        auto id = std::make_pair(steps, goals);
        if (!oracle.count(id)) oracle[id] = brute(steps, goals);
        Formula f(steps, goals, trial & 1, trial & 2);
        unsigned free = rng() % 3;
        f.n += free;
        std::vector<int> p(f.n + 1);
        std::iota(p.begin(), p.end(), 0);
        std::shuffle(p.begin() + 1, p.end(), rng);
        for (int &x : p)
            if (rng() & 1) x = -x;
        for (auto &c : f.rows) {
            for (auto &x : c) x = x > 0 ? p[x] : -p[-x];
            std::shuffle(c.begin(), c.end(), rng);
        }
        std::shuffle(f.rows.begin(), f.rows.end(), rng);
        Budget budget(10000000), tiny(1);
        auto z = count(f.n, f.rows, budget);
        if (!z || *z != (oracle[id] << free) || count(f.n, f.rows, tiny)) {
            std::cerr << "Mismatch on trial " << trial << '\n';
            return 1;
        }
        // An extra unexplained constraint on the initial occupancy.
        f.rows.push_back({p[1]});
        if (count(f.n, f.rows, budget)) return 1;
    }
    std::cout << "240 signed layered CNFs and 240 rejects checked\n";
}
