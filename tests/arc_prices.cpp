// SPDX-License-Identifier: MIT
#include "src/direct_count/arc_prices.hpp"
#include "layered_formula.hpp"
#include <iostream>
#include <random>

using namespace layered_formula;
using namespace GanakInt::arc_prices;

namespace {
// Exhaust every assignment to arcs, buttons, guards, and initial
// bits. Construct the uniquely determined wire values and multiply
// prices on the original variables, including all helper copies.
Z exhaustive(const Formula &f, const std::vector<Pair> &p) {
    auto price = [&](const Clause &bits, unsigned value) {
        Z w = 1;
        for (unsigned i = 0; i < bits.size(); ++i) w *= p[bits[i]][value >> i & 1];
        return w;
    };
    std::vector<unsigned> graphs;
    for (unsigned graph = 0; graph < (1u << (m*m)); ++graph) {
        bool ok = true;
        for (unsigned i = 0; i < m*m; ++i)
            for (unsigned j = 0; j < m*m; ++j)
                if (i != j && i % m == j / m && (graph >> i & 1) && (graph >> j & 1)) ok = false;
        if (ok) graphs.push_back(graph);
    }
    Z total = 0;
    for (unsigned h = 0; h < size; ++h) {
        unsigned enabled = 0;
        for (unsigned i = 0; i < m*m; ++i)
            if (i / m != i % m || (h >> (i / m) & 1)) enabled |= 1u << i;
        Z guards = 1;
        for (const auto &g : f.guards) guards *= price(g, enabled);
        std::array<std::array<Pair, size>, size> states{};
        for (unsigned o = 1; o < size; o <<= 1)
            for (auto &row : states[o]) row = {guards, guards};
        for (const auto &l : f.layers) {
            for (unsigned o = 1; o < size; ++o)
                for (unsigned v = 0; v < size; ++v)
                    for (unsigned g : {0, 1})
                        states[o][v][g] *= price(l.o, o) * price(l.marks, v) * p[l.summary][g];
            if (l.edges.empty()) break;
            decltype(states) after{};
            for (unsigned o = 1; o < size; ++o)
                for (unsigned graph : graphs) {
                    unsigned leave = 0, enter = 0;
                    Z weight = price(l.edges, graph);
                    for (unsigned i = 0; i < m*m; ++i) {
                        bool active = ((graph & enabled) >> i & 1) && (o >> (i / m) & 1);
                        if (active) {
                            leave |= 1u << (i / m);
                            enter |= 1u << (i % m);
                        }
                        for (int x : l.events[m+i]) weight *= p[x][active];
                    }
                    if (leave & enter) continue;
                    for (unsigned a = 0; a < size; ++a) {
                        Z w = price(l.buttons, a) * weight;
                        for (unsigned i = 0; i < m; ++i)
                            for (int x : l.events[i]) w *= p[x][(o & a) >> i & 1];
                        for (unsigned v = 0; v < size; ++v)
                            for (unsigned g : {0, 1})
                                after[(o & ~leave) | enter][v | enter | (a & o)][g || (a & o)] +=
                                    states[o][v][g] * w;
                    }
                }
            states.swap(after);
        }
        for (auto &r : states)
            for (auto &s : r) total += s[0] + s[1];
    }
    return total;
}
}

int main() {
    std::mt19937 rng(98261);
    for (unsigned trial = 0; trial < 80; ++trial) {
        unsigned steps = 2 + (trial / 4) % 2;
        Formula f(steps, 0, trial & 1, trial & 2);
        int original = f.n;
        f.n += rng() % 3;
        std::vector<int> perm(f.n + 1);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin() + 1, perm.end(), rng);
        std::vector<Pair> raw(f.n + 1);
        std::vector<Price> weights(f.n + 1);
        Z denominator = 1;
        for (int i = 1; i <= f.n; ++i) {
            if (rng() & 1) perm[i] *= -1;
            for (int j : {0, 1}) {
                Z w = 1 + rng() % 6;
                raw[i][j] = w;
                weights[std::abs(perm[i])][j ^ (perm[i] < 0)] = mpq_class(w, 7);
            }
            denominator *= 7;
        }
        Z exact = exhaustive(f, raw);
        for (int i = original + 1; i <= f.n; ++i) exact *= raw[i][0] + raw[i][1];
        mpq_class reference(exact, denominator);
        reference.canonicalize();
        for (auto &row : f.rows) {
            for (int &x : row) x = x < 0 ? -perm[-x] : perm[x];
            std::shuffle(row.begin(), row.end(), rng);
        }
        std::shuffle(f.rows.begin(), f.rows.end(), rng);
        Budget b(10000000), tiny(1);
        auto answer = count(f.n, f.rows, weights, b);
        if (!answer || *answer != reference || count(f.n, f.rows, weights, tiny)) {
            std::cerr << "wrong result at trial " << trial << '\n';
            return 1;
        }
        f.rows.push_back({perm[1]});
        if (count(f.n, f.rows, weights, b)) return 1;
    }
    std::cout << "80 weighted labelled layers and 80 rejects checked\n";
}
