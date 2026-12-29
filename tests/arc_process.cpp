// SPDX-License-Identifier: MIT
#include "src/direct_count/arc_process.hpp"
#include <iostream>
#include <random>

using namespace GanakInt::arc_process;

namespace {
constexpr unsigned m = 3, size = 1u << m;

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

struct Formula {
    int n = 0;
    Clauses rows;
    int fresh() { return ++n; }
    Clause bits(unsigned length) {
        Clause c;
        while (length--) c.push_back(fresh());
        return c;
    }
    int product(const Clause &body) {
        int x = fresh();
        Clause c{x};
        for (int y : body) {
            rows.push_back({-x, y});
            c.push_back(-y);
        }
        rows.push_back(c);
        return x;
    }
    void event(Clause &frame, int gate, const Clause &body, int output) {
        frame.push_back(gate);
        Clause c{output};
        for (int y : body) c.push_back(-y);
        rows.push_back(c);
    }
    Formula(unsigned steps, unsigned goals, bool shared, bool copies) {
        Clause o = bits(m), v = bits(m), h = bits(m * m);
        int g = fresh();
        rows.push_back(o);
        for (unsigned i = 0; i < m; ++i) {
            for (unsigned j = 0; j < i; ++j)
                rows.push_back({-o[i], -o[j]});
            for (unsigned j = 0; j < m; ++j)
                if (i != j) rows.push_back({h[i * m + j]});
        }
        for (unsigned t = 0; t < steps; ++t) {
            Clause x = bits(m), y = bits(m), e = bits(m * m);
            int next = fresh();
            Clause summary{g, -next};
            rows.push_back({-g, next});
            Clauses leave, enter, mark;
            for (unsigned i = 0; i < m; ++i) {
                leave.push_back({-o[i], x[i]});
                enter.push_back({o[i], -x[i]});
                mark.push_back({v[i], -y[i]});
                rows.push_back({-v[i], y[i]});
                Clause body{o[i], fresh()};
                int a = product(body);
                event(summary, a, body, next);
                event(mark[i], shared ? a : product(body), body, y[i]);
            }
            for (unsigned i = 0; i < m; ++i)
                for (unsigned j = 0; j < m; ++j) {
                    unsigned u = i * m + j;
                    for (unsigned k = 0; k < m; ++k)
                        if (i != j || j != k) rows.push_back({-e[u], -e[j * m + k]});
                    Clause body{o[i], h[u], e[u]};
                    int a = product(body);
                    event(leave[i], a, body, -x[i]);
                    event(enter[j], shared ? a : product(body), body, x[j]);
                    event(mark[j], shared ? a : product(body), body, y[j]);
                    if (copies) {
                        int alias = fresh();
                        rows.push_back({-alias, h[u]});
                        rows.push_back({alias, -h[u]});
                        h[u] = alias;
                    }
                }
            rows.push_back(summary);
            for (auto &part : {leave, enter, mark})
                rows.insert(rows.end(), part.begin(), part.end());
            o = x;
            v = y;
            g = next;
        }
        for (unsigned i = 0; i < m; ++i)
            if ((goals >> i) & 1) rows.push_back({v[i]});
    }
};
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
