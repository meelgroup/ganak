// SPDX-License-Identifier: MIT
// c++ -std=c++23 -O2 tests/cover_diagram_fuzz.cpp -o fuzz -lgmpxx -lgmp && ./fuzz
#include "../src/direct_count/cover_diagram.hpp"
#include <cstdio>
#include <cstdlib>
#include <numeric>

namespace {
struct Lit {
    int x;
    Lit(int i) : x(i) {}
    unsigned var() const { return std::abs(x) - 1; }
    bool sign() const { return x < 0; }
};
using Formula = std::vector<std::vector<Lit>>;
using namespace GanakInt;

uint64_t brute(unsigned n, const Formula &f) {
    std::vector<Formula> end(n);
    for (auto &row : f) {
        unsigned last = 0;
        for (auto l : row) last = std::max(last, l.var());
        end[last].push_back(row);
    }
    auto visit = [&](auto &self, unsigned i, uint64_t bits) -> uint64_t {
        if (i == n) return 1;
        uint64_t result = 0;
        for (unsigned value : {0,1}) {
            auto state = bits | (uint64_t(value) << i);
            bool ok = true;
            for (auto &row : end[i]) {
                bool sat = false;
                for (auto l : row) sat |= ((state >> l.var()) & 1u) != l.sign();
                if (!sat) { ok = false; break; }
            }
            if (ok) result += self(self, i+1, state);
        }
        return result;
    };
    return visit(visit, 0, 0);
}

bool signed_encoding(std::mt19937 &rng, unsigned trial) {
    int n = 5;
    std::vector<std::vector<int>> edges{{1,2,3}, {1,2,4,5}};
    if (trial % 2) edges.push_back({2,3,5});
    if (trial % 3 == 0) edges.push_back({1,++n});
    if (trial % 5 == 0) { edges.push_back({n+1,n+2}); n += 2; }
    std::vector<int> degree(n+1);
    for (auto &e : edges) for (int v : e) ++degree[v];
    std::vector<std::vector<Lit>> demands(n+1);
    Formula f;
    for (auto &e : edges) {
        f.emplace_back(e.begin(),e.end());
        for (int v : e) {
            if (degree[v] == 1) {
                for (int u : e) if (u != v) f.push_back({-v,-u});
                continue;
            }
            int y = ++n;
            auto &d = demands[v];
            if (d.empty()) d.push_back(-v);
            d.push_back(y);
            if (e.size() == 2 && rng() % 2) d.push_back(-e.back());
            std::vector<Lit> gate{y};
            for (int u : e) if (u != v) {
                gate.push_back(u);
                f.push_back({-u,-y});
            }
            if (trial % 4 == 1) gate.push_back(-v);
            if (trial % 4 == 1 || rng() % 2) f.push_back({-y,v});
            f.push_back(gate);
        }
    }
    for (auto &d : demands) if (!d.empty()) f.push_back(d);
    if (rng() % 2) f.push_back({++n});
    std::vector<int> names(n);
    std::iota(names.begin(), names.end(), 1);
    std::shuffle(names.begin(), names.end(), rng);
    for (auto &x : names) if (rng() % 2) x = -x;
    for (auto &row : f) {
        for (auto &l : row) l.x = (l.sign() ? -1 : 1) * names[l.var()];
        std::shuffle(row.begin(), row.end(), rng);
    }
    std::shuffle(f.begin(),f.end(),rng);
    for (unsigned step = 0; step < 8; ++step) {
        circuit::Budget budget(1'000'000);
        auto z = cover_diagram::count(n,f,budget);
        if ((!step && !z) || (z && *z != circuit::integer(brute(n,f)))) {
            std::fprintf(stderr,"Trial %u mutation %u\n",trial,step);
            return false;
        }
        auto k = rng() % f.size();
        switch (rng() % 5) {
            case 0: f.erase(f.begin()+k); break;
            case 1: f.push_back(f[k]); break;
            case 2: f[k][rng() % f[k].size()].x *= -1; break;
            case 3: f[k].push_back(1 + rng() % n); break;
            default: f[k][0].x = 1 + rng() % n; break;
        }
    }
    return true;
}

bool random_groups(std::mt19937 &rng) {
    using namespace cover_diagram;
    unsigned n = 1 + rng() % 12;
    std::vector<Group> g;
    Mask all = 0;
    for (unsigned j = 0; j < n; ++j) {
        Mask edges = 0;
        for (unsigned k = 0; k < 10; ++k)
            if (rng() % 4 == 0) edges |= bit(k + 63);
        edges |= bit(rng() % 10);
        g.push_back({edges,1u + unsigned(rng() % 4096)});
        all |= edges;
    }
    mpz_class expected = 0;
    for (unsigned s = 1; s < (1u << n); ++s) {
        Mask once = 0, many = 0;
        for (unsigned j = 0; j < n; ++j) if (s & (1u << j)) {
            many |= once & g[j].incidence;
            once |= g[j].incidence;
        }
        if (once != all) continue;
        mpz_class term = 1;
        for (unsigned j = 0; j < n; ++j) if (s & (1u << j)) {
            if (!(g[j].incidence & ~many)) { term = 0; break; }
            term *= g[j].multiplicity;
        }
        expected += term;
    }
    Budget b(10000000);
    order(g,b);
    return Diagram(g,all,b,1u << 14).count(all) == expected;
}
bool random_paths(std::mt19937 &rng, unsigned trial, unsigned &recovered) {
    using namespace cover_diagram;
    const unsigned n = 4 + rng() % 8;
    Cluster graph;
    graph.adjacent.resize(n);
    for (unsigned i = 0; i < n; ++i) for (unsigned j = 0; j < i; ++j) {
        if (rng() % 3) continue;
        graph.adjacent[i] |= bit(j);
        graph.adjacent[j] |= bit(i);
    }
    std::vector<Triple> paths;
    for (unsigned i = 0; i < n; ++i) for (unsigned j = 0; j < i; ++j)
        for (unsigned k = 0; k < j; ++k) {
            unsigned count = bool(graph.adjacent[i] & bit(j)) + bool(graph.adjacent[i] & bit(k))
                           + bool(graph.adjacent[j] & bit(k));
            if (count == 2) paths.push_back({k,j,i});
        }
    auto brute_paths = [&] {
        unsigned answer = 0;
        for (unsigned s = 0; s < (1u << n); ++s) {
            bool valid = true;
            unsigned forced = s;
            for (auto [x,y,z] : paths) {
                unsigned t = (1u << x) | (1u << y) | (1u << z);
                if ((s&t) == t) { valid = false; break; }
                if (std::popcount(s&t) == 2) forced |= t;
            }
            if (valid && forced == (1u << n)-1) ++answer;
        }
        return answer;
    };
    Budget budget(10000000);
    if (graph.visit(bit(n)-1,0,0,0,budget) != brute_paths()) return false;
    if (trial % 2 && !paths.empty()) paths.erase(paths.begin() + (rng()%paths.size()));
    auto changed = paths;
    auto z = Cluster().count(changed,budget);
    if (z && !paths.empty()) ++recovered;
    return !z || *z == brute_paths();
}

// Exercise the sparse decoder as well as tiny exhaustive graph tests.
// Build a signed private-edge formula and verify the fully recovered
// triple system before the heuristic graph reconstruction is tried.
bool sparse_encoding(std::mt19937 &rng) {
    using namespace cover_diagram;
    unsigned n = 17;
    std::vector<Triple> edges;
    for (unsigned i = 1; i <= 16; ++i) for (unsigned j = 1; j < i; ++j)
        for (unsigned k = 1; k < j; ++k)
            if (rng() % 2) edges.push_back({k,j,i});
    edges.push_back({1,2,17});
    std::sort(edges.begin(),edges.end());
    Formula f;
    std::vector<std::vector<Lit>> demands(n+1);
    for (auto e : edges) {
        f.emplace_back(e.begin(),e.end());
        for (unsigned i : e) {
            if (i == 17) {
                for (auto j : e) if (j != i) f.push_back({-int(i),-int(j)});
                continue;
            }
            int y = ++n;
            auto &d = demands[i];
            if (d.empty()) d.push_back(-int(i));
            d.push_back(y);
            std::vector<Lit> gate{y};
            for (unsigned j : e) if (j != i) {
                gate.push_back(j);
                f.push_back({-int(j),-y});
            }
            if (rng() % 2) {
                gate.push_back(-int(i));
                f.push_back({-y,int(i)});
            }
            f.push_back(gate);
        }
    }
    for (auto &row : demands) if (!row.empty()) f.push_back(row);
    std::vector<int> sign(n);
    for (int &s : sign) s = rng() % 2 ? 1 : -1;
    for (auto &row : f) {
        for (auto &l : row) l.x *= sign[l.var()];
        std::shuffle(row.begin(),row.end(),rng);
    }
    std::shuffle(f.begin(),f.end(),rng);
    std::vector<Triple> got;
    std::vector<Group> groups;
    Mask all = 0;
    Budget budget(10000000);
    return decode(n,f,groups,all,got,budget) && got == edges;
}
} // namespace

int main() {
    std::mt19937 rng(364159);
    for (unsigned t = 0; t < 300; ++t)
        if (!signed_encoding(rng,t) || !random_groups(rng)) return 1;
    unsigned recovered = 0;
    for (unsigned t = 0; t < 1200; ++t) if (!random_paths(rng,t,recovered)) return 1;
    if (!recovered) return 1;
    for (unsigned t = 0; t < 25; ++t) if (!sparse_encoding(rng)) return 1;
    std::puts("300 signed covers, 2100 mutations, 300 diagrams, 1200 graphs and 25 sparse encodings OK");
    return 0;
}
