// SPDX-License-Identifier: MIT
// c++ -std=c++23 -O2 tests/path_order_fuzz.cpp -o fuzz -lgmpxx -lgmp && ./fuzz
#include "../src/direct_count/labels/path_order.hpp"
#include <cstdio>
#include <cstdlib>

namespace {
struct Lit {
    int x;
    Lit(int i) : x(i) {}
    unsigned var() const { return std::abs(x) - 1; }
    bool sign() const { return x < 0; }
};
using Formula = std::vector<std::vector<Lit>>;
using namespace GanakInt::labels::path_order;

// Exhaust the CNF itself. Evaluate a clause as soon as its last
// variable has been assigned.
unsigned brute(unsigned n, const Formula &f) {
    std::vector<Formula> end(n);
    for (auto &row : f) {
        unsigned last = 0;
        for (auto l : row) last = std::max(last,l.var());
        end[last].push_back(row);
    }
    auto visit = [&](auto &self, unsigned i, unsigned bits) -> unsigned {
        if (i == n) return 1;
        unsigned total = 0;
        for (unsigned value : {0,1}) {
            unsigned state = bits | (value << i);
            bool ok = true;
            for (auto &row : end[i]) {
                bool sat = false;
                for (auto l : row) sat |= ((state >> l.var()) & 1u) != l.sign();
                if (!sat) { ok = false; break; }
            }
            if (ok) total += self(self,i+1,state);
        }
        return total;
    };
    return visit(visit,0,0);
}

bool trial(std::mt19937 &rng, unsigned t) {
    unsigned q = 5, n = 0;
    int x[5][5]{}, p[5][5]{};
    for (unsigned i = 0; i < q; ++i) for (unsigned j = i+1; j < q; ++j) {
        if (j == i+1 || i == 1 || j == 1 || rng()%2) x[i][j] = x[j][i] = ++n;
        p[i][j] = ++n;
        p[j][i] = -p[i][j];
    }
    Formula f;
    for (unsigned i = 0; i < q; ++i) {
        unsigned need = (i == 0 || i+1 == q) ? 1 : 2;
        std::vector<int> incident;
        for (unsigned j = 0; j < q; ++j) if (x[i][j]) incident.push_back(x[i][j]);
        for (unsigned mask = 1; mask < (1u << incident.size()); ++mask) {
            unsigned k = std::popcount(mask);
            for (int sign : {1,-1}) {
                if (k != (sign == 1 ? incident.size()-need+1 : need+1)) continue;
                f.emplace_back();
                for (unsigned a = 0; a < incident.size(); ++a)
                    if ((mask >> a)&1) f.back().push_back(sign * incident[a]);
            }
        }
        for (unsigned j = i+1; j < q; ++j) {
            if (x[i][j]) for (unsigned k = 0; k < q; ++k) if (k != i && k != j) {
                f.push_back({-x[i][j],p[i][k],-p[j][k]});
                f.push_back({-x[i][j],-p[i][k],p[j][k]});
            }
            if (t % 3 && (i == 0 || j+1 == q) && rng()%2) f.push_back({p[i][j]});
            if (t % 4 < 2) for (unsigned k = j+1; k < q; ++k) {
                f.push_back({p[i][j],p[j][k],p[k][i]});
                f.push_back({p[j][i],p[k][j],p[i][k]});
            }
        }
    }
    std::vector<int> names(n);
    std::iota(names.begin(),names.end(),1);
    std::shuffle(names.begin(),names.end(),rng);
    for (auto &v : names) if (rng()%2) v = -v;
    for (auto &row : f) {
        for (auto &l : row) l.x = (l.sign() ? -1 : 1) * names[l.var()];
        std::shuffle(row.begin(),row.end(),rng);
    }
    std::shuffle(f.begin(),f.end(),rng);
    for (unsigned step = 0; step < 6; ++step) {
        Budget b(10000000);
        auto z = count(n,f,b);
        if ((!step && !z) || (z && *z != brute(n,f))) return false;
        auto k = rng()%f.size();
        switch (rng()%5) {
            case 0: f.erase(f.begin()+k); break;
            case 1: f.push_back(f[k]); break;
            case 2: f[k][rng()%f[k].size()].x *= -1; break;
            case 3: f[k].push_back(1 + rng()%n); break;
            default: f[k][0].x = 1 + rng()%n; break;
        }
    }
    return true;
}

bool direct(std::mt19937 &rng) {
    Graph g;
    g.n = 4 + rng()%7;
    g.start = 0;
    g.finish = g.n-1;
    g.directions = 1;
    g.neighbours.resize(g.n);
    for (unsigned i = 0; i < g.n; ++i) for (unsigned j = 0; j < i; ++j)
        if (rng()%2) { g.neighbours[i] |= vertex(j); g.neighbours[j] |= vertex(i); }
    auto walk = [&](auto &self, unsigned i, V remaining) -> unsigned {
        if (i == g.finish) return !remaining;
        unsigned total = 0;
        for (V t = remaining & g.neighbours[i]; t; t &= t-1)
            total += self(self,std::countr_zero(t),remaining ^ (t&-t));
        return total;
    };
    Budget budget(10000000);
    return Search(g,budget).count() == walk(walk,0,vertex(g.n)-2);
}
} // namespace

int main() {
    std::mt19937 rng(32007);
    for (unsigned i = 0; i < 300; ++i) if (!trial(rng,i) || !direct(rng)) {
        std::fprintf(stderr,"Mismatch at trial %u\n",i);
        return 1;
    }
    std::puts("300 signed guarded systems, 1500 mutations and 300 graphs OK");
}
