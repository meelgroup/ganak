// SPDX-License-Identifier: MIT
// c++ -std=c++23 -O2 tests/weighted_order_fuzz.cpp -o fuzz -lgmpxx -lgmp && ./fuzz
#include "../src/direct_count/labels/weighted_order.hpp"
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
using namespace GanakInt::labels::weighted_order;

Result brute(unsigned n, const Formula &f, const std::vector<Price> &prices) {
    Result out{0,false};
    std::vector<Formula> end(n);
    for (auto &row : f) {
        unsigned last = 0;
        for (auto l : row) last = std::max(last, l.var());
        end[last].push_back(row);
    }
    auto visit = [&](auto &self, unsigned i, uint64_t bits) -> void {
        if (i == n) {
            mpq_class product = 1;
            for (auto [v,p,m] : prices) product *= (bits >> v) & 1 ? *p : *m;
            out.weight += product;
            out.satisfiable = true;
            return;
        }
        for (unsigned value : {0,1}) {
            auto state = bits | (uint64_t(value) << i);
            bool ok = true;
            for (auto &row : end[i]) {
                bool sat = false;
                for (auto l : row) sat |= ((state >> l.var()) & 1u) != l.sign();
                if (!sat) { ok = false; break; }
            }
            if (ok) self(self,i+1,state);
        }
    };
    visit(visit,0,0);
    return out;
}

bool trial(std::mt19937 &rng, unsigned t) {
    unsigned n = 0, q = 3 + t % 3;
    int id[5][5]{};
    Formula f;
    for (unsigned i = 0; i < q; ++i) for (unsigned j = i+1; j < q; ++j) {
        id[i][j] = ++n;
        if (t % 2) {
            id[j][i] = ++n;
            f.push_back({id[i][j],id[j][i]});
            f.push_back({-id[i][j],-id[j][i]});
        } else id[j][i] = -id[i][j];
    }
    for (unsigned i = 0; i < q; ++i) for (unsigned j = i+1; j < q; ++j)
        for (unsigned k = j+1; k < q; ++k) {
            f.push_back({id[i][j],id[j][k],id[k][i]});
            f.push_back({id[i][k],id[k][j],id[j][i]});
        }
    for (unsigned k = 0; k < t % 5; ++k) f.push_back({int(1 + rng() % n)});
    std::vector<int> names(n);
    std::iota(names.begin(), names.end(), 1);
    std::shuffle(names.begin(), names.end(), rng);
    for (auto &x : names) if (rng() % 2) x = -x;
    for (auto &row : f) {
        for (auto &l : row) l.x = (l.sign() ? -1 : 1) * names[l.var()];
        std::shuffle(row.begin(),row.end(),rng);
    }
    std::shuffle(f.begin(),f.end(),rng);
    mpq_class numbers[] = {0,1,-1,mpq_class(-2,3),mpq_class(4,5)};
    std::vector<Price> prices;
    for (unsigned i = 0; i < n; ++i) if (t % 4 && rng() % 2)
        prices.push_back({i,&numbers[rng()%5],&numbers[rng()%5]});
    for (unsigned step = 0; step < 6; ++step) {
        Budget budget(10000000);
        auto z = count(n,f,prices,budget);
        if (!step && !z) return false;
        if (z) {
            auto expected = brute(n,f,prices);
            if (z->weight != expected.weight || z->satisfiable != expected.satisfiable) return false;
        }
        if (f.empty()) break;
        unsigned r = rng() % f.size();
        switch (rng() % 5) {
            case 0: f.erase(f.begin()+r); break;
            case 1: f.push_back(f[r]); break;
            case 2: f[r][rng() % f[r].size()].x *= -1; break;
            case 3: f[r].push_back(1 + rng() % n); break;
            default: f[r][0].x = 1 + rng() % n; break;
        }
    }
    return true;
}
} // namespace

int main() {
    std::mt19937 rng(193478);
    for (unsigned i = 0; i < 600; ++i) if (!trial(rng,i)) {
        std::fprintf(stderr,"Mismatch on trial %u\n",i);
        return 1;
    }
    std::puts("600 signed weighted comparison systems and mutations OK");
}
