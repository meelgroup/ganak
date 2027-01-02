// SPDX-License-Identifier: MIT
// Build with -std=c++20 -Isrc -lgmpxx -lgmp.
#include "direct_count/symbolic_projection.hpp"
#include <iostream>
#include <random>
#include <set>
#include <numeric>
using namespace GanakInt;
using namespace GanakInt::circuit;
int main() {
    std::mt19937 rng(1729);
    unsigned solved=0;
    for (unsigned trial=0; trial<1500; ++trial) {
        int p=1+rng()%6, n=p+1+rng()%5;
        Clause show(p);
        std::iota(show.begin(),show.end(),1);
        Clauses rows;
        auto lit=[&](int size) {return (rng()%2 ? 1 : -1)*int(1+rng()%size);};
        for (int v=p+1; v<=n; ++v) {
            int a=lit(v-1), b=lit(v-1);
            rows.push_back({-v,a});
            rows.push_back({-v,b});
            rows.push_back({v,-a,-b});
        }
        for (unsigned i=0, len=rng()%7; i<len; ++i)
            rows.push_back({lit(n),lit(n),lit(n)});
        if (trial%3==0) rows.erase(rows.begin()+rng()%rows.size());
        if (trial%47==0) rows.emplace_back();
        std::set<unsigned> projections;
        for (int m=0;m<(1<<n);++m) {
            bool sat=true;
            for (const auto &row:rows) {
                bool truth=false;
                for (int x:row) truth |= bool(m>>(var_of(x)-1)&1)==(x>0);
                if (!truth) {sat=false;break;}
            }
            if (sat) projections.insert(unsigned(m)&((1u<<p)-1));
        }
        for (int pass=0;pass<2;++pass) {
            mpz_class answer;
            if (symbolic_projection::count(n,rows,show,answer)) {
                if (answer!=projections.size()) return 1;
                ++solved;
            }
            if (!pass) {
                Clause perm(n+1);
                std::iota(perm.begin(),perm.end(),0);
                std::shuffle(perm.begin()+1,perm.end(),rng);
                for (int &x:show) x=perm[x];
                std::shuffle(show.begin(),show.end(),rng);
                std::shuffle(rows.begin(),rows.end(),rng);
                for (auto &row:rows) {
                    for (int &x:row) x=(x>0 ? 1 : -1)*perm[var_of(x)];
                    std::shuffle(row.begin(),row.end(),rng);
                }
            }
        }
    }
    // The XOR of p independent inputs is balanced. All intermediate
    // gates must be forced before the terminal constraint is decided.
    for (int p : {31,32,60,64,96,127}) {
        Clause show(p);
        std::iota(show.begin(), show.end(), 1);
        Clauses rows;
        int prev = 1;
        for (int v=2; v<=p; ++v) {
            int out = p + v - 1;
            rows.push_back({prev, v, -out});
            rows.push_back({-prev, -v, -out});
            rows.push_back({prev, -v, out});
            rows.push_back({-prev, v, out});
            prev = out;
        }
        // The extra copy supplies a redundant clause over roots and
        // does not change parity. Exercise the high half of the sum.
        rows.push_back({prev, 1});
        rows.push_back({prev, -1});
        mpz_class answer;
        std::string reason;
        if (!symbolic_projection::count(prev, rows, show, answer, 10000000, &reason)
            || answer != (mpz_class(1) << (p-1))) {
            std::cerr << "parity failed at " << p << " " << reason << '\n';
            return 3;
        }
        if (!symbolic_projection::count(p+1, {{p+1}}, show, answer)
            || answer != (mpz_class(1) << p)) return 4;
    }
    {
        Clause show(128);
        std::iota(show.begin(), show.end(), 1);
        mpz_class answer;
        std::string reason;
        if (symbolic_projection::count(129, {{129}}, show, answer, 10000, &reason)
            || reason.find("visible count")==std::string::npos) return 5;
        if (symbolic_projection::count(3, {{1,2,-3},{-1,-2,3}}, {1}, answer, 10000, &reason)
            || reason!="no first-round certificate") return 6;
    }
    mpz_class z;
    try {
        symbolic_projection::count(2,{{1,-2},{-1,2}}, {1}, z,0);
        return 2;
    } catch (const OutOfBudget &) {}
    std::cout << "checked " << solved << " accepted counts\n";
    return solved<1500;
}
