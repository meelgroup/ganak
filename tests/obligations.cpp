// SPDX-License-Identifier: MIT
#include "src/structural/finite/obligations.hpp"
#include <iostream>
#include <random>
#include <stdexcept>
using namespace Structural;
using namespace std::chrono;
using Prices=obligations::Prices;
static void check(bool b) {
    if (!b) throw std::runtime_error("shared obligation regression");
}
int main() {
    std::mt19937 rnd(1703009);
    for (int trial=0;trial<400;++trial) {
        const int n=10+trial%3;
        std::vector<int> names(n);
        std::iota(names.begin(),names.end(),1);
        std::shuffle(names.begin(),names.end(),rnd);
        for (auto& x:names) if (rnd()&1) x=-x;
        auto at=[&](int i){return names[i];};
        Clauses cs;
        for (int i=0;i<9;i+=3) {
            cs.push_back({-at(i),-at(i+1)});
            cs.push_back({-at(i+1),-at(i+2)});
            if (rnd()&1) cs.push_back({-at(i),-at(i+2)});
        }
        // Recurring supports, cyclic demands, multiple local triggers,
        // disjunctions inside a component, and one or more free bits.
        cs.push_back({-at(0),at(3),at(6)});
        cs.push_back({-at(1),at(3),at(6)});
        cs.push_back({-at(0),-at(2),at(3),at(6)});
        if (trial%3!=0) cs.push_back({at(0),at(3),at(6)});
        if (trial%3==0) cs.push_back({-at(6),at(0),at(1)});
        if (trial%5==1) cs.push_back({-at(0),at(1),at(2)});
        if (trial%4==0) cs.push_back({at(7)});
        for (unsigned j=0,k=rnd()%8;j<k;++j) {
            const int a=rnd()%3,b=rnd()%3,c=rnd()%3;
            cs.push_back({(rnd()%2?-1:1)*at(a),at(3+b),at(6+c)});
        }
        std::shuffle(cs.begin(),cs.end(),rnd);
        for (auto& c:cs) std::shuffle(c.begin(),c.end(),rnd);
        Prices prices(n);
        for (auto& row:prices) for (auto& value:row) {
            int num=int(rnd()%13)-6;
            if (!num && trial%3) num=1;
            value=mpq_class(num,1+rnd()%11);value.canonicalize();
        }
        mpq_class expected;
        unsigned ways=0;
        for (unsigned bits=0;bits<(1u<<n);++bits) {
            bool ok=true;
            for (auto& row:cs) {
                bool sat=false;
                for (int x:row) sat|=((bits>>(std::abs(x)-1))&1)==unsigned(x>0);
                if (!sat) {ok=false;break;}
            }
            if (!ok) continue;
            ++ways;
            mpq_class factor=1;
            for (int j=0;j<n;++j) factor*=prices[j][(bits>>j)&1];
            expected+=factor;
        }
        std::string info;
        auto plain=obligations::solve(n,cs,nullptr,steady_clock::now()+seconds(1),info);
        auto weighted=obligations::solve(n,cs,&prices,steady_clock::now()+seconds(1),info);
        check(plain && *plain==ways && weighted && *weighted==expected);
        if (!trial) {
            check(!obligations::solve(n,cs,nullptr,steady_clock::now()-seconds(1),info));
            cs.push_back({-at(1),-at(4),at(7)});
            check(!obligations::solve(n,cs,nullptr,steady_clock::now()+seconds(1),info));
        }
    }
    std::cout<<"400 signed and 400 unweighted obligation checks passed\n";
}
