// SPDX-License-Identifier: MIT
#include "src/structural/finite/positions.hpp"
#include <iostream>
#include <random>
#include <stdexcept>
using namespace Structural;
using namespace std::chrono;
static void check(bool b) {
    if (!b) throw std::runtime_error("position subset regression");
}
int main() {
    std::mt19937 rnd(1703529);
    for (int trial=0;trial<240;++trial) {
        const int q=3+trial%4,n=q*q+2;
        const bool incomplete=q>=5 && trial%3==0;
        std::vector<int> names(n);
        std::iota(names.begin(),names.end(),1);
        std::shuffle(names.begin(),names.end(),rnd);
        for (auto& x:names) if (rnd()&1) x=-x;
        auto at=[&](int i,int t){return names[i*q+t];};
        auto available=[&](int i,int t){return !incomplete || i!=t;};
        Clauses cs;
        for (int pass:{0,1}) for (int i=0;i<q;++i) {
            std::vector<int> row;
            for (int t=0;t<q;++t) if (available(i,t)) {
                int x=pass?at(t,i):at(i,t);
                if (trial%3!=pass) for (int y:row) cs.push_back({-x,-y});
                row.push_back(x);
            }
            cs.push_back(row);
        }
        // Unavailable cells are unit-fixed, as is one extra variable.
        // Another extra variable is truly free.
        for(int i=0;i<q;++i) if (!available(i,i)) cs.push_back({-at(i,i)});
        cs.push_back({names[n-2]});
        if (trial%5==1) cs.push_back({-at(1,2)});
        if (trial%7==3) cs.push_back({at(1,0)});
        for (int i=0;i<q;++i) for (int j=i+1;j<q;++j) {
            int type=i==0 && j==1 ? 1 : int(rnd()%8);
            for (int t=0;t<q;++t) for (int u=0;u<q;++u) if (t!=u) {
                if (!available(i,t) || !available(j,u)) continue;
                if ((type==1 && t>u) || (type==2 && t<u) ||
                    (type==3 && std::abs(t-u)==1) || (type==4 && t==u+1))
                    cs.push_back({-at(i,t),-at(j,u)});
            }
        }
        if (!incomplete) std::shuffle(cs.begin(),cs.end(),rnd);
        for (auto& c:cs) std::shuffle(c.begin(),c.end(),rnd);
        positions::Prices prices(n,{1,1});
        for (int j=0;j<n;++j) if (rnd()%3==0) for (auto& value:prices[j]) {
            int num=int(rnd()%13)-6;
            if (!num && trial%3) num=1;
            value=mpq_class(num,1+rnd()%11);value.canonicalize();
        }
        std::vector<int> places(q);
        std::iota(places.begin(),places.end(),0);
        unsigned ways=0;
        mpq_class expected;
        do {
            for (int free=0;free<2;++free) {
                std::vector<bool> values(n);
                for (int j=0;j<n;++j) {
                    bool truth=j<q*q ? places[j/q]==j%q : j==n-2 || free;
                    values[std::abs(names[j])-1]=(names[j]>0)==truth;
                }
                bool valid=true;
                for (auto& c:cs) {
                    bool sat=false;
                    for (int x:c) sat|=values[std::abs(x)-1]==(x>0);
                    if (!sat) {valid=false;break;}
                }
                if (!valid) continue;
                ++ways;
                mpq_class val=1;
                for (int i=0;i<n;++i) val*=prices[i][values[i]];
                expected+=val;
            }
        } while (std::next_permutation(places.begin(),places.end()));
        std::string info;
        auto plain=positions::Assignment::solve(n,cs,nullptr,steady_clock::now()+seconds(1),info);
        auto weighted=positions::Assignment::solve(n,cs,&prices,steady_clock::now()+seconds(1),info);
        if (!plain || *plain!=ways || !weighted || *weighted!=expected) {
            std::cerr<<trial<<" expected "<<ways<<" / "<<expected<<" got "
                     <<(plain?plain->get_str():"-")<<" / "<<(weighted?weighted->get_str():"-")<<" "<<info<<"\n";
            check(false);
        }
    }
    // With no inter-task restrictions the verified swaps reduce 31!
    // choices to a single branch at each position.
    {
        const int n=31;
        Clauses cs;
        for (int i=0;i<n;++i) {
            std::vector<int> row,col;
            for (int j=0;j<n;++j) {
                for (int x:row) cs.push_back({-x,-(i*n+j+1)});
                row.push_back(i*n+j+1);
                col.push_back(j*n+i+1);
            }
            cs.push_back(row);cs.push_back(col);
        }
        std::string info;
        auto z=positions::Assignment::solve(n*n,cs,nullptr,steady_clock::now()+seconds(2),info);
        mpz_class answer;
        mpz_fac_ui(answer.get_mpz_t(),n);
        check(z && *z==answer);
        cs.erase(cs.begin());
        check(!positions::Assignment::solve(n*n,cs,nullptr,steady_clock::now()+seconds(1),info));
    }
    std::cout<<"240 signed and 240 unweighted position checks, factorial and proof rejection passed\n";
}
