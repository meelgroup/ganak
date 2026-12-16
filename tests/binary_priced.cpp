// SPDX-License-Identifier: MIT
#include "src/structural/binary/solve.hpp"
#include <iostream>
#include <random>
#include <set>
#include <stdexcept>
using namespace Structural;
using namespace std::chrono;
using Weights=std::vector<std::array<mpq_class,2>>;
static mpq_class brute(unsigned n,const Clauses& clauses,const std::vector<bool>& show,const Weights& w) {
    unsigned mask=0;
    for (unsigned v=0;v<n;++v) if (show.empty() || show[v]) mask|=1u<<v;
    std::set<unsigned> seen;
    mpq_class total;
    for (unsigned bits=0;bits<(1u<<n);++bits) {
        bool ok=true;
        for (auto& c:clauses) {
            bool sat=false;
            for (int x:c) sat|=((bits>>(std::abs(x)-1))&1)==unsigned(x>0);
            if (!sat) {ok=false;break;}
        }
        if (ok && seen.insert(bits&mask).second) {
            mpq_class val=1;
            if (!w.empty()) for (unsigned v=0;v<n;++v)
                if (show.empty() || show[v]) val*=w[v][(bits>>v)&1];
            total+=val;
        }
    }
    return total;
}
int main() {
    std::mt19937 rng(481915);
    int total=0;
    auto check=[&](unsigned n,const Clauses& cs,const std::vector<bool>& show,const Weights& w,const mpq_class& expected) {
        std::string info;
        auto found=binary::priced(n,cs,show,w,steady_clock::now()+seconds(2),info);
        if (!found || *found!=expected) {
            std::cerr<<total<<" "<<info<<" expected "<<expected<<" got "<<(found?found->get_str():"declined")<<"\n";
            for (auto& c:cs) {for(int x:c)std::cerr<<x<<" ";std::cerr<<"0\n";}
            throw std::runtime_error("binary pricing regression");
        }
        ++total;
    };
    for(int trial=0;trial<1000;++trial) {
        int n=1+rng()%12;
        auto literal=[&](){return (rng()%2 ? 1 : -1)*(1+int(rng()%n));};
        Clauses cs;
        for(int i=0,m=rng()%(2*n+2);i<m;++i) {
            int x=literal(),y=literal();
            if(rng()%13==0)cs.push_back({x});
            else {cs.push_back({x,y});if(rng()%16==0)cs.push_back({-x,-y});}
        }
        std::vector<bool> show(n);
        Weights w(n,{1,1});
        for(int v=0;v<n;++v){
            show[v]=rng()%2;
            if(v<8)for(auto& x:w[v]){
                x=mpq_class(int(rng()%9)-4,1+rng()%11);x.canonicalize();
            }
            else if(rng()%2)w[v]={-2,-2};
        }
        check(n,cs,show,w,brute(n,cs,show,w));
        check(n,cs,{},w,brute(n,cs,{},w));
        check(n,cs,show,{},brute(n,cs,show,{}));
    }
    {
        const int n=256;
        Clauses cs;
        Weights w(n,{1,1});
        w[0]={-2,3};w[255]={4,5};
        for(int i=1;i<n;i+=2) cs.push_back({i,i+1});
        mpz_class answer;
        mpz_ui_pow_ui(answer.get_mpz_t(),3,126);
        answer*=4*14;
        check(n,cs,{},w,answer);
    }
    {
        const int n=185;
        Clauses cs;
        for(int i=1;i<n;++i)cs.push_back({-i,i+1});
        Weights w(n,{1,1});
        w[0]={2,3};w[32]={5,7};w[184]={11,13};
        std::vector<bool> show(n);
        for(int i=0;i<n;++i)show[i]=(i%4==0);
        mpq_class answer;
        for(int i=0;i<=n;i+=4)answer+=w[0][i<=0]*w[32][i<=32]*w[184][i<=184];
        answer+=w[0][0]*w[32][0]*w[184][0];
        check(n,cs,show,w,answer);
    }
    std::cout<<total<<" binary pricing and projection checks passed\n";
}
