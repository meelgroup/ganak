// SPDX-License-Identifier: MIT
// Differential checks of exact signed finite-domain model counting.
#include "src/structural/finite/weighted.hpp"
#include "src/structural/finite/relation.hpp"
#include <iostream>
#include <random>
#include <stdexcept>

using namespace Structural;
using namespace std::chrono;
using Weights=std::vector<std::array<mpq_class,2>>;

static void check(bool b) {
    if (!b) throw std::runtime_error("finite weighted regression");
}

static mpq_class brute(const Clauses& clauses,const Weights& w) {
    mpq_class total;
    for (unsigned bits=0;bits<(1u<<w.size());++bits) {
        bool ok=true;
        for (auto& c:clauses) {
            bool sat=false;
            for (int x:c) sat|=((bits>>(std::abs(x)-1))&1)==unsigned(x>0);
            if (!sat) {ok=false;break;}
        }
        if (ok) {
            mpq_class val=1;
            for (unsigned v=0;v<w.size();++v) val*=w[v][(bits>>v)&1];
            total+=val;
        }
    }
    return total;
}

static void overflow() {
    using namespace Structural::relations;
    Count a=~Word(0),b=a,c,d=1;
    b.add(a,3); c.add(a,4); d.multiply(a); d.multiply(4);
    mpz_class expect=((mpz_class(1)<<64)-1)*4;
    check(b.integer()==expect && c.integer()==expect && d.integer()==expect);
    b.add(b); c.multiply(c);
    check(b.integer()==expect*2 && c.integer()==expect*expect);
    DomainMemo<3> memo;
    using Key=decltype(memo)::Key;
    Key first{},second{};
    first.front()=1; second.front()=2;
    // Cancel a different first word in the next hash update.
    second[1]=std::rotl(Word(2),25)*0x9e3779b97f4a7c15ULL ^
              std::rotl(Word(1),25)*0x9e3779b97f4a7c15ULL;
    int calls=0;
    auto f=[&]{++calls;return c;};
    check(memo.evaluate(first,f).integer()==c.integer());
    check(memo.evaluate(first,f).integer()==c.integer() && calls==1);
    check(memo.evaluate(second,[&]{++calls;return d;}).integer()==expect);
    check(memo.evaluate(first,f).integer()==c.integer() && calls==3 && memo.hits==1);
}

int main() {
    overflow();
    std::mt19937 rnd(520136);
    auto test=[&](const Clauses& clauses,const Weights& w,const mpq_class& expected) {
        std::string info;
        auto found=finite_weighted(unsigned(w.size()),clauses,w,steady_clock::now()+seconds(2),info);
        if (!found || *found!=expected) {
            std::cerr<<info<<" expected "<<expected<<" got "<<(found?found->get_str():"declined")<<"\n";
            for (auto& c:clauses) {for(int x:c)std::cerr<<x<<" ";std::cerr<<"0\n";}
            check(false);
        }
    };
    // Vary the signs, label compatibility, and exact rational factors of
    // triangles and cycles. Add one inferred bit and one free bit.
    for (int trial=0;trial<500;++trial) {
        int n=3+(trial%2),q=(trial%5==1?4:3);
        if (q==4) n=3;
        const int nv=n*q+2;
        std::vector<int> perm(nv);
        std::iota(perm.begin(),perm.end(),1);
        std::shuffle(perm.begin(),perm.end(),rnd);
        for (int& x:perm) if (rnd()&1) x=-x;
        auto lit=[&](int row,int a){return perm[row*q+a];};
        Clauses cs;
        for (int i=0;i<n;++i) {
            std::vector<int> group;
            for (int a=0;a<q;++a) {
                group.push_back(lit(i,a));
                for (int b=0;b<a;++b) cs.push_back({-lit(i,a),-lit(i,b)});
                cs.push_back({-lit(i,a),-lit((i+1)%n,a)});
                if (trial%3 && rnd()%3==0)
                    cs.push_back({-lit(i,a),-lit((i+1)%n,int(rnd()%q))});
            }
            cs.push_back(group);
        }
        cs.push_back({-lit(0,0),perm[n*q]});
        cs.push_back({lit(0,0),-perm[n*q]});
        std::shuffle(cs.begin(),cs.end(),rnd);
        Weights w(nv);
        for (auto& row:w) for(auto& value:row) {
            int num=int(rnd()%13)-6;
            if (!num && trial%3) num=1;
            value=mpq_class(num,1+rnd()%11);value.canonicalize();
        }
        test(cs,w,brute(cs,w));
        if (trial==0) {
            std::string info;
            check(!finite_weighted(nv,cs,w,steady_clock::now()-seconds(1),info));
            w.pop_back();
            check(!finite_weighted(nv,cs,w,steady_clock::now()+seconds(1),info));
        }
    }
    // A long cycle has many repeating suffixes. Compute its weighted
    // answer by a separate exact transfer matrix with a fixed first value.
    for (int q=3;q<=5;++q) {
        const int n=96;
        Clauses cs;
        Weights w(n*q);
        std::vector<std::vector<mpq_class>> label(n,std::vector<mpq_class>(q,1));
        for (int i=0;i<n;++i) {
            std::vector<int> group;
            for (int a=0;a<q;++a) {
                int v=i*q+a;
                group.push_back(v+1);
                for (int b=0;b<a;++b) cs.push_back({-v-1,-i*q-b-1});
                cs.push_back({-v-1,-((i+1)%n)*q-a-1});
                w[v]={1+int(rnd()%8),int(rnd()%8)-4};
                if (!w[v][1])w[v][1]=1;
                for (int k=0;k<q;++k)label[i][k]*=w[v][a==k];
            }
            cs.push_back(group);
        }
        mpq_class expected;
        for (int start=0;start<q;++start) {
            std::vector<mpq_class> v(q);
            v[start]=label[0][start];
            for (int i=1;i<n;++i) {
                std::vector<mpq_class> next(q);
                for (int a=0;a<q;++a)for(int b=0;b<q;++b)if(a!=b)next[b]+=v[a]*label[i][b];
                v.swap(next);
            }
            for (int a=0;a<q;++a) if(a!=start) expected+=v[a];
        }
        test(cs,w,expected);
    }
    // Three six-row cliques and one isolated row exercise forced,
    // free, and disconnected factors with dense tables in both layouts.
    for (int q:{9,11,17,33}) {
        int n=19;
        Clauses cs;
        Weights w(n*q);
        std::vector<std::vector<mpz_class>> row(n,std::vector<mpz_class>(q));
        for (int i=0;i<n;++i) {
            std::vector<int> group;
            for (int a=0;a<q;++a) {
                int v=i*q+a;
                group.push_back(v+1);
                for (int b=0;b<a;++b) cs.push_back({-v-1,-i*q-b-1});
                int value=1+int(rnd()%13)*(a%3==0?-1:1);
                if (i%6!=0 && a>=6) value=0;
                w[v]={1,value};
                row[i][a]=w[v][1].get_num();
            }
            cs.push_back(group);
        }
        // Compute each clique's reference independently by scanning its
        // labels and remembering the subset of rows already assigned.
        mpz_class answer=1;
        for (int base=0;base<18;base+=6) {
            for (int i=base;i<base+6;++i) for(int j=base;j<i;++j)
                for(int a=0;a<q;++a)cs.push_back({-i*q-a-1,-j*q-a-1});
            std::vector<mpz_class> dp(64);
            dp[0]=1;
            for (int a=0;a<q;++a)
                for (int m=63;m>=0;--m) for(int i=0;i<6;++i)
                    if (!(m&(1<<i)))dp[m|(1<<i)]+=dp[m]*row[base+i][a];
            answer*=dp[63];
        }
        answer*=std::accumulate(row.back().begin(),row.back().end(),mpz_class(0));
        test(cs,w,mpq_class(answer));
    }
    std::cout<<"500 signed rational truth tables, 3 weighted cycles and 4 dense products passed\n";
}
