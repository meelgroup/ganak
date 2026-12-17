// SPDX-License-Identifier: MIT
// Differential checks of exact signed finite-domain model counting.
#include "src/structural/finite/weighted.hpp"
#include "src/structural/finite/relation.hpp"
#include <iostream>
#include <random>
#include <set>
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

static void image_sums() {
    using namespace Structural::relations;
    std::mt19937 rnd(681079);
    for (int trial=0;trial<96;++trial) {
        const int q=3+trial%3,n=12;
        const bool mixed=trial>=72 && trial<84;
        const bool asymmetric=trial>=84;
        Tables f(n,std::vector<std::vector<Word>>(n));
        Neighbors adj(n);
        Domains d{};
        LabelWeights costs(n);
        std::vector<std::array<unsigned,5>> names(n);
        for (int v=0;v<n;++v) for (int a=0;a<q;++a) {
            unsigned k;
            do {k=rnd()%64;} while (d[v]&bit(k));
            names[v][a]=k;d[v]|=bit(k);
            costs[v][k]=1;
            if (v<=trial%9) costs[v][k]=(rnd()%2 ? 1 : -1)*int(1+rnd()%4);
        }
        for (int u=0;u<n;++u) for (int v=u+1;v<n;++v) {
            // In the mixed/asymmetric cases let the first row establish
            // names through a spanning star before adding another relation.
            if (v!=u+1 && !(u==0 && (v==n-1 || mixed || asymmetric)) &&
                !((mixed || asymmetric) && u==1 && v==3) && rnd()%3) continue;
            f[u][v].resize(64); f[v][u].resize(64);
            adj[u].push_back(v); adj[v].push_back(u);
            for (int a=0;a<q;++a) {
                f[u][v][names[u][a]]=bit(names[v][a]);
                f[v][u][names[v][a]]=bit(names[u][a]);
                if (mixed && u==1 && v==3) {
                    f[u][v][names[u][a]]^=d[v];
                    f[v][u][names[v][a]]^=d[u];
                }
            }
            if (asymmetric && u==1 && v==3) {
                f[u][v][names[u][0]]|=bit(names[v][1]);
                f[v][u][names[v][1]]|=bit(names[u][0]);
            }
        }
        std::vector<int> chosen(n);
        auto reference=[&](auto& self,int v)->int64_t {
            if (v==n) return 1;
            int64_t total=0;
            for (int a=0;a<q;++a) {
                bool allowed=true;
                for (int u:adj[v]) if (u<v) {
                    if (f[u][v][names[u][chosen[u]]]&bit(names[v][a])) {allowed=false;break;}
                }
                if (!allowed) continue;
                chosen[v]=a;
                total+=costs[v][names[v][a]].get_si()*self(self,v+1);
            }
            return total;
        };
        std::string info;
        auto found=relation_count(n,d,f,adj,steady_clock::now()+seconds(5),info,&costs);
        check(found && found->get_str()==std::to_string(reference(reference,0)));
        check((info.find("images=")!=std::string::npos)==!asymmetric);
    }
}

static void projected() {
    // Enumerate labelled tuples without using the lifted representation.
    // Random one-hot polarities, one implied alias, and one free bit each
    // inside and outside the support exercise the complete projection.
    std::mt19937 rnd(28711);
    for (int trial=0;trial<27;++trial) {
        const int q=trial<24 ? 3+trial%3 : (trial==24 ? 9 : trial==25 ? 17 : 33);
        const int n=q<=5?12:16, nv=n*q+3;
        std::vector<int> perm(nv);
        std::iota(perm.begin(),perm.end(),1);
        std::shuffle(perm.begin(),perm.end(),rnd);
        for (int& x:perm) if (rnd()&1) x=-x;
        auto lit=[&](int v,int a){return perm[v*q+a];};
        auto adjacent=[&](int u,int v) {
            if (q>=9) return v-u<=3;
            return (v-u<=2 || n-v+u<=2 || (q==5 && (v-u==3 || v-u==n-3)));
        };
        auto allowed=[&](int u,int a,int v,int b) {
            if (q>=9) return (a+v-u)%q==b || (a+2*(v-u))%q==b;
            return a!=b;
        };
        Clauses cs;
        std::vector<bool> show(nv);
        for (int v=0;v<n;++v) {
            std::vector<int> group;
            for (int a=0;a<q;++a) {
                int x=lit(v,a);group.push_back(x);
                for (int b=0;b<a;++b) cs.push_back({-x,-lit(v,b)});
                if ((v<8 && a<2) || (q>=9 && a<15)) show[std::abs(x)-1]=true;
                for (int u=0;u<v;++u) if (adjacent(u,v)) {
                    for (int b=0;b<q;++b) if (!allowed(u,b,v,a))
                        cs.push_back({-x,-lit(u,b)});
                }
            }
            cs.push_back(group);
        }
        cs.push_back({lit(0,0),-perm[n*q]});
        cs.push_back({-lit(0,0),perm[n*q]});
        show[std::abs(perm[n*q])-1]=show[std::abs(perm[n*q+1])-1]=true;
        std::shuffle(cs.begin(),cs.end(),rnd);
        Weights w(nv,{1,1});
        for (int i=0;i<nv;++i) {
            if (!show[i]) w[i]={0,-33};
            else if (rnd()%3==0 || i==std::abs(perm[n*q+1])-1) {
                for (auto& f:w[i]) {
                    int num=int(rnd()%13)-6;
                    if (!num && trial%3) num=1;
                    f=mpq_class(num,1+rnd()%11); f.canonicalize();
                }
            }
        }
        std::set<std::vector<bool>> observed;
        mpq_class expected;
        std::vector<int> value(n);
        auto visit=[&](auto& self,int v)->void {
            if (v==n) {
                for (int free=0;free<2;++free) {
                    std::vector<bool> key(nv);
                    for (int j=0;j<nv-1;++j) {
                        int id=std::abs(perm[j])-1;
                        if (!show[id]) continue;
                        const bool set=j<n*q ? value[j/q]==j%q : j==n*q ? value[0]==0 : bool(free);
                        key[id]=(perm[j]>0)==set;
                    }
                    if (!observed.insert(key).second) continue;
                    mpq_class term=1;
                    for (int i=0;i<nv;++i) if (show[i]) term*=w[i][key[i]];
                    expected+=term;
                }
                return;
            }
            for (int a=0;a<q;++a) {
                bool ok=true;
                for (int u=0;u<v;++u) if (adjacent(u,v) && !allowed(u,value[u],v,a)) {ok=false;break;}
                if (ok) {value[v]=a;self(self,v+1);}
            }
        };
        visit(visit,0);
        std::string info;
        auto solve=[&](const Weights& weights,const mpq_class& result) {
            auto f=finite_projected(nv,cs,show,weights,steady_clock::now()+seconds(5),info);
            if (!f || *f!=result) {
                std::cerr<<"projection "<<trial<<" "<<info<<" expected "<<result
                         <<" got "<<(f?f->get_str():"declined")<<"\n";
                check(false);
            }
        };
        solve(w,expected);
        solve({},mpq_class(unsigned(observed.size())));
        if (q<=5) check(info.find("images=")!=std::string::npos);
    }
}

static void budgets() {
    // Disjoint eight-cliques are immediately contradictory with four
    // labels. Only the dense, fully matched system can use a longer limit.
    const int n=64;
    Weights w(2*n,{1,1});
    w[0]={-2,3};
    auto trial=[&](bool sparse,bool broken,bool extension) {
        Clauses cs;
        for (int i=1;i<=n;++i) for (int j=i+1;j<=n;++j) {
            if ((i-1)/8!=(j-1)/8) continue;
            if (sparse && i>8 && j!=i+1) continue;
            for (int a:{1,-1}) for (int b:{1,-1}) {
                if (broken && i==1 && j==2 && a>0 && b>0) continue;
                cs.push_back({i*a,(i+n)*b,j*a,(j+n)*b});
            }
        }
        auto end=steady_clock::now()+seconds(1);
        std::string info;
        auto found=finite_weighted(2*n,cs,w,end,info,extension?end+seconds(1):Deadline{});
        check(found && *found==0);
        check((info.find("extended")!=std::string::npos)==(extension && !sparse && !broken));
    };
    trial(false,false,true);
    trial(true,false,true);
    trial(false,true,true);
    trial(false,false,false);
}

int main() {
    budgets();
    projected();
    image_sums();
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
    // Two entries from the first row jointly exclude every possible
    // witness of the second. Another pair can still both be true.
    {
        Clauses cs{{1,2,3,4,5,6},{7,8,9,10,11,12}};
        for (int u=1;u<=12;++u) for (int v=u+1;v<=12;++v)
            if ((u-1)/6==(v-1)/6 && !(u<3 && v==u+1)) cs.push_back({-u,-v});
        for (int v=7;v<=12;++v) cs.push_back({v<=9?-1:-2,-v});
        Weights w(12,{1,1});
        w[0]={-2,3};w[1]={3,-1};w[2]={2,1};
        std::string info;
        auto found=finite_weighted(12,cs,w,steady_clock::now()+seconds(1),info);
        check(found && *found==brute(cs,w) && info.find("exclusions=")!=std::string::npos);
    }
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
    std::cout<<"500 signed rational truth tables, 3 weighted cycles, 4 dense products, 96 label symmetry checks, 54 projections and 4 budget checks passed\n";
}
