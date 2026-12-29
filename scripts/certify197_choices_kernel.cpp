// SPDX-License-Identifier: MIT
// Independent, fully visible weighted choice partition verifier's kernel.
// Receives checked disjoint mutex groups from certify197_choices.py. It
// uses ordinary Boolean propagation and exact factor elimination, without
// any dependency on the solver's branching, residual or weight code.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <set>
#include <vector>
namespace {
using U=uint64_t; using Vec=std::vector<int>;
void check(bool x){if(!x)throw std::runtime_error("invalid CW kernel input");}
template<class T>T read(){T x;check(bool(std::cin>>x));return x;}
int bound(int lo,int hi){int x=read<int>();check(x>=lo&&x<=hi);return x;}
struct Budget { U limit, used=0;void add(U x=1){if(x>limit-used)throw std::runtime_error("CW work limit");used+=x;} };
struct Factor { Vec vars; std::vector<mpz_class> values; };
struct Engine {
    int n=bound(1,100000), m=bound(0,1000000), k=bound(1,n);
    Budget work{read<U>()};
    std::vector<std::array<mpz_class,2>> price;
    std::vector<Vec> clauses, groups, occurs;
    std::vector<int> assignment, trail;
    Engine():price(n+1),clauses(m),groups(k),occurs(2*n+1),assignment(n+1) {
        for(int v=1;v<=n;++v)for(int b:{0,1}){price[v][b]=read<mpz_class>();check(price[v][b]>=0);}
        auto getrow=[&](Vec &r){int l=bound(0,n);for(int i=0;i<l;++i){int x=bound(-n,n);check(x);r.push_back(x);}};
        for(int i=0;i<m;++i){getrow(clauses[i]);for(int x:clauses[i])occurs[x+n].push_back(i);}
        for(auto &g:groups)getrow(g);
        std::cin>>std::ws;check(std::cin.eof());
    }
    int eval(int x) const {return x<0?-assignment[-x]:assignment[x];}
    bool put(int x){int &v=assignment[std::abs(x)];if(v)return eval(x)>0;v=x>0?1:-1;trail.push_back(x);return true;}
    void undo(size_t s){while(trail.size()>s){assignment[std::abs(trail.back())]=0;trail.pop_back();}}
    bool close(size_t from){
        for(;from<trail.size();++from){
            for(int i:occurs[n-trail[from]]){
                int unit=0, open=0;bool met=false;
                for(int l:clauses[i]) {work.add();int a=eval(l);if(a>0){met=true;break;}if(!a){unit=l;++open;}}
                if(met)continue;
                if(!open)return false;
                if(open==1&&!put(unit))return false;
            }
        }
        return true;
    }
    // Ordinary factor elimination over the conditioned CNF. A factor is
    // a truth table indexed by a sorted scope (little-endian assignment).
    // Use a minimum-union-width order; the order affects cost, not the sum.
    mpz_class residual(){
        std::vector<Factor> factors;
        mpz_class ans=1;
        std::set<int> live;
        for(int v=1;v<=n;++v){work.add();if(assignment[v])ans*=price[v][assignment[v]>0];else live.insert(v);}
        if(ans==0)return 0;
        for(const auto &c:clauses){
            Vec row, vars; bool met=false;
            for(int x:c){work.add();if(eval(x)>0){met=true;break;}if(!eval(x))row.push_back(x);}
            if(met)continue;
            if(row.empty())return 0;
            for(int x:row)vars.push_back(std::abs(x));
            std::sort(vars.begin(),vars.end());vars.erase(std::unique(vars.begin(),vars.end()),vars.end());
            if(vars.size()>16)throw std::runtime_error("CW residual clause width");
            Factor f{vars,std::vector<mpz_class>(U(1)<<vars.size())};
            work.add(f.values.size()*(1+row.size()));
            for(U mask=0;mask<f.values.size();++mask){
                bool sat=false;for(int x:row){int j=std::lower_bound(vars.begin(),vars.end(),std::abs(x))-vars.begin();if(bool(mask>>j&1)==(x>0)){sat=true;break;}}
                f.values[mask]=sat;
            }
            factors.push_back(std::move(f));
        }
        while(!live.empty()){
            std::vector<std::set<int>> scope(n+1);
            for(const auto &f:factors)for(int x:f.vars){work.add(f.vars.size());scope[x].insert(f.vars.begin(),f.vars.end());}
            int v=*live.begin();for(int x:live)if(scope[x].size()<scope[v].size())v=x;
            live.erase(v);
            if(scope[v].empty()){ans*=price[v][0]+price[v][1];continue;}
            scope[v].erase(v);Vec rest(scope[v].begin(),scope[v].end());
            if(rest.size()>16)throw std::runtime_error("CW elimination width");
            std::vector<std::pair<Factor,Vec>> bucket;std::vector<Factor> keep;
            for(auto &f:factors){
                if(!std::binary_search(f.vars.begin(),f.vars.end(),v)){keep.push_back(std::move(f));continue;}
                Vec map;for(int x:f.vars)map.push_back(x==v?0:1+int(std::lower_bound(rest.begin(),rest.end(),x)-rest.begin()));
                bucket.emplace_back(std::move(f),std::move(map));
            }
            factors.swap(keep); Factor result{rest,std::vector<mpz_class>(U(1)<<rest.size())};
            for(U t=0;t<result.values.size();++t)for(U b:{0u,1u}){
                U mask=2*t+b;mpz_class z=price[v][b];
                work.add();
                for(const auto &p:bucket){
                    work.add(1+p.second.size()); U j=0;unsigned pos=0;for(int bit:p.second){j|=((mask>>bit)&1)<<pos;++pos;}z*=p.first.values[j];if(z==0)break;
                }
                result.values[t]+=z;
            }
            if(rest.empty())ans*=result.values[0];else factors.push_back(std::move(result));
            if(ans==0)return 0;
        }
        return ans;
    }
    mpz_class sum(int i){
        work.add();
        if(i==k)return residual();
        const Vec &g=groups[i];mpz_class ans=0;
        for(size_t j=0;j<=g.size();++j){
            auto s=trail.size();bool ok=true;
            for(size_t h=0;h<g.size();++h){work.add();if(!put(h==j?g[h]:-g[h])){ok=false;break;}}
            if(ok&&close(s))ans+=sum(i+1);
            undo(s);
        }
        return ans;
    }
    mpz_class run(){for(auto &r:clauses){if(r.empty())return 0;if(r.size()==1&&!put(r[0]))return 0;}if(!close(0))return 0;return sum(0);}
};
}
int main() try {Engine e; auto z=e.run();std::cout<<z<<' '<<e.work.used<<'\n';return 0;}
catch(const std::exception &e){std::cerr<<e.what()<<'\n';return 1;}
