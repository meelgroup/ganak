// SPDX-License-Identifier: MIT
#pragma once
#include "generic.hpp"
#include "../indicators.hpp"
#include <queue>

namespace Structural::witness::incidence {
// Short clauses stay in primal form. The other clauses use the same
// signed expansion as the frontier counter.
// Eliminate the two kinds of bits together, so only LOCAL neighbourhoods
// need to be small, even for thousands of connected crossing clauses.
using Scope=std::vector<unsigned>;
using Prices=std::vector<std::array<mpz_class,2>>;
struct Factor {
  Scope vars;
  // Initial clauses forbid exactly one tuple. Derived factors have a full
  // table, with vars[i] at bit i. Neither form drops any original bit.
  unsigned forbidden=0;
  std::vector<mpz_class> values;
};
class Counter {
  const Clock& timer;
  const unsigned original;
  const Prices& prices;
  std::vector<std::set<unsigned>> adj;
  std::vector<Factor> initial;
  Scope order,rank;
  unsigned width=0;
  void add(Factor f) {
    for(auto x:f.vars)for(auto y:f.vars)if(x!=y)adj[x].insert(y);
    initial.push_back(std::move(f));
  }
  void plan() {
    // Freeze each eliminated vertex's neighbours as its outgoing scope.
    // The heap may contain stale degrees. Only current minima are valid.
    using Entry=std::pair<unsigned,unsigned>;
    std::priority_queue<Entry,std::vector<Entry>,std::greater<Entry>> heap;
    const unsigned n=adj.size();
    rank.assign(n,n);
    for(unsigned i=0;i<n;++i)heap.emplace(adj[i].size(),i);
    U cells=0;
    while(!heap.empty()){
      auto [d,v]=heap.top();heap.pop();
      if(rank[v]!=n || adj[v].size()!=d)continue;
      if(!(order.size()&63))timer.check();
      need(d<=16,"incidence width");
      cells+=1u<<d;
      need(cells<=300000,"incidence storage");
      width=std::max(width,d);
      rank[v]=order.size();
      order.push_back(v);
      for(unsigned x:adj[v]){
        adj[x].erase(v);
        for(unsigned y:adj[v])if(x!=y)adj[x].insert(y);
        heap.emplace(adj[x].size(),x);
      }
    }
    need(order.size()==n,"incomplete order");
    if(!prices.empty()){
      // Every intermediate term uses each eliminated variable at most
      // once. Allow one bit per possible summation, including indicators.
      size_t bits=n+1;
      for(const auto& w:prices)
        bits+=std::max(mpz_sizeinbase(w[0].get_mpz_t(),2),mpz_sizeinbase(w[1].get_mpz_t(),2));
      // Retained tables plus the largest transient product.
      need(bits<=65536 && (cells+(2u<<width))*(64+(bits+7)/8)<=(96u<<20),"weighted table size");
    }
  }
  template<class Range>
  unsigned first_in(const Range& vars) const {
    return *std::min_element(vars.begin(),vars.end(),[&](unsigned x,unsigned y){
      return rank[x]<rank[y];
    });
  }
  mpz_class evaluate() {
    std::vector<std::vector<Factor>> bucket(adj.size());
    for(auto& f:initial)bucket[first_in(f.vars)].push_back(std::move(f));
    Scope arrivals(adj.size());
    U work=0;
    for(unsigned v:order){
      work+=(U(2)<<adj[v].size())*(1+bucket[v].size()+arrivals[v]);
      need(work<=6000000,"incidence work");
      if(!adj[v].empty())++arrivals[first_in(adj[v])];
    }
    mpz_class result=1;
    Scope slot(adj.size());
    for(unsigned v:order){
      timer.check();
      Factor next;
      next.vars.assign(adj[v].begin(),adj[v].end());
      slot[v]=0;
      for(unsigned i=0;i<next.vars.size();++i)slot[next.vars[i]]=i+1;
      const unsigned size=2u<<next.vars.size();
      std::vector<mpz_class> product(size,1);
      Scope index(size);
      for(const auto& f:bucket[v]){
        if(f.values.empty()){
          unsigned bad=0,free=size-1;
          for(unsigned i=0;i<f.vars.size();++i){
            unsigned bit=1u<<slot[f.vars[i]];
            free&=~bit;
            if(f.forbidden&(1u<<i))bad|=bit;
          }
          // Set all extensions of this forbidden tuple to zero.
          for(unsigned t=free;;t=(t-1)&free){
            if(!(t&4095))timer.check();
            product[t|bad]=0;
            if(!t)break;
          }
        }else{
          std::array<unsigned,17> step{};
          for(unsigned i=0;i<f.vars.size();++i)step[slot[f.vars[i]]]=1u<<i;
          for(unsigned t=0;t<size;++t){
            if(!(t&4095))timer.check();
            if(t)index[t]=index[t&(t-1)]|step[std::countr_zero(t)];
            product[t]*=f.values[index[t]];
          }
        }
      }
      bucket[v].clear();
      next.values.resize(size/2);
      for(unsigned t=0;t<size;t+=2){
        if(!(t&4095))timer.check();
        // Each declared variable, including an unused one, receives its
        // literal weight once when eliminated. A private indicator always
        // contributes [1,-1] regardless of the original pricing.
        if(v>=original)next.values[t/2]=product[t]-product[t+1];
        else if(prices.empty())next.values[t/2]=product[t]+product[t+1];
        else next.values[t/2]=product[t]*prices[v][0]+product[t+1]*prices[v][1];
      }
      if(next.vars.empty())result*=next.values.front();
      else bucket[first_in(next.vars)].push_back(std::move(next));
    }
    return result;
  }
public:
  Counter(const Clock& c,unsigned n,const Prices& w):timer(c),original(n),prices(w),adj(n){}
  mpz_class run(const generic::CNF& cnf,unsigned threshold,std::string& detail){
    indicators(cnf.n,cnf.cls,threshold,[&](std::span<const int> row){
      if(!(initial.size()&255))timer.check();
      Factor f;
      for(int x:row){
        if(x<0)f.forbidden|=1u<<f.vars.size();
        unsigned v=std::abs(x)-1;
        if(v==adj.size())adj.emplace_back();
        f.vars.push_back(v);
      }
      add(std::move(f));
    });
    timer.check();
    plan();
    auto result=evaluate();
    timer.check();
    detail="incidence-elimination rows "+std::to_string(adj.size()-original)
        +" width "+std::to_string(width);
    return result;
  }
};

inline Result solve(const generic::CNF& cnf,const Clock& timer,std::string& detail,
                    const Prices& prices={}){
  if(!prices.empty() && prices.size()!=cnf.n)return {};
  if(cnf.n<4 || cnf.n>4096 || cnf.cls.size()>12000 || cnf.cls.size()>5*cnf.n)return {};
  unsigned terms=0,short_rows=0,ternary=0;
  Scope seen(cnf.n+1);
  unsigned id=0;
  for(const auto& c:cnf.cls){
    ++id;
    if(c.empty() || c.size()>128 || (terms+=c.size())>32000)return {};
    short_rows+=c.size()<=2;
    ternary+=c.size()==3;
    for(int x:c){
      if(!x || x < -int(cnf.n) || x>int(cnf.n))return {};
      unsigned v=std::abs(x);
      if(seen[v]==id)return {};
      seen[v]=id;
    }
  }
  // Skip dense unstructured instances before forming a graph.
  if(terms>12*cnf.n || (!short_rows && cnf.cls.size()>2*cnf.n))return {};
  timer.check();
  try{
    return Counter(timer,cnf.n,prices).run(cnf,3,detail);
  }catch(const Unsupported&){timer.check();}
  if(ternary && short_rows && cnf.cls.size()<=2*cnf.n)
    return Counter(timer,cnf.n,prices).run(cnf,2,detail);
  return {};
}
} // namespace Structural::witness::incidence
