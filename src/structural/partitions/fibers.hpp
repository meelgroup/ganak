// SPDX-License-Identifier: MIT
// Incidence reconstruction and certification of interchangeable values.
#pragma once
#include "../api.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>
#include <utility>
namespace Structural::partitions {
using V=std::vector<int>;
using Lists=std::vector<V>;
using Graph=std::vector<std::vector<unsigned char>>;
using Word=uint64_t;
struct Miss{};
struct Limit{};
inline void require(bool test){if(!test)throw Miss{};}
struct Guard {
  Deadline deadline;
  unsigned ticks=0;
  void check() const {if(std::chrono::steady_clock::now()>=deadline)throw Limit{};}
  void tick(unsigned k=1){
    if((ticks+=k)>=4096){ticks=0;check();}
  }
};

// Enumerate cliques of the requested size in a candidate set. Truncation
// can only cause a decline, never establish a universal fact.
inline Lists cliques(const Graph& graph,int width,int seed,Guard& budget){
  Lists result;
  V current,all;
  if(seed>=0)current.push_back(seed);
  for(unsigned i=0;i<graph.size();++i)
    if(seed<0 || graph[seed][i])all.push_back(int(i));
  unsigned nodes=0;
  auto visit=[&](auto&& self,const V& pool)->void{
    require(++nodes<=80000);
    budget.tick(1+pool.size());
    if(int(current.size())==width){
      require(result.size()<2000);
      result.push_back(current);return;
    }
    for(size_t j=0;current.size()+pool.size()-j>=size_t(width);++j){
      V next;int x=pool[j];
      for(size_t i=j+1;i<pool.size();++i)if(graph[x][pool[i]])next.push_back(pool[i]);
      current.push_back(x);self(self,next);current.pop_back();
    }
  };
  visit(visit,all);
  return result;
}

// Disjoint exact partitions of all cells by candidate cliques.
template<class Callback> bool partitions_of(int n,const Lists& groups,Guard& budget,Callback visit){
  Lists incidence(n);
  for(size_t j=0;j<groups.size();++j)for(int x:groups[j])incidence[x].push_back(int(j));
  V covered(n);
  Lists chosen;
  unsigned nodes=0;
  auto search=[&](auto&& self,int start)->bool{
    require(++nodes<=50000);
    while(start<n && covered[start])++start;
    if(start==n)return visit(chosen);
    budget.tick(incidence[start].size()+1);
    for(int id:incidence[start]){
      auto& g=groups[id];
      if(std::any_of(g.begin(),g.end(),[&](int i){return covered[i];}))continue;
      for(int i:g)covered[i]=1;
      chosen.push_back(g);
      if(self(self,start+1))return true;
      chosen.pop_back();
      for(int i:g)covered[i]=0;
    }
    return false;
  };
  return search(search,0);
}

struct Problem {
  int q=0,m=0;
  Graph conflicts;
  Lists lines;
  V allowed;
  // A disjunction fails exactly when all these domain restrictions hold.
  std::vector<std::vector<std::pair<int,int>>> failures;
};

// Arbitrary residual clauses can be retained as predicates on values.
// Inclusion-exclusion allows overlapping failures with repeated cells.
template<class Count> mpz_class constrained(const Problem& p,Guard& budget,Count visit){
  mpz_class result=0;
  require(p.failures.size()<=8);
  for(unsigned subset=0;subset<(1u<<p.failures.size());++subset){
    budget.tick(p.m+1);
    auto allowed=p.allowed;
    for(unsigned j=subset;j;j&=j-1)
      for(auto [cell,mask]:p.failures[std::countr_zero(j)])allowed[cell]&=mask;
    if(std::find(allowed.begin(),allowed.end(),0)!=allowed.end())continue;
    if(std::popcount(subset)&1)result-=visit(allowed);
    else result+=visit(allowed);
  }
  require(result>=0);
  return result;
}
struct Incidence {
  int n,q=0;
  Graph near;
  Lists adj;
  std::set<V> covers;
  V polarity,units;
  Lists extra;
  Guard& budget;
  Incidence(int count,const Clauses& clauses,Guard& timer)
    :n(count),polarity(n),budget(timer){
    // Propose a domain size and local polarities from the dominant
    // cover and exclusion clauses. These votes establish no facts.
    std::array<int,13> length{};
    for(const V& c:clauses){
      budget.tick();
      require(!c.empty() && c.size()<=64);
      for(int x:c)require(x && x>=-n && x<=n);
      if(c.size()<=12)++length[c.size()];
    }
    for(int k=3;k<=12;++k)if(n%k==0 && length[k]>=n/k &&
        length[2]>=n*(k-1)/2 && (!q || length[k]>length[q]))q=k;
    require(q && n/q<=144 && size_t(length[1]+length[2]+length[q]+8)>=clauses.size());
    for(const V& c:clauses)if(c.size()==2 || int(c.size())==q){
      for(int x:c)polarity[std::abs(x)-1]+=((x>0)==(c.size()>2))?1:-1;
    }
    for(int& s:polarity)s=s>=0?1:-1;
    near.assign(n,std::vector<unsigned char>(n));
    for(auto& c:clauses){
      if(c.size()==1){units.push_back(c.front());continue;}
      bool core=c.size()==2 || int(c.size())==q;
      for(int x:c)core&=polarity[std::abs(x)-1]==(((x>0)==(c.size()>2))?1:-1);
      if(!core){
        require(extra.size()<8 && c.size()<=64);
        extra.push_back(c);continue;
      }
      V v;
      for(int x:c)v.push_back(std::abs(x)-1);
      std::sort(v.begin(),v.end());
      require(std::adjacent_find(v.begin(),v.end())==v.end());
      if(v.size()>2)covers.insert(v);
      budget.tick(v.size()*v.size());
      for(int x:v)for(int y:v)if(x!=y)near[x][y]|=(v.size()==2?2:1);
    }
    adj.resize(n);
    for(int x=0;x<n;++x){
      budget.tick(n);
      for(int y=0;y<n;++y)if(near[x][y])adj[x].push_back(y);
      require(int(adj[x].size())>=q-1 && int(adj[x].size())<=q-1+n/q-1);
    }
  }

  // Orient one clique as a cell. In K_q square H, a neighbor outside a
  // cell determines a complete matching to another cell via four-cycles.
  // Transport values around all cycles and check the whole product graph.
  Problem decode(const V& seed) const {
    Lists cells{seed};
    cells.reserve(n/q);
    V owner(n,-1),value(n,-1);
    for(int k=0;k<q;++k){owner[seed[k]]=0;value[seed[k]]=k;}
    for(int i=0;i<int(cells.size());++i){
      const auto& cell=cells[i];
      for(int x:cell)for(int y:cell)if(x!=y)require(near[x][y]);
      for(int y:adj[cell[0]])if(owner[y]!=i){
        if(owner[y]!=-1){require(value[y]==0);continue;}
        V next{y};
        for(int k=1;k<q;++k){
          int z=-1;
          budget.tick(adj[y].size());
          for(int u:adj[y])if(owner[u]!=i && near[cell[k]][u]){
            require(z==-1);z=u;
          }
          require(z!=-1);
          next.push_back(z);
        }
        for(int k=0;k<q;++k){
          int x=next[k];require(owner[x]==-1);
          owner[x]=int(cells.size());value[x]=k;
        }
        cells.push_back(std::move(next));
      }
    }
    int m=int(cells.size());
    require(m*q==n);
    Problem p;
    p.q=q;p.m=m;p.allowed.assign(m,(1<<q)-1);
    p.conflicts.assign(m,std::vector<unsigned char>(m));
    for(int x=0;x<n;++x)for(int y:adj[x])if(owner[x]!=owner[y]){
      require(value[x]==value[y]);
      p.conflicts[owner[x]][owner[y]]=1;
    }
    Graph forced(m,std::vector<unsigned char>(m));
    for(int i=0;i<m;++i)for(int j=0;j<i;++j)if(p.conflicts[i][j]){
      bool neg=true;
      for(int k=0;k<q;++k){
        int flags=near[cells[i][k]][cells[j][k]];
        require(flags);neg&=bool(flags&2);
      }
      forced[i][j]=forced[j][i]=neg;
    }
    // A lower and an upper partition force precisely m selected atoms.
    // At least one must consist of cells, so each cell has one value.
    // Additional complete color covers on q cells force a permutation.
    bool lower=true,upper=true;
    for(V c:cells){
      std::sort(c.begin(),c.end());
      lower&=bool(covers.count(c));
      for(int x:c)for(int y:c)if(x!=y)upper&=bool(near[x][y]&2);
    }
    require(lower || upper);
    p.lines=cliques(p.conflicts,q,-1,budget);
    Lists positive,negative;
    for(auto& g:p.lines){
      bool cov=true,neg=true;
      budget.tick(q*q);
      for(int k=0;k<q && cov;++k){
        V t;for(int i:g)t.push_back(cells[i][k]);
        std::sort(t.begin(),t.end());
        cov=covers.count(t);
      }
      for(int i:g)for(int j:g)if(i!=j)neg&=bool(forced[i][j]);
      if(neg)negative.push_back(g);
      if(cov)positive.push_back(g);
    }
    auto exists=[](const Lists&){return true;};
    require(lower || partitions_of(m,positive,budget,exists));
    require(upper || partitions_of(m,negative,budget,exists));
    for(auto& g:positive)for(int i:g)for(int j:g)if(i!=j)forced[i][j]=1;
    require(forced==p.conflicts);
    // Conversely every input cover is a q-clique in the checked product,
    // hence either a complete cell or one value on a permutation scope.
    for(int lit:units){
      int x=std::abs(lit)-1,mask=1<<value[x];
      p.allowed[owner[x]]&=((lit>0)==(polarity[x]>0))?mask:~mask;
    }
    for(auto& c:extra){
      auto& failed=p.failures.emplace_back();
      for(int lit:c){
        int x=std::abs(lit)-1,mask=1<<value[x];
        failed.emplace_back(owner[x],((lit>0)==(polarity[x]>0))?~mask:mask);
      }
    }
    return p;
  }
};

// A shape-free fallback on certified conflict graphs. Sort the lists of
// cells still allowing each color. Equal keys are identical up to a global
// relabeling, and repeated colors in a branch retain full multiplicity.
inline mpz_class list_count(const Problem& p,Guard& budget){
  using Column=std::array<Word,3>;
  using Key=std::vector<Column>;
  std::map<Key,mpz_class> memo;
  V degree(p.m);
  for(int i=0;i<p.m;++i){
    if(!p.allowed[i])return 0;
    for(int j=0;j<p.m;++j)degree[i]+=p.conflicts[i][j];
  }
  unsigned nodes=0;
  auto count=[&](auto&& self,const V& domain)->mpz_class{
    require(++nodes<=60000);
    budget.tick(p.m+1);
    Key key(p.q);
    int cell=-1,best=100;
    for(int i=0;i<p.m;++i)if(domain[i]){
      int d=std::popcount(unsigned(domain[i]));
      if(d<best || (d==best && degree[i]>degree[cell])){cell=i;best=d;}
      for(unsigned mask=domain[i];mask;mask&=mask-1)
        key[std::countr_zero(mask)][i/64]|=Word(1)<<(i%64);
    }
    if(cell<0)return 1;
    std::sort(key.begin(),key.end());
    auto found=memo.find(key);
    if(found!=memo.end())return found->second;
    mpz_class result=0;
    for(int mask=domain[cell];mask;mask&=mask-1){
      int bit=mask&-mask;
      V next=domain;
      next[cell]=0;bool live=true;
      for(int j=0;j<p.m;++j)if(next[j] && p.conflicts[cell][j]){
        next[j]&=~bit;
        if(!next[j]){live=false;break;}
      }
      if(live)result+=self(self,next);
    }
    if(memo.size()<20000)memo.emplace(std::move(key),result);
    return result;
  };
  return constrained(p,budget,[&](const V& allowed){return count(count,allowed);});
}
} // namespace Structural::partitions
