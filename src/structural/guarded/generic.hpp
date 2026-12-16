// SPDX-License-Identifier: MIT
#pragma once
#include "split.hpp"
#include "../truth_table.hpp"
#include "../disjoint_sets.hpp"
#include <numeric>
#include <set>
namespace Structural::witness::generic {
using Clause=std::vector<int>;
using Clauses=std::vector<Clause>;
struct CNF {
  unsigned n=0;
  const Clauses& cls;
};
struct System {
  unsigned rows=0;
  std::map<Hist,unsigned> types;
  mpz_class independent=1;
};
struct Guard {
  int active; // local selector slot or -1 for unconditional CNF clauses
  Clause terms;
};
struct Part {
  std::vector<unsigned> local;
  std::vector<unsigned> rows;
  std::vector<Guard> guards;
};
// Arbitrary local constraints, with implication guards allowing optional
// private witnesses. Enumerate 64 assignments per word. No assumption of
// pair variables, literal signs, uniform block width or row duplication.
inline Hist enumerate(const Part& p,const Clock &timer,U &cost){
  unsigned n=p.local.size();
  need(n<=24,"private width");
  unsigned count=1u<<n;
  U work=U(count)*(1+p.rows.size());
  for(const auto &g:p.guards)work+=U(1+g.terms.size())*((count+63)/64);
  need(work<=cost,"private work cap");cost-=work;
  // On large local CNFs a single word can cost millions of literal
  // visits. Poll proportionally to that cost as well as assignment count.
  const U word_work=work/((count+63)/64);
  U ticks=0;
  Hist h;
  std::vector<U> active(p.rows.size());
  for(unsigned base=0;base<count;base+=64){
    if(!(base&16383)){timer.check();need(h.size()<=250000,"support count");}
    if((ticks+=word_work)>=1048576){ticks=0;timer.check();}
    U valid=truth::valid(n);
    std::fill(active.begin(),active.end(),valid);
    for(const auto &g:p.guards){
      const U sat=truth::clause(g.terms,base);
      if(g.active==-1)valid&=sat;
      else active[g.active]&=sat;
      if(!valid)break;
    }
    if(p.rows.empty()){h[0]+=std::popcount(valid);continue;}
    for(;valid;valid&=valid-1){
      U bit=valid&-valid;
      Mask s=0;
      for(unsigned j=0;j<p.rows.size();j++)if(active[j]&bit)s|=Mask(1)<<p.rows[j];
      ++h[s];
    }
  }
  return h;
}
struct Layout {
  unsigned rows;
  std::map<unsigned,Part> parts;
};
// A cut proposes clauses to remove when discovering connected components.
// Recheck every clause afterwards. A selected clause may still be local.
// Each crossing row gets one fragment per incident component. Coverage
// uses that disjunction directly. Inclusion-exclusion conditions on its
// failure, a conjunction of negated literals with the same row number.
enum class Fragment { satisfied, violated };
struct CutLimits {
  unsigned rows, blocks, width;
  Fragment event;
};
template<class Selected,class Charge>
Layout separate(const CNF& cnf,CutLimits limit,Selected selected,Charge charge){
  DisjointSets part(cnf.n+1);
  for(size_t j=0;j<cnf.cls.size();++j)if(!selected(j)){
    const auto& c=cnf.cls[j];
    charge(c.size());
    for(int t:c)part.join(std::abs(c.front()),std::abs(t));
  }
  std::vector<int> slot(cnf.n+1);
  Layout layout{};
  for(unsigned v=1;v<=cnf.n;++v){
    auto& p=layout.parts[part.root(v)];
    need(layout.parts.size()<=limit.blocks && p.local.size()<limit.width,"cut components");
    p.local.push_back(v);
    slot[v]=p.local.size();
  }
  need(layout.parts.size()>=2,"uncut");
  for(const auto& c:cnf.cls){
    charge(c.size());
    unsigned head=part.root(std::abs(c.front()));
    if(std::all_of(c.begin(),c.end(),[&](int t){return part.root(std::abs(t))==head;})){
      auto& local=layout.parts.at(head).guards.emplace_back(Guard{-1,{}});
      for(int t:c)local.terms.push_back(t<0?-slot[-t]:slot[t]);
      continue;
    }
    need(layout.rows<limit.rows,"cut rows");
    for(int t:c){
      auto& p=layout.parts.at(part.root(std::abs(t)));
      const int x=t<0?-slot[-t]:slot[t];
      if(p.rows.empty() || p.rows.back()!=layout.rows){
        if(limit.event==Fragment::satisfied)p.guards.push_back({int(p.rows.size()),{}});
        p.rows.push_back(layout.rows);
      }
      if(limit.event==Fragment::satisfied)p.guards.back().terms.push_back(x);
      else p.guards.push_back({int(p.rows.size()-1),{-x}});
    }
    ++layout.rows;
  }
  need(layout.rows,"no crossing");
  return layout;
}

// A bridge clause requires at least one active selector literal. Every
// selector must occur once there, then only with the opposite sign in
// local clauses containing no other selector. The threshold affects
// detection only. All occurrences are checked after choosing bridges.
inline Layout extract(const CNF& cnf,unsigned threshold=2,const Clock* timer=nullptr) {
  const int n=cnf.n;
  need(n>0 && n<=8192 && !cnf.cls.empty() && cnf.cls.size()<=150000,"CNF dimensions");
  std::vector<unsigned> counts(2*n+1);
  size_t literals=0,steps=0;
  for(auto &c:cnf.cls) {
    if(timer && !(++steps&1023))timer->check();
    need(!c.empty() && c.size()<=128 && (literals+=c.size())<=2000000,"clause size");
    for(int t:c){
      need(t && t>=-n && t<=n,"bad literal");
      ++counts[n+t];
    }
  }
  std::vector<int> active(n+1),row(n+1,-1),slot(n+1,-1);
  unsigned rows=0;
  std::vector<bool> bridge;
  DisjointSets part(n+1);
  for(auto &c:cnf.cls){
    if(timer && !(++steps&1023))timer->check();
    bool is=std::all_of(c.begin(),c.end(),[&](int t){
      return counts[n+t]==1 && counts[n-t]>=threshold;
    });
    bridge.push_back(is);
    if(is){
      for(int t:c){
        unsigned x=std::abs(t);
        need(row[x]==-1,"ambiguous selector");
        active[x]=t;row[x]=int(rows);
      }
      ++rows;
    }else{
      for(int t:c)part.join(std::abs(c.front()),std::abs(t));
    }
  }
  need(rows>=1 && rows<=256,"coverage row limit");
  std::map<unsigned,Part> groups;
  for(int x=1;x<=n;x++){
    auto &g=groups[part.root(x)];
    if(active[x]){
      need(std::find(g.rows.begin(),g.rows.end(),row[x])==g.rows.end(),"shared-row selectors within one component");
      slot[x]=g.rows.size();
      g.rows.push_back(row[x]);
    }else{
      slot[x]=g.local.size()+1;
      g.local.push_back(x);
    }
  }
  for(size_t j=0;j<cnf.cls.size();j++)if(!bridge[j]){
    if(timer && !(++steps&1023))timer->check();
    auto &c=cnf.cls[j];
    auto &g=groups.at(part.root(std::abs(c.front())));
    Guard guard{-1,{}};
    for(int t:c){
      unsigned x=std::abs(t);
      if(!active[x])guard.terms.push_back(t<0?-slot[x]:slot[x]);
      else{
        need(active[x]==-t && guard.active==-1,"nonlocal selector dependency");
        guard.active=slot[x];
      }
    }
    g.guards.push_back(std::move(guard));
  }
  return {rows,std::move(groups)};
}
inline System decode(const Layout &layout,const Clock &timer) {
  need(layout.rows<=128,"coverage row limit");
  System system;system.rows=layout.rows;
  U remaining=250000000;
  for(auto &[_,group]:layout.parts) {
    auto h=enumerate(group,timer,remaining);
    if(group.rows.empty())system.independent*=as_mpz(h[0]);
    else if(h.empty())system.independent=0;
    else ++system.types[std::move(h)];
  }
  return system;
}
}
