// SPDX-License-Identifier: MIT
#pragma once
#include "generic.hpp"
#include "../elimination.hpp"

namespace Structural::witness::incidence {
using Scope=elimination::Scope;
using Prices=elimination::Prices<mpz_class>;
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
  // Retain a small budget for the ordinary residual hook. The same
  // evaluator is used with wider limits for projected and weighted roots.
  const elimination::Budget budget{16,300000,6000000,96u<<20};
  for (unsigned threshold : {3u,2u}) {
    if (threshold==2 && !(ternary && short_rows && cnf.cls.size()<=2*cnf.n)) break;
    try {
      return elimination::Counter<mpz_class>(timer.deadline,cnf.n,prices,{},budget)
              .run(cnf.cls,threshold,detail);
    } catch (const elimination::Limit&) { timer.check(); }
  }
  return {};
}
} // namespace Structural::witness::incidence
