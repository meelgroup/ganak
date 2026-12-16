// SPDX-License-Identifier: MIT
#pragma once
#include "join.hpp"
#include "transversals.hpp"
namespace Structural::partitions {
inline Result solve(unsigned n,const Clauses& clauses,Deadline until,std::string& detail){
  // Call only on normalized ordinary full-model CNF, as for the other
  // structural modules. No variables or clauses are removed on a miss.
  if(n<3 || n>1024 || clauses.size()<n || clauses.size()>40000)return {};
  Guard budget{until};
  try{
    budget.check();
    Incidence input(int(n),clauses,budget);
    auto seeds=cliques(input.near,input.q,0,budget);
    std::optional<Problem> fallback;
    for(auto& seed:seeds)try{
      auto p=input.decode(seed);
      if(!fallback)fallback=p;
      auto shape=axes(p,budget);
      auto [numerator,denominator]=clue_fraction(p,budget);
      if(!numerator){detail="inconsistent clique";return mpz_class(0);}
      std::string info;
      auto z=contract(shape,budget,info);
      z*=numerator;
      require(z%denominator==0);z/=denominator;
      budget.check();
      detail=info+" residual="+std::to_string(p.failures.size());
      return z;
    }catch(const Miss&){}
    if(fallback && !fallback->lines.empty())try{
      Transversals problem(*fallback,budget);
      auto z=constrained(*fallback,budget,[&](const V& allowed){return problem.count(allowed);});
      budget.check();
      detail="independent transversals cells="+std::to_string(fallback->m)+
             " values="+std::to_string(input.q)+" residual="+std::to_string(fallback->failures.size());
      return z;
    }catch(const Miss&){}
    if(fallback && fallback->m<=64){
      auto z=list_count(*fallback,budget);
      budget.check();
      detail="color orbits cells="+std::to_string(fallback->m)+" values="+std::to_string(input.q);
      return z;
    }
  }catch(const Miss&){}catch(const Limit&){}catch(const std::bad_alloc&){}
  return {};
}
} // namespace Structural::partitions
