// SPDX-License-Identifier: MIT
#pragma once
#include "walsh.hpp"
#include "projected.hpp"
namespace Structural::circuit {
// Walsh character sum of a quadratic Boolean polynomial, using
// sum_{x,y} (-1)^(xy+xA+yB+C) = 2 (-1)^(AB+C).
inline mpz_class character(const Set& vars,Poly p,Budget& budget){
  unsigned power=vars.size();
  for(;;){
    budget.add(2+p.size());
    auto pair=std::find_if(p.begin(),p.end(),[](auto& t){return t.size()==2;});
    if(pair==p.end()){
      const bool negative=p.erase(V{});
      if(!p.empty())return 0;
      mpz_class v=mpz_class(1)<<power;
      return negative?-v:v;
    }
    const int x=(*pair)[0],y=(*pair)[1];
    p.erase(pair);
    Poly a,b;
    for(auto it=p.begin();it!=p.end();){
      V t=*it;
      auto pos=std::find_if(t.begin(),t.end(),[&](int v){return v==x || v==y;});
      if(pos==t.end()){++it;continue;}
      auto& f=*pos==x?a:b;
      t.erase(pos);f.insert(t);it=p.erase(it);
    }
    toggle(p,mult(a,b,budget));
    --power;
  }
}
inline mpz_class quadratic(const Reduced& r,Budget& budget){
  need(r.variables.size()<=1024 && r.linear.empty());
  size_t cost=r.eq.size();
  for(auto& c:r.residual)cost+=1+c.size();
  need(cost<=14);
  auto test=[](const Poly& p){for(auto& t:p)need(t.size()<=2);};
  for(auto& p:r.eq)test(p);
  for(auto& c:r.residual)for(auto& p:c)test(p);
  mpz_class total=0;
  // Inclusion-exclusion over failed OR clauses. Every included clause
  // requires *all* its polynomials to vanish.
  for(unsigned mask=0;mask<(1u<<r.residual.size());++mask){
    Clause rows=r.eq;
    for(unsigned j=0;j<r.residual.size();++j)if((mask>>j)&1)
      rows.insert(rows.end(),r.residual[j].begin(),r.residual[j].end());
    Poly p;
    mpz_class sum=character(r.variables,p,budget);
    for(unsigned i=1;i<(1u<<rows.size());++i){
      toggle(p,rows[std::countr_zero(i)]);
      sum+=character(r.variables,p,budget);
    }
    need(sum>=0 && mpz_divisible_2exp_p(sum.get_mpz_t(),rows.size()));
    sum>>=rows.size();
    if(std::popcount(mask)&1)total-=sum;else total+=sum;
  }
  need(total>=0);return total;
}
inline Result solve(unsigned n,const Clauses& clauses,Deadline until,std::string& detail){
  if(n<3 || n>16000 || clauses.size()<3 || clauses.size()>70000)return {};
  Budget budget{until};
  // Every complete AND gate needs both a nonbinary clause and binaries.
  size_t bins=0,wide=0,volume=0;
  for(const auto& c:clauses){
    bins+=c.size()==2;wide+=c.size()>=3 && c.size()<=12;
    if((volume+=c.size())>450000)return {};
  }
  if(bins<2 || !wide || (n>96 && (wide<n/16 || bins<n/12)))return {};
  try{
    budget.check();
    Network g(int(n),clauses,budget);
    if(n>96 && g.gates.size()<n/32)return {};
    if (auto z=cut::solve(g,until,detail)) return z;
    budget.check();
    for(int path=0;path<2;++path)try{
      auto r=path?cones(g,budget):g.dag(budget);
      // Verify that no constraint still refers to an eliminated bit.
      for(auto& p:r.eq)for(auto& t:p)for(int x:t)need(r.variables.count(x));
      for(auto& c:r.residual)for(int x:support(c))need(r.variables.count(x));
      for(auto& e:r.linear)for(int x:e)need(!x || r.variables.count(x));
      std::string kind;
      mpz_class z;
      try{z=walsh::solve(n,r,budget,kind);}
      catch(const Miss&){z=quadratic(r,budget);kind="quadratic";}
      budget.check();
      need(z>=0 && z<=(mpz_class(1)<<n));
      detail=kind+" gates="+std::to_string(g.gates.size())+" parity="+std::to_string(g.xors.size())+
              (path?" elimination":" dag");
      return z;
    }catch(const Miss&){}
  }catch(const Miss&){}catch(const Limit&){}catch(const std::bad_alloc&){}
  return {};
}
} // namespace Structural::circuit
