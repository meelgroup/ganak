// SPDX-License-Identifier: MIT
#pragma once
#include "../api.hpp"
#include "domains.hpp"

namespace Structural::witness::domains {
// Inclusion-exclusion selects failed crossing clauses. All component
// fragments of each selected clause must be false simultaneously.
inline Layout interfaces(const CNF& cnf,unsigned threshold,Work& work){
  return separate(cnf,{128,max_blocks,128,Fragment::violated},
      [&](size_t j){return cnf.cls[j].size()>threshold;},
      [&](size_t amount){work.pay(amount);});
}
inline mpz_class contract(const Layout& l,Work& work){
  std::vector<Product> products;
  products.reserve(l.parts.size());
  std::vector<Table> tables;
  for(const auto &[_,p]:l.parts){
    products.push_back(compile(p,l.rows,work));
    tables.emplace_back(products.back(),work);
    if(!tables.back().viable())return 0;
  }
  std::map<IDs,mpz_class> states{{IDs{},1}};
  for(unsigned r=0;r<l.rows;++r){
    std::map<IDs,mpz_class> next;
    for(const auto& [ids,mass]:states)if(mass!=0){
      work.pay(16+tables.size());
      IDs child=ids;
      bool possible=true;
      for(unsigned j=0;j<tables.size();++j)if(products[j].present>>r&1){
        child[j]=tables[j].add(ids[j],r);
        if(child[j]<0){possible=false;break;}
      }
      if(child==ids)continue;
      next[ids]+=mass;
      if(possible)next[child]-=mass;
      need(next.size()<=32768,"cut states");
    }
    next.swap(states);
  }
  mpz_class result=0;
  for(auto& [ids,mass]:states)if(mass!=0){
    work.pay(32);
    for(unsigned j=0;j<tables.size();++j)mass*=as_mpz(tables[j].count(ids[j]));
    result+=mass;
  }
  return result;
}
inline Result cuts(const CNF& cnf,const Clock& timer,std::string& detail){
  if(cnf.n<20 || cnf.n>768 || cnf.cls.size()>12000)return {};
  std::array<unsigned,7> hist{};
  size_t literals=0;
  for(auto& c:cnf.cls){
    if(c.empty() || c.size()>128 || (literals+=c.size())>120000)return {};
    for(int t:c)if(!t || t < -int(cnf.n) || t>int(cnf.n))return {};
    ++hist[std::min<size_t>(6,c.size())];
  }
  // Restrict speculative work on unrelated formulas.
  Clock slice{std::min(timer.deadline,std::chrono::steady_clock::now()+std::chrono::milliseconds(100))};
  Work work{slice,5000000};
  for(unsigned w=2;w<=5;++w)if(hist[w]){
    try{
      slice.check();
      auto layout=interfaces(cnf,w,work);
      auto z=contract(layout,work);
      slice.check();
      detail="domain-cut rows "+std::to_string(layout.rows)+" blocks "+std::to_string(layout.parts.size());
      return z;
    } catch (const Unsupported&) {slice.check();}
  }
  return {};
}
} // namespace Structural::witness::domains
