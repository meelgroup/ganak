// SPDX-License-Identifier: MIT
#pragma once
#include "generic.hpp"

namespace Structural::witness::separator {
using namespace generic;

// Removing a few clauses can expose small independent components even
// when selectors are shared, forced or occur together in the same row.
// The proposal is only a heuristic. Every clause is checked either as a
// local constraint or as the disjunction of its component fragments.
inline mpz_class count(const CNF& cnf, const std::vector<bool>& cut,
                       const Clock& timer, unsigned& rows, unsigned& blocks) {
  Partition d(cnf.n);
  for(size_t j=0;j<cnf.cls.size();++j)if(!cut[j]){
    const auto& c=cnf.cls[j];
    for(int t:c)d.link(std::abs(c.front()),std::abs(t));
  }
  std::map<unsigned,Part> parts;
  std::vector<int> slot(cnf.n+1);
  for(unsigned v=1;v<=cnf.n;++v){
    auto& p=parts[d.root(v)];
    p.local.push_back(v);
    need(p.local.size()<=18,"separator width");
    slot[v]=int(p.local.size());
  }
  rows=0;
  for(size_t j=0;j<cnf.cls.size();++j){
    const auto& c=cnf.cls[j];
    std::map<unsigned,Clause> fragments;
    for(int t:c){
      unsigned v=std::abs(t);
      fragments[d.root(v)].push_back(t<0?-slot[v]:slot[v]);
    }
    const bool crosses=fragments.size()>1;
    for(auto& [id,terms]:fragments){
      auto& p=parts.at(id);
      // enumerate() sets this bit exactly when the local disjunction
      // holds. Each component has one fragment per crossing clause.
      p.guards.push_back({crosses?int(p.rows.size()):-1,std::move(terms)});
      if(crosses)p.rows.push_back(rows);
    }
    rows+=crosses;
  }
  need(rows>0 && rows<=16,"separator rows");
  blocks=0;
  unsigned connected=0;
  for(const auto& [_,p]:parts)if(!p.rows.empty()){
    ++blocks;
    connected+=p.local.size()>=2;
  }
  need(connected>=2 && blocks<=32,"separator components");
  timer.check();
  // At most 2^16 terms. Stream one component through a subset zeta
  // transform at a time, avoiding any bound on the number of different
  // component types. In every transform cell we count a subset of the
  // assignments on <=18 bits. Only the products and signed sum need GMP.
  const unsigned size=1u<<rows;
  std::vector<mpz_class> products(size,1);
  std::vector<unsigned> cumulative(size);
  mpz_class independent=1;
  U remaining=64000000;
  for(const auto& [_,p]:parts){
    timer.check();
    auto h=enumerate(p,timer,remaining);
    if(p.rows.empty()){
      independent*=as_mpz(h[0]);
      if(independent==0)return 0;
      continue;
    }
    if(h.empty())return 0;
    std::fill(cumulative.begin(),cumulative.end(),0);
    for(const auto& [mask,mass]:h)cumulative[unsigned(mask)]=unsigned(mass);
    // After processing bit b, allow that bit to be either set or clear.
    // The global row IDs in the masks also handle missing fragments.
    for(unsigned bit=1;bit<size;bit<<=1){
      timer.check();
      for(unsigned base=0;base<size;base+=2*bit)
        for(unsigned j=0;j<bit;++j)
          cumulative[base+bit+j]+=cumulative[base+j];
    }
    for(unsigned t=0;t<size;++t)products[t]*=cumulative[t];
  }
  // For a tuple satisfying exactly rows U, sum (-1)^|R-T| over T
  // containing U. This is one for full coverage and zero otherwise.
  // Local selectors have already been counted as Boolean variables.
  mpz_class total=0;
  for(unsigned t=0;t<size;++t){
    if((rows-std::popcount(t))&1)total-=products[t];
    else total+=products[t];
  }
  return independent*total;
}

inline Result solve(const CNF& cnf, const Clock& timer, std::string& detail){
  if(cnf.n<4 || cnf.n>1024 || cnf.cls.size()>10000)return {};
  const int n=int(cnf.n);
  std::vector<unsigned> freq(2*n+1);
  size_t longest=0, literals=0;
  for(const auto& c:cnf.cls){
    if(c.empty() || c.size()>128 || (literals+=c.size())>100000)return {};
    longest=std::max(longest,c.size());
    for(int t:c){
      if(!t || t < -n || t>n)return {};
      ++freq[n+t];
    }
  }
  // Try singleton-polarity rows, the longest clauses, then mixtures
  // of wide rows over binary local constraints.
  std::vector<bool> rare,wide,mixed_width;
  rare.reserve(cnf.cls.size());
  wide.reserve(cnf.cls.size());
  mixed_width.reserve(cnf.cls.size());
  unsigned nr=0,nw=0,nm=0;
  for(const auto& c:cnf.cls){
    rare.push_back(c.size()>=2 && std::all_of(c.begin(),c.end(),[&](int t){
      return freq[n+t]==1 && freq[n-t]>=1;
    }));
    wide.push_back(longest>=3 && c.size()==longest);
    mixed_width.push_back(c.size()>=3);
    nm+=mixed_width.back();
    nr+=rare.back();
    nw+=wide.back();
  }
  auto attempt=[&](const std::vector<bool>& cut, unsigned candidates)->Result{
    if(!candidates || candidates>16 || candidates+2>cnf.cls.size())return {};
    timer.check();
    try{
      unsigned rows,blocks;
      auto z=count(cnf,cut,timer,rows,blocks);
      timer.check();
      detail="clause-separator rows "+std::to_string(rows)+" blocks "+std::to_string(blocks);
      return z;
    }catch(const Unsupported&){timer.check();return {};}
  };
  if(auto z=attempt(rare,nr))return z;
  if(wide!=rare){if(auto z=attempt(wide,nw))return z;}
  if(nm!=nw && mixed_width!=rare)return attempt(mixed_width,nm);
  return {};
}
} // namespace Structural::witness::separator
