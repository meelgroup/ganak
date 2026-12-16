// SPDX-License-Identifier: MIT
#pragma once
#include "cones.hpp"
namespace Structural::circuit {
struct Factor {
  std::vector<std::pair<Word,Word>> tuples; // linear image and observed side bits
  Word mask=0;
};
struct Pin {Word bits=0,mask=~Word(0);};
struct Side {
  std::vector<Factor> parts;
  mpz_class scalar=1;
  Word offset=0;
};

// Enumerate disjoint groups of side assignments. Every monomial contributing
// to the XOR image must lie wholly inside one group. Repeated images retain
// their full multiplicity. Groups not observed by any image give a GMP scale.
inline Side enumerate(int n,const Reduced& r,const Set& eliminated,
                      const std::vector<const Clause*>& predicates,
                      const std::map<V,Word>& features,Budget& budget){
  Side side;
  side.offset=1; // bit zero is the constant monomial
  Set vars=r.variables;
  for(int m:eliminated)need(vars.erase(m)==1);
  DisjointSets d(n+1);
  for(auto& e:r.linear){
    for(int v:e)need(!v || vars.count(v));
    d.join_variables(e);
  }

  for(auto c:predicates){
    auto used=support(*c);
    need(!used.empty());
    for(int x:used)need(vars.count(x));
    d.join_variables(used);
  }
  std::map<int,std::vector<std::pair<V,Word>>> images;
  for(const auto& [mon,mask]:features)if(mask){
    need(!mon.empty());
    for(int x:mon){
      need(vars.count(x));
      d.join(mon.front(),x);
    }
  }
  for(const auto& [mon,mask]:features)if(mask)
    images[d.root(mon.front())].emplace_back(mon,mask);
  std::map<int,Set> domains;
  for(int x:vars)domains[d.root(x)].insert(x);
  std::map<int,std::vector<const Clause*>> rules;
  for(auto c:predicates)rules[d.root(*support(*c).begin())].push_back(c);
  std::map<int,std::vector<Set>> linear;
  for(auto e:r.linear){
    if(e.empty())continue;
    if(*e.rbegin()==0){side.scalar=0;continue;}
    linear[d.root(*e.rbegin())].push_back(e);
  }
  std::vector<Word> values(size_t(n)+1,~Word(0));
  unsigned width=0;
  Word used=1;
  for(auto& [group,keys]:domains){
    Basis bs(budget);
    for(auto e:linear[group])if(!bs.eliminate(e,keys) && !e.empty()){
      side.scalar=0;return side;
    }
    need(keys.size()-bs.piv.size()<=18);
    V base;std::map<int,Set> formulas;
    Factor f;
    const auto& terms=images[group];
    for(int x:keys){
      if(bs.piv.count(x)){
        Set t{x};bs.reduce(t);formulas[x]=t;
      }else base.push_back(x);
    }
    need(base.size()<=18);
    // A coordinate can be checked locally only if no other group
    // contributes to it. Every monomial has its own feature bit.
    for(const auto& term:terms)f.mask|=term.second;
    need(!(used&f.mask));
    used|=f.mask;
    bool relevant=!terms.empty();
    if(relevant){width+=base.size();need(width<=60);}
    unsigned count=1u<<base.size();
    uint64_t cost=keys.size()+1,projection=1;
    for(auto& [_,t]:formulas)cost+=t.size();
    for(auto c:rules[group])for(auto& p:*c)cost+=1+8*p.size();
    for(auto& [mon,mask]:terms)projection+=1+mon.size();
    for(unsigned block=0;block<count;block+=64){
      budget.add(cost);
      for(unsigned j=0;j<base.size();++j)values[base[j]]=truth::variable(j,block);
      for(auto& [x,t]:formulas){Word v=0;for(int y:t)v^=values[y];values[x]=v;}
      Word live=truth::valid(unsigned(base.size()));
      for(const Clause* c:rules[group]){
        Word sat=0;
        for(auto& p:*c){
          Word x=0;
          for(auto& mon:p){
            Word term=~Word(0);
            for(int v:mon)term&=values[v];
            x^=term;
          }
          sat|=x;
        }
        if(!(live&=sat))break;
      }
      budget.add(std::popcount(live)*projection);
      for(;live;live&=live-1){
        const unsigned bit=std::countr_zero(live);
        Word code=0;
        for(const auto& [mon,mask]:terms){
          bool yes=true;
          for(int x:mon)yes&=bool(values[x]>>bit&1);
          if(yes)code^=mask;
        }
        f.tuples.emplace_back(code,code);
      }
    }
    if(f.tuples.empty()){side.scalar=0;return side;}
    if(!relevant)side.scalar*=static_cast<unsigned long>(f.tuples.size());
    else side.parts.push_back(std::move(f));
  }
  return side;
}
using Hist=std::unordered_map<Word,Word>;
// Number of tuples with a given XOR sum. Eliminate uniform two-point
// distributions as free affine directions before the sparse joins.
template<class Image> Word zero(const Side& side,Image image,const Pin* pin,Budget& budget){
  std::array<Word,64> basis{};
  auto reduce=[&](Word x){
    // Full normal form, not just removal of leading pivots.
    Word out=0;
    while(x){
      int b=63-std::countl_zero(x);
      if(basis[b])x^=basis[b];
      else{Word bit=Word(1)<<b;out|=bit;x^=bit;}
    }
    return out;
  };
  Word goal=image(side.offset),factor=1;
  std::vector<Hist> factors;
  for(auto& part:side.parts){
    Hist h;budget.add(part.tuples.size()+1);
    for(auto [x,b]:part.tuples)if(!pin || !((pin->bits^b)&pin->mask&part.mask))++h[image(x)];
    if(h.empty())return 0;
    auto i=h.begin();
    if(h.size()==1){goal^=i->first;factor*=i->second;}
    else if(h.size()==2 && i->second==std::next(i)->second){
      goal^=i->first;factor*=i->second;
      auto v=reduce(i->first^std::next(i)->first);
      if(v)basis[63-std::countl_zero(v)]=v;
      else factor*=2;
    }else factors.push_back(std::move(h));
  }
  goal=reduce(goal);
  for(auto& h:factors){
    Hist mapped;
    for(auto [x,m]:h)mapped[reduce(x)]+=m;
    h.swap(mapped);
  }
  if(factors.empty())return goal?0:factor;
  auto lookup=[](const Hist& h,Word key){
    auto i=h.find(key);return i==h.end()?Word(0):i->second;
  };
  if(factors.size()==1)return factor*lookup(factors[0],goal);
  while(true){
    std::sort(factors.begin(),factors.end(),[](auto& a,auto& b){return a.size()>b.size();});
    Hist a=std::move(factors.back());factors.pop_back();
    if(factors.size()==1){
      Word total=0;
      for(auto [x,m]:a)total+=m*lookup(factors[0],goal^x);
      return factor*total;
    }
    Hist b=std::move(factors.back());factors.pop_back();
    need(a.size()*b.size()<=12000000);
    Hist joined;Word total=0;
    for(auto [x,m]:a){
      budget.add(b.size()+1);
      for(auto [y,k]:b){
        if(factors.size()==1)total+=m*k*lookup(factors[0],goal^x^y);
        else joined[x^y]+=m*k;
      }
      need(joined.size()<=262144);
    }
    if(factors.size()==1)return factor*total;
    factors.push_back(std::move(joined));
  }
}
} // namespace Structural::circuit
