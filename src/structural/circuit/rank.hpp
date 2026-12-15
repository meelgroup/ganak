// SPDX-License-Identifier: MIT
#pragma once
#include "cones.hpp"
// Recognize two tests on an arbitrary common Boolean linear operator.
// Rows may be reordered and coefficients negated. U and W can be arbitrary
// affine maps of the source variables. In particular they may share bits.
namespace Structural::circuit {
using Forms=std::pair<Set,Set>;
struct Shape {
  unsigned w=0;
  Set matrix;
  std::vector<V> rows;  // signed coefficient IDs
  std::map<int,Word> columns; // v -> its contribution to (U,W), 0 is constant
};
inline bool nonlinear(const Poly& p){
  return std::any_of(p.begin(),p.end(),[](auto& t){return t.size()>1;});
}
inline Shape decode(const Clause& a,const Clause& b,Budget& budget){
  const unsigned nr=a.size();
  need(nr>=2 && nr<=30 && b.size()==nr);
  // Coefficients occur in only one row of each test. Every monomial
  // is independently classified below, including all signs and constants.
  auto incidence=[](const Clause& family){
    std::map<int,Set> app;
    for(unsigned i=0;i<family.size();++i)for(auto& t:family[i]){
      need(t.size()<=2);
      if(t.size()==2)for(int v:t)app[v].insert(i);
    }
    return app;
  };
  auto left=incidence(a),right=incidence(b);
  Shape s;
  std::vector<int> mate(nr,-1);
  for(auto& [x,I]:left)if(I.size()==1 && right[x].size()==1){
    const int j=*right[x].begin();
    int& mapped=mate[*I.begin()];
    need(mapped==-1 || mapped==j);mapped=j;
    s.matrix.insert(x);
  }
  need(!s.matrix.empty() && s.matrix.size()%nr==0);
  need(Set(mate.begin(),mate.end()).size()==nr && std::find(mate.begin(),mate.end(),-1)==mate.end());
  s.w=s.matrix.size()/nr;need(s.w>=1 && s.w<=16);
  std::vector<Forms> reference;
  for(unsigned i=0;i<nr;++i){
    std::map<int,Forms> by_id;
    Set target;
    for(int q=0;q<2;++q){
      const Poly& p=q?b[mate[i]]:a[i];
      for(const auto& term:p){
        int m=0,x=0;
        for(int v:term){
          if(s.matrix.count(v)){need(!m);m=v;}
          else{need(!x);x=v;}
        }
        if(m){
          auto& f=by_id[m];
          (q?f.second:f.first).insert(x);
        }else target.insert(2*x+q);
      }
    }
    need(by_id.size()==s.w);
    std::vector<std::pair<Forms,int>> ordered;
    for(auto& [m,f]:by_id)ordered.emplace_back(f,m);
    std::sort(ordered.begin(),ordered.end());
    // Solve the affine offset jointly for both tests. Replacing m by
    // m XOR 1 adds exactly its coefficient functions to the two offsets.
    std::map<int,std::pair<Set,Word>> basis;
    auto reduce=[&](Set& t,Word& bits){
      while(!t.empty()){
        auto it=basis.find(*t.rbegin());if(it==basis.end())break;
        toggle(t,it->second.first);bits^=it->second.second;
      }
    };
    for(unsigned j=0;j<s.w;++j){
      const auto& f=ordered[j].first;
      if(!i)reference.push_back(f);
      need(f==reference[j]);
      Set v;
      for(int x:f.first)v.insert(2*x);
      for(int x:f.second)v.insert(2*x+1);
      Word bit=Word(1)<<j;
      reduce(v,bit);
      if(!v.empty())basis[*v.rbegin()]={v,bit};
      budget.add(2+v.size());
    }
    Word flips=0;
    reduce(target,flips);need(target.empty());
    auto& row=s.rows.emplace_back();
    for(unsigned j=0;j<s.w;++j)row.push_back((flips>>j&1?-1:1)*ordered[j].second);
  }
  Set ids;
  for(auto& row:s.rows)for(int m:row)need(ids.insert(std::abs(m)).second);
  need(ids==s.matrix);
  for(unsigned j=0;j<s.w;++j){
    for(int x:reference[j].first)s.columns[x]|=Word(1)<<j;
    for(int x:reference[j].second)s.columns[x]|=Word(1)<<(s.w+j);
  }
  return s;
}

struct Factor {
  std::vector<std::pair<Word,Word>> tuples; // linear image and observed side bits
  Word mask=0;
};
struct Pin {V rows;Word bits=0;};
struct Side {
  std::vector<Factor> parts;
  std::vector<Pin> exclusions;
  mpz_class scalar=1;
  Word offset=0;
};
inline Side filters(int n,const Reduced& r,Shape& s,const std::vector<Clause>& normal,
                    Budget& budget){
  Side side;side.offset=s.columns[0];
  Set vars=r.variables;
  for(int m:s.matrix)need(vars.erase(m)==1);
  DSU d(n);
  for(auto& e:r.linear){
    for(int v:e)need(!v || vars.count(v));
    d.link(e);
  }
  // An exclusion must pin the whole matrix and the same set of side bits
  // as every other exclusion. Distinct forbidden tuples are then disjoint.
  std::map<int,Word> pins;
  std::set<std::map<int,bool>> forbidden;
  std::vector<const Clause*> predicates;
  for(auto& c:normal){
    const auto used=support(c);
    if(!std::any_of(used.begin(),used.end(),[&](int x){return s.matrix.count(x);})){
      if(used.empty()){
        if(std::none_of(c.begin(),c.end(),[](auto& p){return p==one();}))side.scalar=0;
        continue;
      }
      for(int x:used)need(vars.count(x));
      d.link(used);predicates.push_back(&c);continue;
    }
    std::map<int,bool> assignment;
    bool taut=false;
    for(auto p:c){
      const bool sign=p.erase(V{});
      need(p.size()==1 && p.begin()->size()==1);
      int x=p.begin()->front();
      auto [it,ok]=assignment.emplace(x,sign);
      if(!ok && it->second!=sign)taut=true;
    }
    if(taut)continue;
    for(int m:s.matrix)need(assignment.count(m));
    if(!forbidden.empty())need(assignment.size()==forbidden.begin()->size());
    if(!forbidden.insert(assignment).second)continue;
    need(forbidden.size()<=128);
    Pin pin;
    for(auto [x,val]:assignment)if(!s.matrix.count(x)){
      need(vars.count(x));
      if(!pins.count(x)){
        need(forbidden.size()==1 && pins.size()<60);
        pins[x]=Word(1)<<pins.size();
      }
      if(val)pin.bits|=pins[x];
    }
    for(auto& row:s.rows){
      int value=0;
      for(unsigned j=0;j<s.w;++j)
        if(assignment.at(std::abs(row[j]))!=(row[j]<0))value|=1<<j;
      pin.rows.push_back(value);
    }
    side.exclusions.push_back(std::move(pin));
  }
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
  for(auto& [group,keys]:domains){
    Basis bs(budget);
    for(auto e:linear[group])if(!bs.eliminate(e,keys) && !e.empty()){
      side.scalar=0;return side;
    }
    need(keys.size()-bs.piv.size()<=18);
    V base;std::map<int,Set> formulas;
    Factor f;
    bool relevant=false;
    for(int x:keys){
      if(bs.piv.count(x)){
        Set t{x};bs.reduce(t);formulas[x]=t;
      }else base.push_back(x);
      f.mask|=pins[x];relevant|=bool(s.columns[x] || pins[x]);
    }
    need(base.size()<=18);
    if(relevant){width+=base.size();need(width<=60);}
    unsigned count=1u<<base.size();
    uint64_t cost=keys.size()+1;
    for(auto& [_,t]:formulas)cost+=t.size();
    for(auto c:rules[group])for(auto& p:*c)cost+=1+8*p.size();
    for(unsigned block=0;block<count;block+=64){
      budget.add(cost);
      for(unsigned j=0;j<base.size();++j)values[base[j]]=pattern(j,block);
      for(auto& [x,t]:formulas){Word v=0;for(int y:t)v^=values[y];values[x]=v;}
      Word live=count<64?(Word(1)<<count)-1:~Word(0);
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
      budget.add(std::popcount(live)*keys.size());
      for(;live;live&=live-1){
        const unsigned bit=std::countr_zero(live);
        Word code=0,pin=0;
        for(int x:keys)if(values[x]>>bit&1){code^=s.columns[x];pin|=pins[x];}
        f.tuples.emplace_back(code,pin);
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
    for(auto [x,b]:part.tuples)if(!pin || (pin->bits&part.mask)==b)++h[image(x)];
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
inline mpz_class rank_count(int n,const Reduced& r,Budget& budget,std::string& detail){
  Clause eq;
  std::vector<Clause> normal;
  for(auto p:r.eq){
    if(nonlinear(p))eq.push_back(std::move(p));
    else{flip(p,V{});normal.push_back(Clause{p});}
  }
  need(eq.size()>=2 && eq.size()<=30);
  const Clause* other=nullptr;
  for(auto& c:r.residual){
    if(c.size()==eq.size() && std::all_of(c.begin(),c.end(),nonlinear)){
      need(!other);other=&c;
    }else normal.push_back(c);
  }
  need(other);
  auto shape=decode(eq,*other,budget);
  Side side=filters(n,r,shape,normal,budget);
  const unsigned w=shape.w,rows=shape.rows.size();
  detail="linear-map rows="+std::to_string(rows)+" width="+std::to_string(w)
        +" factors="+std::to_string(side.parts.size())+" excluded="+std::to_string(side.exclusions.size());
  if(!side.scalar)return 0;
  Word mask=(Word(1)<<w)-1;
  Word total=1;
  for(auto& f:side.parts)total*=f.tuples.size();
  Word u=zero(side,[=](Word v){return v&mask;},nullptr,budget);
  Word v=zero(side,[=](Word x){return x>>w;},nullptr,budget);
  Word same=zero(side,[=](Word x){return (x>>w)^(x&mask);},nullptr,budget);
  Word both=zero(side,[](Word x){return x;},nullptr,budget);
  // M U = 0 leaves w-rank(U) choices of dimension per row. Subtract
  // M U = M W = 0, whose rank is 0, 1, or 2 over GF(2).
  auto ways=[&](unsigned j)->mpz_class{
    if(j>w)return 0;
    return mpz_class(1)<<((w-j)*rows);
  };
  const Word oneRank=u+v+same-3*both;
  need(oneRank+both<=total && both<=u);
  mpz_class answer=(u-both)*ways(0)+(total-u)*ways(1)
                  -oneRank*ways(1)-(total-both-oneRank)*ways(2);
  for(const Pin& p:side.exclusions){
    auto apply=[&](Word t){
      Word a=0;
      for(int m:p.rows)a=(a<<1)|(std::popcount(t&Word(m))&1);
      return a;
    };
    Word hit=zero(side,[&](Word t){return apply(t&mask);},&p,budget);
    Word bad=zero(side,[&](Word t){return apply(t&mask)|(apply(t>>w)<<rows);},&p,budget);
    need(hit>=bad);answer-=hit-bad;
  }
  need(answer>=0);
  return answer*side.scalar;
}
} // namespace Structural::circuit
