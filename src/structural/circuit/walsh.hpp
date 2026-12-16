// SPDX-License-Identifier: MIT
#pragma once
#include "factors.hpp"
#include <tuple>

namespace Structural::circuit::walsh {
// Choose variables X to eliminate by Walsh summation. No monomial can
// contain two of them. Low polynomial incidence tends to give short live
// ranges. All other variables Y will be summed by the side factors.
inline Set independent(const Reduced& r,Budget& budget){
  std::map<int,std::vector<const V*>> terms;
  std::map<int,int> degree;
  auto visit=[&](const Poly& p){
    Set touched;
    for(const V& t:p)if(t.size()>1){
      budget.add(t.size());
      for(int x:t){
        terms[x].push_back(&t);
        touched.insert(x);
      }
    }
    for(int x:touched)++degree[x];
  };
  for(auto& p:r.eq)visit(p);
  for(auto& c:r.residual)for(auto& p:c)visit(p);
  std::vector<std::tuple<int,size_t,int>> order;
  for(auto& [x,m]:terms)order.emplace_back(degree[x],m.size(),x);
  std::sort(order.begin(),order.end());
  Set blocked,chosen;
  for(auto& e:r.linear)blocked.insert(e.begin(),e.end());
  for(auto [d,k,x]:order)if(!blocked.count(x)){
    chosen.insert(x);
    for(auto mon:terms.at(x))blocked.insert(mon->begin(),mon->end());
  }
  need(!chosen.empty() && chosen.size()<=2048);
  return chosen;
}

// Bit zero denotes 1. Each higher bit denotes one side monomial.
// Equations are offset(Y) + sum_x x * coeff[x](Y) = 0.
struct Row {
  Word offset=0;
  std::map<int,Word> coeff;
};
struct System {
  std::vector<Row> rows;
  std::map<int,bool> pins;
  bool valid=true;
  void add(Row a){
    if(a.coeff.empty() && a.offset<=1){
      valid&=!a.offset;
      return;
    }
    if(a.coeff.size()==1 && a.offset<=1 && a.coeff.begin()->second==1){
      auto [it,ok]=pins.emplace(a.coeff.begin()->first,bool(a.offset));
      valid&=ok || it->second==bool(a.offset);
    }else rows.push_back(std::move(a));
  }
};

struct Compiler {
  const Set& chosen;
  std::map<V,Word> features;
  Budget& budget;
  bool touches(const Poly& p)const{
    for(auto& t:p)for(int x:t)if(chosen.count(x))return true;
    return false;
  }
  Row encode(const Poly& p){
    Row a;
    for(const V& t:p){
      budget.add(1+t.size());
      int index=0;
      V mon;
      for(int x:t){
        if(chosen.count(x)){need(!index); index=x;}
        else mon.push_back(x);
      }
      Word bit=1;
      if(!mon.empty()){
        auto [it,fresh]=features.emplace(mon,0);
        if(fresh){
          need(features.size()<=63);
          it->second=Word(1)<<features.size();
        }
        bit=it->second;
      }
      if(index)a.coeff[index]^=bit;
      else a.offset^=bit;
    }
    return a;
  }
};

// Reduced row echelon form of affine constraints on side features. The
// order of insertion is immaterial, including when monomials are dependent.
struct Space {
  std::array<Word,64> row{};
  Word reduce(Word v)const{
    Word todo=v;
    while(todo){
      int j=63-std::countl_zero(todo);
      if(row[j])v^=row[j];
      todo^=Word(1)<<j;
    }
    return v;
  }
  bool require_zero(Word v){
    v=reduce(v);
    if(v<=1)return !v;
    int j=63-std::countl_zero(v);
    for(auto& r:row)if((r>>j)&1)r^=v;
    row[j]=v;
    return true;
  }
  bool operator<(const Space& b)const{return row<b.row;}
};

// A term is its weight times 1[space] times
// (-1)^(phase(Y) + sum_x x * live[x](Y)).
struct Term {
  Space space;
  Word phase=0;
  std::vector<Word> live;
  bool operator<(const Term& b)const{
    return std::tie(space,phase,live)<std::tie(b.space,b.phase,b.live);
  }
};
using Sum=std::map<Term,mpz_class>;

struct Counter {
  const Side& side;
  Budget& budget;
  const unsigned nx;
  std::map<Space,Word> memo;
  unsigned branches=0,peak=0;

  Word solutions(const Space& s){
    auto old=memo.find(s);
    if(old!=memo.end())return old->second;
    need(memo.size()<8192);
    // Transpose so that each tuple contributes an XOR of a few columns.
    std::array<Word,64> columns{};
    for(int i=1;i<64;++i)for(Word v=s.row[i];v;v&=v-1)
      columns[std::countr_zero(v)]|=Word(1)<<i;
    auto image=[&](Word v){
      Word z=0;
      for(;v;v&=v-1)z^=columns[std::countr_zero(v)];
      return z;
    };
    // Unit rows can reject tuples before the histogram joins. Keep
    // them in the image as well, so the complete system is still tested.
    Pin pin{0,0};
    for(int i=1;i<64;++i)if((s.row[i]&~Word(1))==(Word(1)<<i)){
      pin.mask|=Word(1)<<i;
      if(s.row[i]&1)pin.bits|=Word(1)<<i;
    }
    Word count=zero(side,image,pin.mask?&pin:nullptr,budget);
    memo.emplace(s,count);
    return count;
  }

  // Expand [p=0] as (1+(-1)^p)/2, merging like terms after every
  // equation. Sum a variable x at its last use: the two signs cancel
  // unless its live coefficient vanishes, in which case we get 2.
  mpz_class conjunction(std::vector<const Row*>& rows,const std::map<int,bool>& pins){
    need(++branches<=1024 && rows.size()<=8192 && pins.size()<=nx);
    budget.add(rows.size()+pins.size()+1);
    std::vector<Row> active;
    std::map<int,V> adjacency;
    Space fixed;
    for(auto p:rows){
      Row r;
      r.offset=p->offset;
      budget.add(1+p->coeff.size());
      for(auto [x,mask]:p->coeff){
        auto it=pins.find(x);
        if(it!=pins.end()){
          if(it->second)r.offset^=mask;
        }else{
          adjacency[x].push_back(int(active.size()));
          r.coeff.emplace(x,mask);
        }
      }
      if(!r.coeff.empty())active.push_back(std::move(r));
      else if(!fixed.require_zero(r.offset))return 0;
    }
    // Process components consecutively to reuse the same empty frontier.
    V order;
    std::vector<bool> seen(active.size());
    std::map<int,unsigned> slot,remaining;
    for(size_t start=0;start<active.size();++start)if(!seen[start]){
      size_t first=order.size();
      order.push_back(int(start));
      seen[start]=true;
      for(size_t j=first;j<order.size();++j)for(auto [x,m]:active[order[j]].coeff){
        if(remaining[x]++)continue;
        slot.emplace(x,unsigned(slot.size()));
        for(int i:adjacency.at(x))if(!seen[i]){
          seen[i]=true;
          order.push_back(i);
        }
      }
    }
    Sum sum;
    sum.emplace(Term{fixed,0,std::vector<Word>(slot.size())},1);
    for(int i:order){
      auto& p=active[i];
      for(auto [x,m]:p.coeff)--remaining.at(x);
      Sum next;
      for(const auto& [t,w]:sum)if(w!=0){
        budget.add(2*(slot.size()+65+64*p.coeff.size()));
        for(bool include:{false,true}){
          Term a=t;
          if(include)a.phase^=p.offset;
          bool valid=true;
          for(auto [x,m]:p.coeff){
            auto& v=a.live[slot.at(x)];
            if(include)v^=m;
            if(remaining.at(x))continue;
            if(!a.space.require_zero(v)){valid=false;break;}
            v=0;
          }
          if(!valid)continue;
          a.phase=a.space.reduce(a.phase);
          bool negative=a.phase&1;
          a.phase&=~Word(1);
          auto& dst=next[std::move(a)];
          if(negative)dst-=w;else dst+=w;
          need(next.size()<=4096 && next.size()*(slot.size()+65)<=1500000);
        }
      }
      peak=std::max(peak,unsigned(next.size()));
      sum.swap(next);
      if(sum.empty())return 0;
    }
    mpz_class result=0;
    for(auto& [t,w]:sum)if(w!=0){
      budget.add(65+slot.size());
      need(std::all_of(t.live.begin(),t.live.end(),[](Word x){return !x;}));
      mpz_class value=solutions(t.space);
      if(t.phase){
        Space s=t.space;
        need(s.require_zero(t.phase));
        value=2*mpz_class(solutions(s))-value;
      }
      result+=w*value;
    }
    result<<=nx-pins.size();
    need(result>=0 && mpz_divisible_2exp_p(result.get_mpz_t(),active.size()));
    result>>=active.size();
    return result;
  }

  // Each residual disjunction contributes (1 - [all its rows vanish]).
  // A pair of incompatible partial assignments has empty intersection.
  mpz_class count(const System& base,const std::vector<System>& failures){
    if(!base.valid || !side.scalar)return 0;
    need(failures.size()<=160);
    std::vector<const Row*> rows;
    auto append=[&](const System& s){for(auto& r:s.rows)rows.push_back(&r);};
    append(base);
    mpz_class total=0;
    auto recurse=[&](auto&& self,size_t begin,const std::map<int,bool>& pins,bool minus)->void{
      auto value=conjunction(rows,pins);
      if(!value)return; // Intersecting more failures can only remove models.
      if(minus)total-=value;else total+=value;
      for(size_t j=begin;j<failures.size();++j){
        auto& f=failures[j];
        budget.add(pins.size()+f.pins.size()+f.rows.size()+1);
        auto extra=pins;
        bool possible=f.valid;
        for(auto [x,b]:f.pins){
          auto [it,ok]=extra.emplace(x,b);
          if(!ok && it->second!=b){possible=false;break;}
        }
        if(!possible)continue;
        auto old=rows.size();
        append(f);
        self(self,j+1,extra,!minus);
        rows.resize(old);
      }
    };
    recurse(recurse,0,base.pins,false);
    need(total>=0);
    return total*side.scalar;
  }
};

inline mpz_class solve(int n,const Reduced& r,Budget& budget,std::string& detail){
  auto chosen=independent(r,budget);
  Compiler compiler{chosen,{},budget};
  System base;
  std::vector<System> failures;
  std::vector<Clause> local;
  local.reserve(r.eq.size());
  std::vector<const Clause*> predicates;
  for(const Poly& p:r.eq){
    if(compiler.touches(p))base.add(compiler.encode(p));
    else if(p.empty() || p==one())base.valid&=p.empty();
    else{
      local.push_back({p});
      flip(local.back().front(),V{});
      predicates.push_back(&local.back());
    }
  }
  for(const Clause& c:r.residual){
    if(std::any_of(c.begin(),c.end(),[&](const Poly& p){return compiler.touches(p);})){
      auto& group=failures.emplace_back();
      for(auto& p:c)group.add(compiler.encode(p));
    }else if(support(c).empty()){
      base.valid&=std::any_of(c.begin(),c.end(),[](auto& p){return p==one();});
    }else predicates.push_back(&c);
  }
  need(failures.size()<=160);
  Side side=enumerate(n,r,chosen,predicates,compiler.features,budget);
  Counter work{side,budget,unsigned(chosen.size()),{}};
  mpz_class result=work.count(base,failures);
  detail="walsh-blocks vars="+std::to_string(chosen.size())+
         " features="+std::to_string(compiler.features.size())+
         " groups="+std::to_string(failures.size())+
         " branches="+std::to_string(work.branches)+
         " peak="+std::to_string(work.peak)+
         " joins="+std::to_string(work.memo.size());
  return result;
}
} // namespace Structural::circuit::walsh
