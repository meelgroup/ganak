// Set-valued coloring on validated models. A work limit throws Decline.
#pragma once
#include "deadline.hpp"
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <tuple>
#include <vector>
namespace GanakInt::setcover {
using Mask = uint64_t;
struct Decline {};
inline void check(bool ok) { if (!ok) throw Decline{}; }
inline void check_time(Deadline end) { check(!expired(end)); }
inline Mask bit(int i) { return Mask(1)<<i; }
inline Mask mask(int n) { return n==64? ~Mask(0):bit(n)-1; }
inline mpz_class pow2(int n) { mpz_class z=1; z<<=n; return z; }
struct Budget {
  uint64_t left=15000000;
  uint64_t dp=0, search=0, terms=0;
  Deadline end=Deadline::max();
  void pay(uint64_t n=1) {
    check(n<=left);
    const auto previous=left;
    left-=n;
    if ((previous>>12)!=(left>>12)) check_time(end);
  }
};
struct Problem {
  int n=0,q=0;
  std::vector<std::vector<int>> adj;
  std::vector<Mask> eligible; // any nonempty subset of labels
};
// An anchor clique uses all labels and each vertex in it has a singleton set.
inline std::vector<int> anchor(const Problem& p,Budget& b){
  int n=p.n,q=p.q;
  std::vector<std::vector<unsigned char>> A(n,std::vector<unsigned char>(n));
  for(int i=0;i<n;i++)for(int j:p.adj[i])A[i][j]=1;
  std::vector<int> best;
  int score=-1;
  for(int seed=0;seed<n;seed++){
    if(int(p.adj[seed].size())<q-1)continue;
    std::vector<int> K{seed},X=p.adj[seed];
    while(!X.empty()&&int(K.size())<q) {
      if(K.size()+X.size()<size_t(q))break;
      int pick=-1,degree=-1;
      for(int x:X){
        b.pay(X.size());
        int s=0;for(int y:X)s+=A[x][y];
        if(s>degree){pick=x;degree=s;}
      }
      K.push_back(pick);
      X.erase(std::remove_if(X.begin(),X.end(),[&](int j){return !A[pick][j];}),X.end());
    }
    if(int(K.size())==q) {
      int s=0;for(int v:K)s+=int(p.adj[v].size());
      if(s>score){best=K;score=s;}
      if(p.n>64 && seed>=12)break;
    }
  }
  check(!best.empty());return best;
}
// Each fixed rule requires the image of its slot set to meet the eligible
// labels. A free rule counts all submasks meeting the same condition.
struct Rule {
  Mask eligible, slots;
  bool free;
  // Keep the identity of rows whose labels carry nonconstant weights.
  // A redundant coverage constraint may still contribute a weight factor.
  int weighted_row = -1;
  auto operator<=>(const Rule&) const=default;
};
using Term=std::vector<Rule>;
using Polynomial=std::map<Term,mpz_class>;
inline bool subset(Mask a,Mask b){return !(a&~b);}
inline void simplify(Term& t){
  std::sort(t.begin(),t.end());
  Term kept;
  for(const Rule& r:t) {
    if(!r.free&&r.weighted_row<0&&std::any_of(kept.begin(),kept.end(),[&](const Rule& s){
        return !s.free&&subset(s.slots,r.slots)&&subset(s.eligible,r.eligible);}))continue;
    kept.push_back(r);
  }
  t=std::move(kept);
}
struct Symbolic {
  const Problem& p;
  Budget& b;
  const std::vector<bool>* weighted_rows = nullptr;

  bool weighted(int u) const { return weighted_rows && (*weighted_rows)[u]; }
  bool needed(int u) const { return weighted(u) || p.eligible[u]!=mask(p.q); }
  Rule rule(int u, Mask slots, bool free) const {
    return {p.eligible[u], slots, free, weighted(u) ? u : -1};
  }
  using Domains=std::vector<Mask>;
  void multiply(Polynomial& a,const Polynomial& rhs) {
    Polynomial ret;check(a.size()*rhs.size()<=50000);
    for(const auto& [x,m]:a)for(const auto& [y,w]:rhs) {
      b.pay(1+x.size()+y.size());
      Term u=x;u.insert(u.end(),y.begin(),y.end());simplify(u);ret[u]+=m*w;
      check(ret.size()<=8000);
    }
    a.swap(ret);
  }
  Polynomial rec(Domains d) {
    b.pay(1+p.n);b.search++;
    std::vector<int> forced;
    for(int u=0;u<p.n;u++)if(std::has_single_bit(d[u]))forced.push_back(u);
    Term fixed;mpz_class factor=1;
    while(!forced.empty()) {
      int u=forced.back();forced.pop_back();Mask s=d[u];d[u]=0;
      if(needed(u))fixed.push_back(rule(u,s,false));
      for(int v:p.adj[u])if(d[v]&s) {
        d[v]&=~s;if(!d[v])return {};
        if(std::has_single_bit(d[v]))forced.push_back(v);
      }
    }
    std::vector<std::vector<int>> components;
    std::vector<bool> seen(p.n);
    for(int u=0;u<p.n;u++)if(d[u]&&!seen[u]){
      std::vector<int> comp{u};seen[u]=true;
      for(size_t j=0;j<comp.size();j++) {
        int x=comp[j];b.pay(p.adj[x].size());
        for(int v:p.adj[x])if(!seen[v]&&(d[v]&d[x])){
          comp.push_back(v);seen[v]=true;
        }
      }
      if(comp.size()>1)components.push_back(std::move(comp));
      else if(!needed(u))factor*=pow2(std::popcount(d[u]))-1;
      else fixed.push_back(rule(u,d[u],true));
    }
    simplify(fixed);Polynomial result{{fixed,factor}};
    for(const auto& c:components){
      Domains loc(p.n);int pick=-1;std::tuple<int,int,int> best;
      for(int u:c){
        loc[u]=d[u];int hits=0;
        for(int v:p.adj[u])hits+=std::popcount(d[u]&d[v]);
        auto score=std::tuple{std::popcount(d[u]),-hits,-std::popcount(p.eligible[u])};
        if(pick<0||score<best){pick=u;best=score;}
      }
      Mask avail=loc[pick];check(std::popcount(avail)<=16);
      Polynomial z;loc[pick]=0;
      for(Mask sel=avail;sel;sel=(sel-1)&avail){
        b.pay();Domains next=loc;bool ok=true;
        for(int v:p.adj[pick])if(next[v]&&!(next[v]&=~sel)){ok=false;break;}
        if(!ok)continue;
        Polynomial local=rec(std::move(next));
        for(auto& [key,v]:local){
          Term t=key;
          if(needed(pick)){t.push_back(rule(pick,sel,false));simplify(t);}
          z[t]+=v;check(z.size()<=8000);
        }
      }
      multiply(result,z);if(result.empty())break;
    }
    return result;
  }
};
// Sum over permutations of anchored slots. A state retains only counts in
// active constraints and multiplicities of currently interchangeable slots.
using State=std::vector<uint8_t>;
struct StateLess {
  bool operator()(const State& a,const State& b) const {
    for(size_t i=0;i<std::min(a.size(),b.size());++i)
      if(a[i]!=b[i])return a[i]<b[i];
    return a.size()<b.size();
  }
};
// An isolated row chooses a subset of d slots meeting at least one of
// the h eligible hits. A fixed row merely tests this condition.
inline mpz_class unit_mass(const Rule& r,int hits) {
  check(r.weighted_row<0);
  if (!r.free) return 1;
  int d=std::popcount(r.slots);
  return pow2(d)-pow2(d-hits);
}

// A mass function may also price rational rows after removing a common
// scale, provided its value depends only on the final hit count.
template<class Mass>
inline mpz_class assign(int q,const Term& rules,Budget& b,const Mass& mass,size_t cap){
  mpz_class fixed=1;
  Term t;
  for (const Rule& r:rules) {
    // When all labels are eligible, or every slot is available, the
    // intersection size is independent of the permutation.
    if (r.eligible==mask(q) || r.slots==mask(q))
      fixed*=mass(r,std::popcount(r.slots&r.eligible));
    else t.push_back(r);
  }
  if (!fixed) return 0;
  int nr=int(t.size());
  std::vector<int> order(q),last(nr);
  std::iota(order.begin(),order.end(),0);
  std::vector<int> uses(q);
  for(auto& r:t)for(int j=0;j<q;j++)uses[j]+=bool(r.eligible&bit(j));
  std::stable_sort(order.begin(),order.end(),[&](int a,int d){return uses[a]>uses[d];});
  for(int i=0;i<nr;i++)for(int k=0;k<q;k++)if(t[i].eligible&bit(order[k]))last[i]=k;
  // Key layout: nr running hit counts followed by one multiplicity at the
  // representative index of each class (all other slot positions zero).
  auto reps=[&](int depth) {
    b.pay(uint64_t(q)*(nr+1));
    std::vector<int> rep(q);
    std::map<State,int,StateLess> first;
    for(int j=0;j<q;j++){
      State sig;
      for(int i=0;i<nr;i++)if(last[i]>=depth)sig.push_back(bool(t[i].slots&bit(j)));
      rep[j]=first.emplace(sig,j).first->second;
    }
    return rep;
  };
  State initial(nr+q);
  for(int j:reps(0))initial[nr+j]++;
  std::map<State,mpz_class,StateLess> dp{{initial,1}};
  for(int k=0;k<q;k++){
    std::map<State,mpz_class,StateLess> next;
    if(dp.empty())return 0;
    auto newrep=reps(k+1);
    for(auto& [state,w]:dp){
      b.dp++;b.pay(q);
      for(int j=0;j<q;j++)if(state[nr+j]) {
        b.pay(q+nr);State dst=state;
        mpz_class mult=state[nr+j];dst[nr+j]--;
        for(int i=0;i<nr;i++)if(last[i]>=k) {
          auto& r=t[i];
          if((r.eligible&bit(order[k]))&&(r.slots&bit(j)))dst[i]++;
          if(last[i]==k) {
            if(!dst[i]){mult=0;break;}
            if(r.free || r.weighted_row>=0) mult*=mass(r,dst[i]);
            dst[i]=0;
          }
        }
        if(!mult)continue;
        for(int h=0;h<q;h++)if(h!=newrep[h]){
          dst[nr+newrep[h]]+=dst[nr+h];dst[nr+h]=0;
        }
        next[dst]+=w*mult;check(next.size()<=cap);
      }
    }
    dp.swap(next);
  }
  mpz_class ans=0;for(auto& x:dp)ans+=x.second;
  return fixed*ans;
}

// Ordinary and weighted plans assign the same abstract slots. Any row
// with nonconstant weights must remain identifiable in each symbolic term.
inline Polynomial anchored(const Problem& p,Budget& b,const std::vector<bool>* weighted=nullptr) {
  check_time(b.end);
  auto K=anchor(p,b);
  std::vector<Mask> d(p.n,mask(p.q));
  for(int i=0;i<p.q;i++)d[K[i]]=bit(i);
  auto poly=Symbolic{p,b,weighted}.rec(std::move(d));
  check_time(b.end);
  b.terms=poly.size();
  return poly;
}

template<class Evaluate>
inline mpz_class sum_terms(const Polynomial& poly,Evaluate evaluate) {
  mpz_class sum=0;
  for(const auto& [t,m]:poly)sum+=m*evaluate(t);
  return sum;
}

inline mpz_class solve(const Problem& p,Budget& b){
  auto total=sum_terms(anchored(p,b),[&](const Term& t){return assign(p.q,t,b,unit_mass,100000);});
  check_time(b.end);
  return total;
}
} // namespace GanakInt::setcover
