// SPDX-License-Identifier: MIT
// Local definitions are inferred from complete clause families. A dropped
// variable must have a unique value for each retained satisfying assignment.
#pragma once
#include "../api.hpp"
#include "../disjoint_sets.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>
#include <utility>
namespace Structural::circuit {
using V=std::vector<int>;
using Set=std::set<int>;
using Word=uint64_t;
using Poly=std::set<V>;       // square-free monomials, {} is the constant 1
using Clause=std::vector<Poly>;
struct Miss{};
inline void need(bool ok){if(!ok)throw Miss{};}
struct Limit{};
struct Budget {
  Deadline deadline;
  uint64_t remaining=120000000, ticks=0;
  void check()const{if(std::chrono::steady_clock::now()>=deadline)throw Limit{};}
  void add(uint64_t amount=1){
    if(amount>remaining)throw Limit{};
    remaining-=amount;
    if((ticks+=amount)>=8192){ticks=0;check();}
  }
};
template<class T> void flip(std::set<T>& dst,const T& a){
  auto [it,ok]=dst.insert(a);
  if(!ok)dst.erase(it);
}
template<class T> void toggle(std::set<T>& dst,const std::set<T>& src){
  for(const T& t:src)flip(dst,t);
}
inline Poly one(){return Poly{V{}};}
inline Poly atom(int v){Poly p{{std::abs(v)}};if(v<0)flip(p,V{});return p;}
inline Poly mult(const Poly& a,const Poly& b,Budget& budget){
  need(a.size()*b.size()<=12000);
  budget.add(1+a.size()*b.size()*8);
  Poly p;
  for(auto& x:a)for(auto& y:b){
    V t;
    std::set_union(x.begin(),x.end(),y.begin(),y.end(),std::back_inserter(t));
    need(t.size()<=8);flip(p,t);
  }
  need(p.size()<=1024);return p;
}
inline Set support(const Clause& c){
  Set s;
  for(auto& p:c)for(auto& t:p)s.insert(t.begin(),t.end());
  return s;
}
struct Reduced {
  Set variables;
  std::vector<Poly> eq;          // p=0
  std::vector<Clause> residual;  // at least one polynomial is 1
  std::vector<Set> linear;       // side equations over GF(2), 0 denotes 1
};
struct Gate {int output; V inputs; bool parity=false;};
struct Network {
  int n;
  std::map<int,Gate> gates;
  std::vector<Set> xors;
  Clauses other;
  Network(int nv,const Clauses& clauses,Budget& time):n(nv){
    // All incoming clauses have distinct, nonzero and in-range variables.
    std::map<V,int> index;
    std::map<std::pair<V,int>,V> groups;
    for(const V& raw:clauses){
      V c=raw;
      std::sort(c.begin(),c.end());
      index.emplace(c,int(index.size()));
    }
    std::vector<bool> used(index.size());
    struct Choice {const V* clause; int id; V outputs;};
    std::vector<Choice> choices;
    for(const auto& [c,i]:index){
      time.add(c.size());
      if(c.size()<3 || c.size()>12)continue;
      int parity=0;V key;
      for(int l:c){parity^=l<0;key.push_back(std::abs(l));}
      std::sort(key.begin(),key.end());
      groups[{key,parity}].push_back(i);
      V outputs;
      for(int x:c){
        bool complete=true;
        for(int y:c)if(x!=y && !index.count(V{std::min(-x,-y),std::max(-x,-y)})){
          complete=false;break;
        }
        if(complete)outputs.push_back(x);
      }
      if(!outputs.empty())choices.push_back({&c,i,std::move(outputs)});
    }
    // A wide clause can support several complete AND definitions. Orient
    // them from sinks to sources. A sink occurs in only one remaining
    // candidate clause, so no remaining gate can depend on its output.
    // Mark only the chosen definition's clauses. Unused implications
    // remain in 'other' unless covered by a different exact definition.
    std::vector<V> incident(n+1);
    V degree(n+1),queue;
    for(size_t j=0;j<choices.size();++j)for(int x:*choices[j].clause){
      incident[std::abs(x)].push_back(int(j));
      ++degree[std::abs(x)];
    }
    for(int x=1;x<=n;++x)if(degree[x]==1)queue.push_back(x);
    for(size_t j=0;j<queue.size();++j){
      int v=queue[j];
      if(!degree[v])continue;
      for(int pos:incident[v]){
        const auto& item=choices[pos];
        if(used[item.id])continue;
        time.add(item.clause->size());
        auto it=std::find_if(item.outputs.begin(),item.outputs.end(),
                             [&](int x){return std::abs(x)==v;});
        if(it==item.outputs.end())break;
        const int x=*it;
        V args;
        used[item.id]=true;
        for(int y:*item.clause){
          if(--degree[std::abs(y)]==1)queue.push_back(std::abs(y));
          if(x==y)continue;
          args.push_back(-y);
          used[index.at(V{std::min(-x,-y),std::max(-x,-y)})]=true;
        }
        need(gates.emplace(v,Gate{x,std::move(args)}).second);
        break;
      }
    }
    need(gates.size()==choices.size());
    need(!gates.empty());
    for(auto& [key,ids]:groups)if(ids.size()==(size_t(1)<<(key.first.size()-1))){
      Set equation(key.first.begin(),key.first.end());
      if(!key.second)equation.insert(0);
      xors.push_back(std::move(equation));
      for(int j:ids)used[j]=true;
    }
    for(auto& [c,i]:index)if(!used[i])other.push_back(c);
  }

  // Orient full parity equations only when an unused output exists.
  // Any orientation is sound after the all-gates acyclicity check.
  Reduced dag(Budget& budget)const{
    auto defs=gates;
    for(auto& e:xors){
      int out=0;
      for(int v:e)if(v && !defs.count(v))out=v;
      need(out!=0);
      V terms;
      for(int v:e)if(v && v!=out)terms.push_back(v);
      defs.emplace(out,Gate{e.count(0)?-out:out,terms,true});
    }
    Reduced r;
    std::vector<int> state(n+1);
    std::vector<Poly> value(n+1);
    std::vector<bool> isXor(n+1);
    uint64_t storage=0;
    std::function<void(int,int)> visit=[&](int v,int depth){
      if(state[v]==2)return;
      need(!state[v] && depth<256);state[v]=1;
      budget.add();
      auto pos=defs.find(v);
      if(pos==defs.end())r.variables.insert(v);
      else for(int x:pos->second.inputs)visit(std::abs(x),depth+1);
      state[v]=2;
    };
    for(int v=1;v<=n;++v)visit(v,0);
    // Keep definitions unchanged during the XOR-pattern scan.
    std::map<int,V> replacement;
    for(const auto& [v,g]:defs){
        V args=g.inputs;
        bool linear=g.parity;
        // !(a & b) & !(!a & !b) equals a XOR b.
        if(!linear && args.size()==2){
          auto i=defs.find(std::abs(args[0])), j=defs.find(std::abs(args[1]));
          if(i!=defs.end() && j!=defs.end() && !i->second.parity && !j->second.parity &&
             i->second.output==-args[0] && j->second.output==-args[1]){
            auto a=i->second.inputs,b=j->second.inputs;
            if(a.size()==2 && b.size()==2 &&
               ((a[0]==-b[0] && a[1]==-b[1]) || (a[0]==-b[1] && a[1]==-b[0]))){
              args=a;linear=true;
            }
          }
        }
        isXor[v]=linear;
        if(linear && !g.parity)replacement.emplace(v,std::move(args));
    }
    for(auto& [v,args]:replacement)defs.at(v).inputs=std::move(args);
    std::fill(state.begin(),state.end(),0);
    // Evaluate lazily. A negative conjunction can be flattened into a
    // disjunction without materializing its potentially exponential ANF.
    std::function<void(int,int)> eval=[&](int v,int depth){
      if(state[v]==2)return;
      need(!state[v] && depth<256);state[v]=1;
      auto pos=defs.find(v);
      Poly& result=value[v];
      if(pos==defs.end())result=atom(v);
      else{
        const auto& g=pos->second;
        const auto& args=g.inputs;
        const bool linear=isXor[v];
        for(int x:args)eval(std::abs(x),depth+1);
        if(!linear)result=one();
        for(int x:args){
          auto p=value[std::abs(x)];if(x<0)flip(p,V{});
          if(linear)toggle(result,p);else result=mult(result,p,budget);
          need(result.size()<=1024);
        }
        if(g.output<0)flip(result,V{});
      }
      need((storage+=result.size())<=250000);
      state[v]=2;
    };
    uint64_t expansion=0;
    for(auto& c:other){
      std::set<Poly> pieces;
      V todo=c;
      Set seen;
      while(!todo.empty()){
        int x=todo.back();todo.pop_back();
        if(!seen.insert(x).second)continue;
        budget.add();int v=std::abs(x);
        auto it=defs.find(v);
        if(it!=defs.end() && !isXor[v] && it->second.output==-x){
          for(int y:it->second.inputs)todo.push_back(-y);
        }else{
          eval(v,0);auto p=value[v];if(x<0)flip(p,V{});
          need((expansion+=p.size()+1)<300000);pieces.insert(std::move(p));
        }
      }
      if(pieces.size()==1){
        auto p=*pieces.begin();flip(p,V{});
        r.eq.push_back(std::move(p));
      }else r.residual.emplace_back(pieces.begin(),pieces.end());
    }
    return r;
  }
};
// Sparse elimination with explicit eligible pivots. A pivot removes one
// variable and one equation and has exactly one value on every extension.
struct Basis{
  std::map<int,Set> piv;
  size_t retained=0;
  Budget& budget;
  explicit Basis(Budget& b):budget(b){}
  void reduce(Set& e){
    int prev=0;
    while(true){
      int target=0;
      for(int x:e)if(x && piv.count(x)){target=x;break;}
      if(!target)break;
      budget.add(e.size()+piv.at(target).size());
      toggle(e,piv.at(target));
      need(++prev<=65536);
    }
  }
  bool eliminate(Set& e,const Set& allowed){
    reduce(e);
    for(auto i=e.rbegin();i!=e.rend();++i)if(allowed.count(*i)){
      need((retained+=e.size())<=300000);
      piv.emplace(*i,e);return true;
    }
    return false;
  }
};
} // namespace Structural::circuit
