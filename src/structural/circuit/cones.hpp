// SPDX-License-Identifier: MIT
#pragma once
#include "network.hpp"
namespace Structural::circuit {
inline Word pattern(unsigned col,unsigned base){
  static constexpr Word masks[]={0xaaaaaaaaaaaaaaaaULL,0xccccccccccccccccULL,
    0xf0f0f0f0f0f0f0f0ULL,0xff00ff00ff00ff00ULL,0xffff0000ffff0000ULL,0xffffffff00000000ULL};
  return col<6?masks[col]:Word(0)-Word((base>>col)&1u);
}
// Compile an arbitrary terminal CNF into a disjunction of parity violations.
// All visible tuples are tested. Two hidden extensions for one tuple cause
// a decline. The complement must equal its inferred equality system in size.
inline Clause terminal(const std::map<int,Poly>& driver,const Set& body,
                       const Clauses& clauses,Budget& budget){
  const unsigned k=driver.size();
  need(k>0 && k<=22 && body.size()<=28);
  std::map<int,int> cell;
  for(auto& [x,_]:driver)cell[x]=int(cell.size());
  for(int x:body)if(!driver.count(x))cell[x]=int(cell.size());
  const unsigned count=1u<<k, words=(count+63)/64, nh=1u<<(body.size()-k);
  std::vector<Word> good(words);
  const Word full=k<6?(Word(1)<<count)-1:~Word(0);
  uint64_t size=0;
  Clauses local;
  for(const auto& c:clauses){
    V t;
    for(int x:c)t.push_back((x<0?-1:1)*(1+cell.at(std::abs(x))));
    size+=1+c.size();local.push_back(std::move(t));
  }
  need(size*nh*words<=1200000000ULL);
  for(unsigned h=0;h<nh;++h){
    Clauses check;
    bool possible=true;
    for(const V& c:local){
      V terms;bool yes=false;
      for(int x:c){
        unsigned j=std::abs(x)-1;
        if(j<k)terms.push_back(x);
        else if(bool((h>>(j-k))&1)==(x>0)){yes=true;break;}
      }
      if(yes)continue;
      if(terms.empty()){possible=false;break;}
      check.push_back(std::move(terms));
    }
    budget.add(size);
    if(!possible)continue;
    std::sort(check.begin(),check.end(),[](auto& a,auto& b){return a.size()<b.size();});
    // Bound the bit-parallel work separately from the compressed rows.
    // Charge a work unit per group of up to 16 literal operations.
    uint64_t ticks=0;
    for(unsigned i=0;i<words;++i){
      if(!(i&1023))budget.check();
      Word live=full;
      for(const auto& c:check){
        ticks+=1+c.size();
        if(ticks>=32768){budget.add((ticks+15)/16);ticks=0;}
        Word sat=0;
        for(int x:c){Word v=pattern(std::abs(x)-1,i<<6);sat|=x<0?~v:v;}
        if(!(live&=sat))break;
      }
      need(!(live&good[i]));good[i]|=live;
    }
    budget.add((ticks+15)/16);
  }
  unsigned excluded=0;
  for(Word v:good)excluded+=std::popcount(full&~v);
  need(excluded>0);
  Clause result;
  V independent;
  for(auto& [x,expr]:driver){
    bool matched=false;
    // A reference of zero means the constant column.
    for(size_t j=0;j<=independent.size();++j){
      int ref=j?independent[j-1]:0;
      bool same=true,opposite=true;
      for(unsigned i=0;i<words;++i){
        Word mask=full&~good[i];
        Word diff=pattern(cell.at(x),i<<6)^(ref?pattern(cell.at(ref),i<<6):0);
        if(mask&diff)same=false;
        if(mask&~diff)opposite=false;
        if(!same && !opposite)break;
      }
      if(!same && !opposite)continue;
      auto p=expr;
      if(ref)toggle(p,driver.at(ref));
      if(opposite)flip(p,V{});
      result.push_back(std::move(p));matched=true;break;
    }
    if(!matched)independent.push_back(x);
    budget.check();
  }
  need(excluded==(1u<<independent.size()) && !result.empty());
  return result;
}
inline Reduced cones(const Network& net,Budget& budget){
  Set products,sources,observed;
  DSU xorGraph(net.n);
  for(auto& row:net.xors){
    xorGraph.link(row);
    for(int x:row)if(net.gates.count(x))products.insert(x);
  }
  need(!products.empty());
  Set hot;
  for(int x:products){
    hot.insert(xorGraph.root(x));
    auto& gate=net.gates.at(x);need(gate.inputs.size()==2);
    for(int y:gate.inputs){
      need(!net.gates.count(std::abs(y)));
      sources.insert(std::abs(y));
    }
  }
  // All other AND gates must form acyclic signed OR trees.
  std::map<int,Set> cache;
  size_t stored=0;
  Set active;
  std::function<void(int,Set&,unsigned)> expand=[&](int lit,Set& terms,unsigned depth){
    budget.add();
    int v=std::abs(lit);
    if(!net.gates.count(v) || products.count(v)){terms.insert(lit);return;}
    const auto& g=net.gates.at(v);
    need(lit==-g.output && depth<128 && !active.count(v));
    if(!cache.count(v)){
      active.insert(v);Set children;
      for(int x:g.inputs)expand(-x,children,depth+1);
      need((stored+=children.size())<=300000);
      cache.emplace(v,std::move(children));active.erase(v);
    }
    const auto& s=cache.at(v);need(s.size()<=512);
    budget.add(s.size());terms.insert(s.begin(),s.end());
  };
  for(auto& [x,g]:net.gates)if(!products.count(x)){
    Set unused;expand(-g.output,unused,0);
  }
  Clauses rest;
  size_t expanded=0;
  for(auto& c:net.other){
    Set s;
    for(int x:c)expand(x,s,0);
    if(std::any_of(s.begin(),s.end(),[&](int x){return s.count(-x);}))continue;
    for(int x:s){need(!products.count(std::abs(x)));observed.insert(std::abs(x));}
    budget.add(s.size());need((expanded+=s.size())<=250000);
    rest.emplace_back(s.begin(),s.end());
  }
  Reduced r;
  Set internal,term;
  for(int x=1;x<=net.n;++x){
    if(net.gates.count(x))continue;
    r.variables.insert(x);
    if(!hot.count(xorGraph.root(x)) || sources.count(x))continue;
    (observed.count(x)?term:internal).insert(x);
  }
  Basis bs(budget);
  std::vector<Set> side;
  for(auto row:net.xors){
    if(!hot.count(xorGraph.root(*row.rbegin()))){r.linear.push_back(row);continue;}
    if(!bs.eliminate(row,internal) && !row.empty())side.push_back(row);
  }
  for(auto& [x,_]:bs.piv)r.variables.erase(x);
  std::map<int,Poly> out;
  uint64_t terms=0;
  for(auto& row:side){
    int drive=0;Poly p;
    for(int x:row){
      if(term.count(x)){need(!drive);drive=x;continue;}
      if(!x)flip(p,V{});
      else if(products.count(x)){
        const auto& g=net.gates.at(x);
        auto t=mult(atom(g.inputs[0]),atom(g.inputs[1]),budget);
        if(g.output<0)flip(t,V{});
        toggle(p,t);
      }else flip(p,V{x});
    }
    need((terms+=p.size())<=90000);
    if(drive)need(out.emplace(drive,p).second);
    else if(!p.empty())r.eq.push_back(std::move(p));
  }
  need(out.size()==term.size());
  DSU components(net.n);
  for(auto& c:rest){
    int head=std::abs(c.front());
    for(int x:c)components.join(head,std::abs(x));
  }
  for(auto& e:r.linear)components.link(e);
  Set heads,body;
  for(int v:term)heads.insert(components.root(v));
  for(int v:r.variables)if(heads.count(components.root(v)))body.insert(v);
  for(auto& e:r.linear)for(int v:e)need(!body.count(v));
  for(int v:body){need(!sources.count(v));r.variables.erase(v);}
  for(auto& e:r.eq)for(auto& t:e)for(int v:t)need(!body.count(v));
  for(auto& [_,e]:out)for(auto& t:e)for(int v:t)need(!body.count(v));
  Clauses boundary;
  for(auto& c:rest){
    if(body.count(std::abs(c.front()))){boundary.push_back(c);continue;}
    auto& clause=r.residual.emplace_back();
    need((terms+=2*c.size())<=190000);budget.add(c.size());
    for(int x:c)clause.push_back(atom(x));
  }
  if(!term.empty()){
    if(body.size()==term.size()){
      for(auto& c:boundary){
        auto& clause=r.residual.emplace_back();
        for(int x:c){
          const auto& source=out.at(std::abs(x));
          budget.add(source.size()+1);need((terms+=source.size()+1)<=190000);
          auto p=source;if(x<0)flip(p,V{});
          clause.push_back(std::move(p));
        }
      }
    }else r.residual.push_back(terminal(out,body,boundary,budget));
  }
  return r;
}
} // namespace Structural::circuit
