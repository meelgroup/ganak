// SPDX-License-Identifier: MIT
#pragma once
#include "generic.hpp"

namespace Structural::witness::generic {
// When every component permits two rows under the same condition, their
// support membership is identical. Their labelled selector choices remain
// independent, so each row contributes a separate power in the final count.
inline std::pair<Layout,std::vector<unsigned>> collapse(const Layout& l,const Clock& timer){
  need(l.rows>=2 && l.rows<=255,"row classes");
  std::vector<unsigned> classes(l.rows);
  unsigned blocks=0;
  for(auto &[_,p]:l.parts)if(!p.rows.empty()){
    need(p.local.size()<=24 && ++blocks<=6,"wide blocks");
    std::vector<Clauses> tests(l.rows);
    for(auto r:p.rows)tests[r].emplace_back();
    for(const auto& g:p.guards)if(g.active>=0){
      auto& c=tests[p.rows[g.active]].emplace_back(g.terms);
      std::sort(c.begin(),c.end());
    }
    std::map<std::pair<unsigned,Clauses>,unsigned> ids;
    for(unsigned r=0;r<l.rows;++r){
      timer.check();std::sort(tests[r].begin(),tests[r].end());
      auto key=std::make_pair(classes[r],std::move(tests[r]));
      classes[r]=ids.try_emplace(std::move(key),ids.size()).first->second;
    }
  }
  std::vector<unsigned> sizes(*std::max_element(classes.begin(),classes.end())+1);
  need(sizes.size()<=128 && sizes.size()>=2,"distinct classes");
  for(auto j:classes)++sizes[j];
  Layout out{unsigned(sizes.size()),{}};
  for(auto& [label,p]:l.parts){
    timer.check();
    auto& q=out.parts[label];
    q.local=p.local;
    std::vector<bool> used(sizes.size());
    std::vector<int> mapping(p.rows.size(),-1);
    for(unsigned j=0;j<p.rows.size();++j){
      unsigned r=classes[p.rows[j]];
      if(used[r])continue;
      used[r]=true;mapping[j]=q.rows.size();
      q.rows.push_back(r);
    }
    for(auto& g:p.guards){
      if(g.active<0)q.guards.push_back(g);
      else if(mapping[g.active]>=0)q.guards.push_back({mapping[g.active],g.terms});
    }
  }
  return {std::move(out),std::move(sizes)};
}
inline mpz_class wide(const Layout& original,const Clock& timer,std::string& method){
  auto [layout,weights]=collapse(original,timer);
  auto sys=decode(layout,timer);
  need(sys.types.size()==1,"wide histogram types");
  const auto& [h,k]=*sys.types.begin();
  method="weighted-pivot classes "+std::to_string(layout.rows);
  split::Wide solver(timer);
  auto z=solver.run({k,sys.rows,h},weights);
  return z*sys.independent;
}
}
