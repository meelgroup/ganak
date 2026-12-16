// SPDX-License-Identifier: MIT
#pragma once
#include "fibers.hpp"
namespace Structural::partitions {
// Incidence masks for regular bipartite factors. These are resource
// ceilings only. All dimensions below come from the verified graph.
constexpr int max_order=9;
using G=std::array<int,max_order>;
using Wide=__uint128_t;
inline int pop(int x){return std::popcount(unsigned(x));}
inline int first(int x){return std::countr_zero(unsigned(x));}
inline Word edge(int i,int j){
  if(i<j)std::swap(i,j);
  return Word(1)<<(i*(i-1)/2+j);
}
struct Group {
  int size;
  int kind; // Index of the column conflict graph, -1 for no edges.
  bool operator==(const Group&)const=default;
};
using Bundle=std::vector<Group>;
inline int degree(const Bundle& a){
  int result=0;for(auto g:a)result+=g.size;return result;
}
struct Layout {
  int n;
  Bundle rows;
  std::vector<Word> patterns;
};

// Two transverse clique partitions imply a row and a column permutation
// of the values. Reconstruct the complete extra conflict relation. Within
// each connected row group every pair of rows must induce the same
// undirected column graph, which can differ between groups.
inline Layout analyze(const Problem& p,const Lists& rows,const Lists& cols){
  const int n=p.q;
  G cells[max_order]={};
  V col(p.m,-1);
  for(int j=0;j<n;++j)for(int cell:cols[j])col[cell]=j;
  for(int i=0;i<n;++i)for(int cell:rows[i])cells[i][col[cell]]=cell;
  Word links[max_order][max_order]={};
  for(int r=0;r<n;++r)for(int t=0;t<r;++t)
    for(int i=0;i<n;++i)for(int j=0;j<i;++j){
      bool a=p.conflicts[cells[r][i]][cells[t][j]];
      require(a==bool(p.conflicts[cells[r][j]][cells[t][i]]));
      if(a)links[r][t]=links[t][r]=links[r][t]|edge(i,j);
    }
  Layout l{n,{},{}};
  int todo=(1<<n)-1;
  while(todo){
    V g{first(todo)};todo&=todo-1;
    for(size_t k=0;k<g.size();++k)for(int j=0;j<n;++j)
      if((todo>>j&1) && links[g[k]][j]){g.push_back(j);todo^=1<<j;}
    if(g.size()==1){l.rows.push_back({1,-1});continue;}
    require(g.size()<=4);
    Word mask=links[g[0]][g[1]];
    for(int i:g)for(int j:g)if(i!=j)require(mask==links[i][j]);
    auto it=std::find(l.patterns.begin(),l.patterns.end(),mask);
    int id=int(it-l.patterns.begin());
    if(it==l.patterns.end())l.patterns.push_back(mask);
    l.rows.push_back({int(g.size()),id});
  }
  std::sort(l.rows.begin(),l.rows.end(),[](auto a,auto b){return a.size>b.size;});
  return l;
}

inline Layout axes(const Problem& p,Guard& budget){
  require(p.q<=max_order && p.m==p.q*p.q);
  Layout out{};
  unsigned attempts=0;
  bool found=partitions_of(p.m,p.lines,budget,[&](const Lists& rows){
    Lists trans;
    V part(p.m);
    for(int i=0;i<p.q;++i)for(int x:rows[i])part[x]=i;
    for(auto& c:p.lines){
      int seen=0;for(int x:c)seen|=1<<part[x];
      if(pop(seen)==p.q)trans.push_back(c);
    }
    return partitions_of(p.m,trans,budget,[&](const Lists& cols){
      require(++attempts<=1000);
      budget.tick(1000);
      try{out=analyze(p,rows,cols);return true;}
      catch(const Miss&){return false;}
    });
  });
  require(found);
  return out;
}

// A restriction on a clique can be imposed after the unrestricted sum.
// Under symbol permutations every injection on these cells occurs equally.
inline std::pair<Word,Word> clue_fraction(const Problem& p,Guard& budget){
  require(p.q>0 && p.q<=max_order);
  int full=(1<<p.q)-1;
  V cells,marked(p.m);
  for(auto& group:p.failures)for(auto& condition:group)marked[condition.first]=1;
  for(int i=0;i<p.m;++i)if(p.allowed[i]!=full || marked[i]){
    for(int j:cells)require(p.conflicts[i][j]);
    cells.push_back(i);
  }
  if(int(cells.size())>p.q)return {0,1};
  Word denom=1;
  for(int k=0;k<int(cells.size());++k)denom*=p.q-k;
  auto valid=constrained(p,budget,[&](const V& domain){
    std::vector<Word> dp{1};
    dp.resize(size_t(1)<<p.q);
    for(int i:cells){
      budget.tick(full+1);
      std::vector<Word> next(full+1);
      for(int m=0;m<=full;++m)if(dp[m])
        for(int b=domain[i]&~m;b;b&=b-1)next[m|(b&-b)]+=dp[m];
      dp.swap(next);
    }
    return std::accumulate(dp.begin(),dp.end(),Word(0));
  });
  require(valid<=denom);
  return {valid.get_ui(),denom};
}

// Split row groups into at most three bundles without breaking any group.
// Keep the third bundle as small as possible. Free singleton rows can be
// combined inside a bundle since their only constraints are on the axes.
inline std::array<Bundle,3> split(const Layout& l){
  std::array<Bundle,3> best,trial;
  int cost=100;
  auto visit=[&](auto&& self,int k)->void{
    if(k==int(l.rows.size())){
      int a=degree(trial[0]),b=degree(trial[1]),c=degree(trial[2]);
      if(a>=b && b>=c && 10*c+a<cost){best=trial;cost=10*c+a;}
      return;
    }
    for(auto& bundle:trial)if(degree(bundle)+l.rows[k].size<=4){
      bundle.push_back(l.rows[k]);self(self,k+1);bundle.pop_back();
    }
  };
  visit(visit,0);require(cost<100);
  for(auto& part:best){
    int free=0;
    while(!part.empty() && part.back().kind<0){++free;part.pop_back();}
    if(free)part.push_back({free,-1});
    require(part.size()<=2);
  }
  return best;
}
} // namespace Structural::partitions
