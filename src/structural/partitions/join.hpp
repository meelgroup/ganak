// SPDX-License-Identifier: MIT
// Complementary regular factors, extending local posets/bands.cpp to
// arbitrary conflict graphs, including different graphs per row group.
#pragma once
#include "factors.hpp"

namespace Structural::partitions {
// When a simple clique cover of the column graph gives small codes,
// encode a symbol's column neighborhood as a mixed-radix tuple. Each
// clique contributes at most one column. Absence needs its own digit
// unless the degree forces every clique to be met. A histogram of the
// tuples determines the graph up to a permutation of the symbols.
struct FactorMemo {
  const Engine& e;
  int d,kind,width=0;
  Catalogue& cat;
  Word packed[max_order][1<<max_order]={};
  std::unordered_map<Word,Word> memo;
  FactorMemo(const Engine& engine,const Group& group,const Layout& l,Catalogue& t)
    :e(engine),d(group.size),kind(group.kind),cat(t){
    if(kind<0)return;
    const Word edges=l.patterns[kind];
    Lists parts;
    for(int i=0;i<e.n;++i){
      auto it=std::find_if(parts.begin(),parts.end(),[&](const V& part){
        return std::all_of(part.begin(),part.end(),[&](int j){return bool(edges&edge(i,j));});
      });
      if(it==parts.end())parts.push_back({i});
      else it->push_back(i);
    }
    int range=1,absent=(int(parts.size())!=d);
    G rank={};
    for(auto& part:parts){
      int digit=absent;
      for(int vertex:part)rank[vertex]=range*(digit++);
      range*=digit;
    }
    int bits=std::bit_width(unsigned(d));
    if(range*bits>64 || e.n*7>64)return;
    width=bits;
    for(int i=0;i<e.n;++i)for(int mask=1;mask<=e.full;++mask)
      packed[i][mask]=packed[i][mask&(mask-1)]+(Word(rank[i])<<(7*first(mask)));
  }
  Word value(const G& g,const G& back){
    if(!width){
      G perm={};
      Word id=cat.lookup(g,perm);
      auto [it,fresh]=memo.emplace(id,0);
      if(fresh)it->second=plain(e,g);
      return it->second;
    }
    Word labels=0,histogram=0;
    for(int i=0;i<e.n;++i)labels+=packed[back[i]][g[i]];
    for(int k=0;k<e.n;++k,labels>>=7)histogram+=Word(1)<<((labels&127)*width);
    auto it=memo.find(histogram);
    if(it!=memo.end())return it->second;
    require(memo.size()<500000);
    return memo[histogram]=plain(e,g);
  }
};

struct Section {
  int members;
  std::vector<G> choices;
};
struct SplitJoin {
  const Engine& e;
  FactorMemo second,third;
  G left={},h={},tail={};
  std::vector<Section> sections;
  Word leaves=0;
  SplitJoin(const Engine& engine,const Layout& l,Tables& tables,Group b,Group c)
    :e(engine),second(engine,b,l,tables[b.size]),third(engine,c,l,tables[c.size]){}

  // Components of the union of the two conflict graphs can be split
  // independently, up to the as-yet unchecked global symbol degrees.
  void prepare(Word maskB,Word maskC){
    sections.clear();
    int todo=e.full;
    while(todo){
      int block=0,fringe=todo&-todo;
      while(fringe){
        int i=first(fringe);fringe&=fringe-1;
        block|=1<<i;todo^=1<<i;
        for(int p=todo;p;p&=p-1)
          if((maskB|maskC)&edge(i,first(p)))fringe|=p&-p;
      }
      sections.push_back({block,{}});
      auto& choices=sections.back().choices;
      G part={};
      auto visit=[&](auto&& self,int rest)->void{
        e.budget.tick();
        if(!rest){
          require(choices.size()<100000);
          choices.push_back(part);
          return;
        }
        int i=first(rest),skipB=0,skipC=0;
        for(int q=block^rest;q;q&=q-1){
          int j=first(q);
          if(maskB&edge(i,j))skipB|=part[j];
          if(maskC&edge(i,j))skipC|=left[j]^part[j];
        }
        int pool=left[i]&~skipB;
        for(int set=pool;set;set=(set-1)&pool){
          if(pop(set)!=second.d || ((left[i]^set)&skipC))continue;
          part[i]=set;
          self(self,rest&(rest-1));
        }
      };
      visit(visit,block);
    }
    std::sort(sections.begin(),sections.end(),[](auto& a,auto& b){return a.choices.size()<b.choices.size();});
  }

  Wide complete(size_t k,const G& back){
    if(k==sections.size()){
      e.budget.tick();
      require(++leaves<=1500000000);
      int once=0,twice=0,thrice=0,four=0;
      for(int i=0;i<e.n;++i){
        int x=h[i];
        four|=thrice&x;thrice|=twice&x;twice|=once&x;once|=x;
        tail[i]=left[i]^x;
      }
      // There are exactly n*d edges, so a lower bound d on every
      // symbol degree forces equality for every symbol on both sides.
      if((second.d==1?once:second.d==2?twice:second.d==3?thrice:four)!=e.full)return 0;
      return Wide(second.value(h,back))*third.value(tail,back);
    }
    Wide total=0;
    const auto& section=sections[k];
    for(auto& part:section.choices){
      for(int p=section.members;p;p&=p-1)h[first(p)]=part[first(p)];
      total+=complete(k+1,back);
    }
    return total;
  }
  Wide join(const G& a,const Profile& pat,const G& back){
    left=e.inverse(a);
    Word leftMask=second.kind<0?0:pat[second.kind];
    Word rightMask=third.kind<0?0:pat[third.kind];
    prepare(leftMask,rightMask);
    // Complementing both equally constrained sides is a fixed-point
    // free involution. Keep one ordering at the first column.
    if(second.d==third.d && leftMask==rightMask){
      for(auto& section:sections)if(section.members&1){
        auto& v=section.choices;
        v.erase(std::remove_if(v.begin(),v.end(),[&](const G& x){
          return x[0]>(left[0]^x[0]);
        }),v.end());
      }
      return 2*complete(0,back);
    }
    return complete(0,back);
  }
};

// Average over the *joint* orbit of the column restrictions. Relabeling
// a regular graph changes every pattern by the same permutation. Counting
// all alignments before division retains the graph stabilizer correctly.
inline mpz_class contract(const Layout& l,Guard& clock,std::string& info){
  Engine e(l.n,clock);
  auto groups=split(l);
  int a=degree(groups[0]),b=degree(groups[1]),c=degree(groups[2]);
  require(a>=b && b>=c && a+b+c==e.n && a<=4);
  Orbit orbit(e,l);
  auto tables=catalogue(e,a);
  auto lhs=weights(e,tables[a],groups[0],orbit);
  Wide result=0;
  if(c<=1){
    const bool same=groups[0]==groups[1];
    Weights aux;
    if(!same)aux=weights(e,tables[b],groups[1],orbit);
    const auto& rhs=same?lhs:aux;
    std::vector<unsigned> marked(e.factorial[e.n]);
    for(size_t i=0;i<lhs.size();++i){
      auto& rec=tables[a].classes[i];
      auto& g=rec.row;
      std::vector<std::pair<G,G>> actions;
      if(c && a>=2){
        Isomorphism iso(e,rec,rec);iso.actions=&actions;iso.run<false>();
      }
      auto consume=[&](const G& border){
        // Automorphisms of the first factor transport matchings of its
        // complement. They also permute the summed alignment set. The
        // total over that set is identical for every transported matching.
        Word multiplicity=1;
        if(!actions.empty()){
          G matching={},moved={};
          for(int t=0;t<e.n;++t)matching[t]=first(border[t]^g[t]);
          int id=e.permutation_id(matching,e.n);
          if(marked[id]==i+1)return;
          marked[id]=unsigned(i+1);
          for(auto& [cols,values]:actions){
            for(int t=0;t<e.n;++t)moved[cols[t]]=values[matching[t]];
            int other=e.permutation_id(moved,e.n);
            if(marked[other]!=i+1){marked[other]=unsigned(i+1);++multiplicity;}
          }
        }
        G perm={};
        int j=tables[b].lookup(e.inverse(border),perm);
        // Interchanging two identical bundles maps labelled triples
        // bijectively to those with the two graph classes reversed.
        if(same && size_t(j)<i)return;
        auto map=orbit.transform(perm);
        Word sum=0;
        for(size_t k=0;k<orbit.patterns.size();++k)sum+=Word(lhs[i][k])*rhs[j][map[k]];
        result+=Wide(sum)*tables[a].labelled[i]*multiplicity*(same && size_t(j)>i?2:1);
      };
      if(c)e.extend(g,consume);else consume(g);
    }
  }else{
    require(groups[1].size()==1 && groups[2].size()==1);
    SplitJoin join(e,l,tables,groups[1][0],groups[2][0]);
    for(size_t i=0;i<lhs.size();++i){
      auto& rec=tables[a].classes[i];
      if(std::none_of(lhs[i].begin(),lhs[i].end(),[](auto w){return w!=0;}))continue;
      // A witnessed automorphism of the first factor transports every
      // alignment to another with the same completion count. Even a
      // partial list is safe: mark each transported alignment once.
      std::vector<G> maps;
      Isomorphism iso(e,rec,rec);iso.maps=&maps;iso.run<false>();
      std::vector<bool> used(orbit.patterns.size());
      for(size_t k=0;k<orbit.patterns.size();++k)if(lhs[i][k] && !used[k]){
        clock.tick(64);
        used[k]=true;
        Word mass=1;
        for(auto& perm:maps){
          auto p=orbit.rename(orbit.patterns[k],orbit.renaming(perm));
          int j=orbit.ids.at(p);
          require(lhs[i][k]==lhs[i][j]);
          if(!used[j]){used[j]=true;++mass;}
        }
        auto rest=join.join(rec.row,orbit.patterns[k],orbit.back[k]);
        result+=rest*lhs[i][k]*tables[a].labelled[i]*mass;
      }
    }
  }
  // At most n! times the number of unrestricted Latin squares. The
  // product of the regular permanent bounds keeps this below 2^120
  // at order <=9. Each inner product uses <=1536 terms below 2^52.
  require(result%orbit.patterns.size()==0);
  result/=orbit.patterns.size();
  info="orbit factors order="+std::to_string(e.n)+" graphs="+std::to_string(l.patterns.size())+
       " alignments="+std::to_string(orbit.patterns.size())+
       " classes="+std::to_string(lhs.size());
  mpz_class z;
  mpz_import(z.get_mpz_t(),1,1,sizeof(result),0,0,&result);
  return z;
}
} // namespace Structural::partitions
