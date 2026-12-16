// SPDX-License-Identifier: MIT
// List coloring of arbitrary conflict graphs with a clique partition.
// No row/column coordinates or box shape are needed.
#pragma once
#include "layout.hpp"
namespace Structural::partitions {
struct Transversals {
  const Problem& p;
  Guard& budget;
  Lists cover;
  std::vector<Wide> blocked,obligations;
  bool saturated=true;
  unsigned nodes=0;
  static constexpr unsigned max_words=128,max_domain=64*max_words;
  using Domain=std::vector<Wide>;

  explicit Transversals(const Problem& graph,Guard& clock)
    :p(graph),budget(clock),blocked(p.m){
    require(p.m<=128 && p.m%p.q==0);
    require(partitions_of(p.m,p.lines,budget,[&](const Lists& chosen){cover=chosen;return true;}));
    require(cover.size()<=64);
    Graph marked(p.m,std::vector<unsigned char>(p.m));
    for(auto& line:p.lines){
      Wide members=0;
      for(int x:line){
        members|=Wide(1)<<x;
        for(int y:line)marked[x][y]=1;
      }
      obligations.push_back(members);
    }
    for(int x=0;x<p.m;++x)for(int y=0;y<p.m;++y)if(p.conflicts[x][y]){
      blocked[x]|=Wide(1)<<y;
      saturated&=bool(marked[x][y]);
    }
  }
  static int bit_index(Wide bits){
    return Word(bits)?std::countr_zero(Word(bits)):64+std::countr_zero(Word(bits>>64));
  }
  // An independent transversal is one possible inverse image of a label.
  void generate(const V& domain,int color,Domain& choices){
    std::vector<Wide> pools;
    for(const V& line:cover){
      Wide possible=0,required=0;
      for(int x:line){
        if(domain[x]&color)possible|=Wide(1)<<x;
        if(domain[x]==color)required|=Wide(1)<<x;
      }
      if(!possible || (required&(required-1)))return;
      pools.push_back(required?required:possible);
    }
    auto visit=[&](auto&& self,Word todo,Wide used,Wide conflict)->void{
      budget.tick(4);
      require(++nodes<=4000000);
      if(!todo){
        // The generating partition alone need not hit every q-clique.
        // Each candidate used by a coloring must meet ALL of them.
        // This is essential when the final color is inferred.
        budget.tick(obligations.size());
        for(Wide line:obligations)if(!(line&used))return;
        require(choices.size()<max_domain);
        choices.push_back(used);return;
      }
      int best=100,pivot=-1;
      Wide avail=0;
      for(Word slots=todo;slots;slots&=slots-1){
        int j=std::countr_zero(slots);
        Wide allowed=pools[j]&~conflict;
        if(!allowed)return;
        int count=std::popcount(Word(allowed))+std::popcount(Word(allowed>>64));
        if(count<best){best=count;avail=allowed;pivot=j;}
      }
      for(;avail;avail&=avail-1){
        int x=bit_index(avail);
        self(self,todo^(Word(1)<<pivot),used|(Wide(1)<<x),conflict|blocked[x]);
      }
    };
    visit(visit,cover.size()==64?~Word(0):(Word(1)<<cover.size())-1,0,0);
  }

  // Every full q-clique sees q distinct colors. If these cliques cover
  // every conflict, the remaining cells after q-1 disjoint transversals
  // are independent. Omit a label permitted on every unforced cell.
  int implicit(const V& domain)const{
    int best=p.m+1,skip=0;
    if(saturated)for(int k=0;k<p.q;++k){
      int bit=1<<k,forced=0;
      for(int d:domain){
        if(d==bit)++forced;
        if(!(d&bit) && (d&(d-1))){forced=p.m+1;break;}
      }
      if(forced<best){best=forced;skip=bit;}
    }
    return skip;
  }

  // A solution is now a clique in a multipartite compatibility graph.
  // Intersect whole chunks of 64 alternatives. Preserve only nonempty
  // chunks at the next depth, keeping their original word positions.
  struct Live {
    unsigned length=0,size=0;
    Word bits[max_words];
    unsigned index[max_words];
    void all(unsigned n){
      size=n;length=(n+63)/64;
      for(unsigned j=0;j<length;++j){index[j]=j;bits[j]=~Word(0);}
      if(n%64)bits[length-1]=(Word(1)<<(n%64))-1;
    }
    bool intersect(const Live& old,const Word* ok){
      length=size=0;
      for(unsigned j=0;j<old.length;++j){
        unsigned x=old.index[j];
        Word b=old.bits[j]&ok[x];
        if(!b)continue;
        bits[length]=b;index[length++]=x;size+=std::popcount(b);
      }
      return size!=0;
    }
    unsigned compatible(const Word* ok)const{
      unsigned total=0;
      for(unsigned j=0;j<length;++j)total+=std::popcount(bits[j]&ok[index[j]]);
      return total;
    }
  };
  struct Rows {
    unsigned width=0;
    std::vector<Word> matrix;
    const Word* row(unsigned i)const{return matrix.data()+i*width;}
    void compute(const Domain& a,const Domain& b,Guard& budget){
      width=(unsigned(b.size())+63)/64;
      matrix.assign(a.size()*width,0);
      for(size_t i=0;i<a.size();++i){
        budget.tick(1+b.size()/16);
        auto dst=matrix.data()+width*i;
        for(size_t j=0;j<b.size();++j)
          dst[j/64]|=Word(!(a[i]&b[j]))<<(j%64);
      }
    }
  };

  struct Join {
    Guard& budget;
    std::vector<std::vector<Live>> states;
    std::vector<std::vector<Rows>> maps;
    Word work=0;
    Join(Guard& clock,const std::vector<Domain>& choices)
      :budget(clock),states(choices.size()),maps(choices.size()){
      unsigned width=unsigned(choices.size());
      size_t size=0;
      for(unsigned i=0;i<width;++i)for(unsigned j=0;j<width;++j)if(i!=j)
        size+=choices[i].size()*((choices[j].size()+63)/64);
      require(size<=4000000);
      for(unsigned i=0;i<width;++i){
        states[i].resize(width);maps[i].resize(width);
        states[0][i].all(unsigned(choices[i].size()));
        for(unsigned j=0;j<width;++j)if(i!=j)maps[i][j].compute(choices[i],choices[j],budget);
      }
    }
    Wide search(unsigned level,unsigned labels){
      auto& current=states[level];
      int k=std::countr_zero(labels);
      for(unsigned t=labels&(labels-1);t;t&=t-1){
        int j=std::countr_zero(t);
        if(current[j].size<current[k].size)k=j;
      }
      const auto& pivot=current[k];
      unsigned tail=labels^(1u<<k);
      if(!tail)return pivot.size;
      budget.tick(pivot.size+1);
      require((work+=pivot.size+1)<=1200000000);
      Wide sum=0;
      if(!(tail&(tail-1))){
        int j=std::countr_zero(tail);
        const auto& last=current[j];
        const auto& table=maps[k][j];
        for(unsigned z=0;z<pivot.length;++z)for(Word t=pivot.bits[z];t;t&=t-1)
          sum+=last.compatible(table.row(64*pivot.index[z]+std::countr_zero(t)));
        return sum;
      }
      auto& next=states[level+1];
      for(unsigned z=0;z<pivot.length;++z)for(Word t=pivot.bits[z];t;t&=t-1){
        unsigned id=64*pivot.index[z]+std::countr_zero(t);
        bool ok=true;
        for(unsigned u=tail;u;u&=u-1){
          int j=std::countr_zero(u);
          if(!next[j].intersect(current[j],maps[k][j].row(id))){ok=false;break;}
        }
        if(ok){
          Wide value=search(level+1,tail);
          require(sum<=~Wide(0)-value);sum+=value;
        }
      }
      return sum;
    }
  };

  mpz_class count(const V& allowed){
    int skip=implicit(allowed);
    std::vector<Domain> choices;
    for(int k=0;k<p.q;++k)if((1<<k)!=skip){
      auto& domain=choices.emplace_back();
      generate(allowed,1<<k,domain);
      if(domain.empty())return 0;
    }
    std::sort(choices.begin(),choices.end(),[](auto& a,auto& b){return a.size()<b.size();});
    Join join(budget,choices);
    Wide total=join.search(0,(1u<<choices.size())-1);
    mpz_class z;
    mpz_import(z.get_mpz_t(),1,1,sizeof(total),0,0,&total);
    return z;
  }
};
} // namespace Structural::partitions
