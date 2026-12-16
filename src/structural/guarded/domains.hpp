// SPDX-License-Identifier: MIT
#pragma once
#include "generic.hpp"
#include <unordered_map>

// Compile private CNF to small, disjoint finite domains. Values within a
// domain are *assignments*, even when their effects on all rows coincide.
// Each guard restricts some domains. Each crossing private clause forbids
// one Cartesian product of subdomains. No designated coordinate encoding,
// cardinality, pairing, equal blocks, or global polarity is required.
namespace Structural::witness::domains {
using namespace generic;
struct Work {
  const Clock &timer;
  U left, ticks=0;
  void pay(U n=1) {
    need(left>=n,"domain work"); left-=n;
    if((ticks+=n)>=32768){ticks=0;timer.check();}
  }
};
struct Product {
  Mask full=0,starts=0,ends=0;
  bool ternary=true;
  std::vector<Mask> cells,bad,required;
  Mask present=0;
  auto operator<=>(const Product&)const=default;

  // Packed fields have between one and 64 bits each. Setting the high bit
  // guards against a borrow between fields. A zero lower field clears it.
  bool nonempty(Mask q) const {
    return (((((q|ends)-starts)|q)&ends)==ends);
  }
  U size(Mask q) const {
    if(ternary){
      // In a nonempty field of at most three bits there are one, two
      // or three choices. Count triples across all fields in parallel.
      unsigned threes=pc(q&(q>>1)&(q>>2)&starts&~ends&~(ends>>1));
      U n=U(1)<<(pc(q)-cells.size()-2*threes);
      while(threes--)n*=3;
      return n;
    }
    U n=1;for(auto field:cells)n*=pc(field&q);
    return n;
  }
  bool possible(Mask q) const {
    if(!nonempty(q))return false;
    for(auto b:bad)if(!(q&~b))return false;
    return true;
  }
};
// Canonicalize domain and value order by guard incidences. Ties need not
// resolve the isomorphism: tables are shared only after comparing the full
// result including every permuted forbidden box.
inline void reorder(Product& a,Work& work){
  std::array<Mask,128> signature{},perm{};
  for(unsigned j=0;j<a.required.size();++j){
    for(Mask t=a.required[j];t;t&=t-1)signature[first(t)]|=Mask(1)<<j;
  }
  using Column=std::vector<std::pair<Mask,unsigned>>;
  std::vector<Column> columns;
  for(Mask scope:a.cells){
    auto &c=columns.emplace_back();
    for(Mask t=scope;t;t&=t-1)c.emplace_back(signature[first(t)],first(t));
    std::sort(c.begin(),c.end());
  }
  std::sort(columns.begin(),columns.end(),[](auto& l,auto& r){
    if(l.size()!=r.size())return l.size()<r.size();
    for(unsigned i=0;i<l.size();++i)
      if(l[i].first!=r[i].first)return l[i].first<r[i].first;
    return false;
  });
  a.cells.clear();
  a.starts=a.ends=0;
  unsigned next=0;
  for(const auto& c:columns){
    Mask bits=0;
    for(auto [_,slot]:c)bits|=perm[slot]=Mask(1)<<next++;
    a.cells.push_back(bits);
    a.starts|=bits&-bits;
    a.ends|=Mask(1)<<(next-1);
  }
  auto map=[&](Mask s){
    work.pay(1+pc(s));
    Mask bits=0;
    for(Mask t=s;t;t&=t-1)bits|=perm[first(t)];
    return bits;
  };
  for(auto& q:a.required)q=map(q);
  for(auto& b:a.bad)b=map(b);
}
inline Product compile(const Part& p,unsigned rows,Work &work) {
  unsigned n=p.local.size();
  need(n && n<=128 && rows<=128,"domain dimensions");
  DisjointSets groups(n+1);
  // A guarded disjunction must fit inside one module. Unconditional
  // clauses can always be left crossing, even if they are binary.
  for(bool mandatory:{true,false})for(const auto& g:p.guards) {
    work.pay(1+g.terms.size());
    if((g.active>=0)!=mandatory || g.terms.empty())continue;
    if(!mandatory && g.terms.size()>3)continue;
    for(auto t:g.terms){
      unsigned a=groups.root(std::abs(g.terms[0])), b=groups.root(std::abs(t));
      if(a==b)continue;
      if(unsigned(groups.size(a)+groups.size(b))>truth::inputs_per_word){need(!mandatory,"domain width");continue;}
      groups.join(a,b);
    }
  }
  std::vector<Clause> vars(n+1);
  std::vector<std::vector<const Clause*>> local(n+1);
  std::vector<const Guard*> other;
  for(unsigned j=1;j<=n;++j)vars[groups.root(j)].push_back(j);
  for(auto& g:p.guards){
    if(g.active<0 && !g.terms.empty()){
      unsigned id=groups.root(std::abs(g.terms.front()));
      if(std::all_of(g.terms.begin(),g.terms.end(),[&](int t){
        return groups.root(std::abs(t))==id;
      })){local[id].push_back(&g.terms);continue;}
    }
    other.push_back(&g);
  }
  Product a;
  unsigned used=0;
  Mask bound=1;
  std::vector<unsigned> slot(n+1);
  std::vector<Mask> sat(2*n+1),field(n+1);
  for(unsigned id=1;id<=n;++id)if(!vars[id].empty()){
    const auto &v=vars[id];
    for(unsigned j=0;j<v.size();++j)slot[v[j]]=j;
    U allowed=truth::valid(unsigned(v.size()));
    for(auto c:local[id]){
      work.pay(1+c->size());
      U hits=0;
      for(int x:*c){
        U value=truth::variable(slot[std::abs(x)]);
        hits|=x<0 ? ~value : value;
      }
      allowed&=hits;
    }
    Mask bits=0;
    for(;allowed;allowed&=allowed-1){
      unsigned value=std::countr_zero(allowed);
      need(used<128,"domain capacity");
      Mask bit=Mask(1)<<used++;
      bits|=bit;
      for(auto t:v)sat[int(n)+(((value>>slot[t])&1)?t:-t)]|=bit;
    }
    need(bits,"empty domain");
    bound*=pc(bits); need(bound<=~U(0),"domain product");
    for(auto t:v)field[t]=bits;
    a.cells.push_back(bits);
    a.ternary &= pc(bits)<=3;
    a.full|=bits;
    a.starts|=bits&-bits;
    a.ends|=Mask(1)<<(used-1);
  }
  a.required.assign(rows,a.full);
  for(auto r:p.rows)a.present|=Mask(1)<<r;
  for(auto g:other){
    work.pay(1+g->terms.size());
    Mask satisfied=0,scope=0;
    for(int t:g->terms){satisfied|=sat[int(n)+t];scope|=field[std::abs(t)];}
    if(g->active<0){
      Mask b=a.full&~satisfied;
      if(a.nonempty(b))a.bad.push_back(b);
      need(a.bad.size()<=1024,"domain clauses");
    }else{
      auto row=p.rows[g->active];
      if(g->terms.empty())a.present&=~(Mask(1)<<row);
      else a.required[row]&=~(scope&~satisfied);
    }
  }
  reorder(a,work);
  std::sort(a.bad.begin(),a.bad.end());
  a.bad.erase(std::unique(a.bad.begin(),a.bad.end()),a.bad.end());
  return a;
}
struct Hash {
  size_t operator()(Mask x) const {
    U h=U(x)*0x9e3779b97f4a7c15ULL+std::rotl(U(x>>64),23)*0xbf58476d1ce4e5b9ULL;
    return h^(h>>31);
  }
};
class Table {
  const Product& p;
  Work& work;
  // Count points of q outside every forbidden box by removing points
  // in the first forbidden box they match. Every repeated intersection
  // denotes exactly the same residual product.
  U outside(Mask q,const Mask* bad,unsigned end) {
    work.pay(end+(p.ternary?1:p.cells.size()));
    for(unsigned i=0;i<end;++i)if(!(q&~bad[i]))return 0;
    U n=p.size(q);
    if(end<=6){
      for(unsigned i=0;i<end;++i){
        Mask t=q&bad[i];
        if(p.nonempty(t))n-=outside(t,bad,i);
      }
    }else{
      std::vector<Mask> maximal;
      for(unsigned i=0;i<end;++i){
        Mask t=q&bad[i];
        if(!p.nonempty(t))continue;
        work.pay(1+maximal.size());
        bool dominated=false;
        for(unsigned j=0;j<maximal.size();){
          if(!(t&~maximal[j])){dominated=true;break;}
          if(!(maximal[j]&~t)){maximal[j]=maximal.back();maximal.pop_back();}
          else ++j;
        }
        if(!dominated)maximal.push_back(t);
      }
      for(unsigned i=0;i<maximal.size();++i)
        n-=outside(maximal[i],maximal.data(),i);
    }
    return n;
  }
  struct State {
    Mask q;
    std::vector<int> next;
    std::optional<U> count;
  };
  std::vector<State> states;
  std::unordered_map<Mask,int,Hash> index;
  int intern(Mask q){
    if(auto it=index.find(q);it!=index.end())return it->second;
    work.pay(p.bad.size()+1);
    need(index.size()<300000,"domain intersections");
    int id=-1;
    if(p.possible(q)){
      need(states.size()<65536,"domain states");
      id=int(states.size());
      states.push_back({q,{},{}});
    }
    index.emplace(q,id);return id;
  }
public:
  Table(const Product& a,Work& b):p(a),work(b){intern(a.full);}
  bool viable()const{return !states.empty();}
  int add(int k,unsigned row){
    if(k<0 || !(p.present>>row&1))return -1;
    if(states[k].next.empty())states[k].next.resize(p.required.size(),-2);
    int id=states[k].next[row];
    if(id==-2){
      id=intern(states[k].q&p.required[row]);
      states[k].next[row]=id;
    }
    return id;
  }
  U count(int k) {
    if(k<0)return 0;
    auto& s=states[k];
    if(!s.count)s.count=outside(s.q,p.bad.data(),p.bad.size());
    return *s.count;
  }
  Hist histogram(){
    // Each reachable restriction is generated by a set of rows. Closing
    // this set under implied rows gives a one-to-one name for the state.
    // Every actual support S is closed: a private assignment witnessing
    // S belongs to the intersection and refutes every row outside S.
    std::vector<std::pair<Mask,int>> closed;
    for(unsigned id=0;id<states.size();++id){
      Mask s=0;
      work.pay(p.required.size());
      for(Mask t=p.present;t;t&=t-1){
        unsigned r=first(t);
        if(add(id,r)==int(id))s|=Mask(1)<<r;
      }
      closed.emplace_back(s,id);
    }
    std::sort(closed.rbegin(),closed.rend());
    std::vector<std::vector<std::pair<Mask,U>>> present(p.required.size()+1);
    Hist exact;
    // The table gives upper-set masses. Invert in decreasing numeric order
    // (every proper superset is larger), scanning only the rarest row list.
    for(auto [s,id]:closed){
      U w=count(id);
      if(!w)continue;
      unsigned j=p.required.size();
      for(Mask t=s;t;t&=t-1)if(present[first(t)].size()<present[j].size())j=first(t);
      work.pay(present[j].size()+pc(s)+1);
      for(auto [t,mass]:present[j])if(!(s&~t)){
        need(w>=mass,"closure order"); w-=mass;
      }
      if(!w)continue;
      exact[s]=w;
      for(Mask t=s;t;t&=t-1)present[first(t)].emplace_back(s,w);
      present.back().emplace_back(s,w);
    }
    return exact;
  }
};

// Rows may be uncovered after several choices. The next support must
// have size at least ceil(missing/remaining) in a non-increasing order.
// Enumerate each multiset once and restore labels by the multinomial.
class Cover {
  Work& work;
  struct Bin {Mask s; U mass;unsigned capacity;};
  std::vector<Bin> bins;
  std::vector<std::vector<unsigned>> index;
  std::array<unsigned,8> picked{};
  mpz_class answer=0;
  unsigned k,rows;
  void terminal(unsigned multiplicity){
    mpz_class w=multiplicity;
    std::array<Mask,8> depth{};
    for(unsigned j=0;j<k;++j){
      const auto &b=bins[picked[j]];
      if constexpr(sizeof(unsigned long)>=sizeof(U))w*=static_cast<unsigned long>(b.mass);
      else w*=as_mpz(b.mass);
      Mask carry=b.s;
      for(unsigned d=0;carry;++d){
        auto t=depth[d]&carry;
        depth[d]|=carry;carry=t;
      }
    }
    for(unsigned d=2;d<=k;++d)if(depth[d-1]!=depth[d])
      w*=split::power((1u<<d)-1,pc(depth[d-1]^depth[d]));
    answer+=w;
  }
  void walk(Mask missing,unsigned left,unsigned first_id,unsigned rep,unsigned mult){
    unsigned n=pc(missing);
    if(left==1 && n){
      unsigned r=first(missing);
      for(Mask t=missing;t;t&=t-1)if(index[first(t)].size()<index[r].size())r=first(t);
      work.pay(index[r].size()+n);
      for(unsigned i:index[r]){
        if(bins[i].capacity<n)break;
        if(i<first_id || (missing&~bins[i].s))continue;
        picked[k-1]=i;
        terminal(i==first_id?mult/(rep+1):mult);
      }
      return;
    }
    for(unsigned i=first_id;i<bins.size();++i){
      work.pay();
      const auto &b=bins[i];
      if(b.capacity*left<n)break;
      Mask rest=missing&~b.s;
      if(pc(rest)>b.capacity*(left-1))continue;
      picked[k-left]=i;
      unsigned run=i==first_id?rep+1:1;
      if(left==1)terminal(mult/run);
      else walk(rest,left-1,i,run,mult/run);
    }
  }
public:
  explicit Cover(Work& w):work(w){}
  mpz_class run(const Hist& h,unsigned copies,unsigned r){
    k=copies;rows=r;
    need(k>=2 && k<=7,"cover degree");
    index.resize(rows);
    for(auto [s,mass]:h)bins.push_back({s,mass,pc(s)});
    std::sort(bins.begin(),bins.end(),[](auto a,auto b){return a.capacity>b.capacity;});
    for(unsigned i=0;i<bins.size();++i){
      work.pay(1+bins[i].capacity);
      for(Mask t=bins[i].s;t;t&=t-1)index[first(t)].push_back(i);
    }
    for(const auto& v:index)if(v.empty())return 0;
    walk(ones(rows),k,0,0,split::factorial(k));
    return answer;
  }
};
constexpr unsigned max_blocks=6;
using IDs=std::array<int,max_blocks>;
struct Key {
  Mask remaining;
  IDs ids;
  bool operator==(const Key&)const=default;
};
struct KeyHash {
  size_t operator()(const Key& key) const {
    U h=Hash{}(key.remaining);
    for(auto id:key.ids)h=(h^U(id))*0x9e3779b97f4a7c15ULL;
    return h^(h>>29);
  }
};
class Search {
  Work work;
  std::map<Product,Table> distinct;
  std::array<Table*,max_blocks> blocks{};
  unsigned n=0;
  std::unordered_map<Key,mpz_class,KeyHash> memo;
  // The chosen truth values of selectors on processed rows specify a
  // restriction per component. Branch on every nonempty subset of legal
  // selectors. A selector whose restriction is already implied contributes
  // two choices in every branch, except for the globally empty choice.
  mpz_class visit(Mask rows,IDs ids) {
    work.pay(1+pc(rows)*n);
    for(unsigned i=1;i<n;++i)if(blocks[i]==blocks[i-1])
      for(unsigned j=i;j && blocks[j]==blocks[j-1] && ids[j]<ids[j-1];--j)
        std::swap(ids[j],ids[j-1]);
    Key key{rows,ids};
    if(auto it=memo.find(key);it!=memo.end())return it->second;
    mpz_class factor=1,total=0;
    unsigned best=~0u,must=0,neutral=0;
    Mask orbit=0;
    IDs next{};
    for(Mask bits=rows;bits;bits&=bits-1){
      unsigned row=first(bits),changed=0,same=0;
      IDs child{};
      for(unsigned b=0;b<n;++b){
        int id=child[b]=blocks[b]->add(ids[b],row);
        if(id==ids[b])++same;
        else if(id>=0)changed|=1u<<b;
      }
      if(!changed){
        if(!same)return 0;
        factor*=(1u<<same)-1;
        rows^=Mask(1)<<row;
      }else{
        unsigned score=unsigned(std::popcount(changed))+(same?max_blocks+1:0);
        if(score<best){
          best=score;orbit=Mask(1)<<row;must=changed;neutral=same;next=child;
        }else if(child==next)orbit|=Mask(1)<<row;
      }
    }
    if(!rows){
      total=1;
      for(unsigned i=0;i<n;++i)total*=as_mpz(blocks[i]->count(ids[i]));
    }else{
      rows^=orbit;
      const unsigned m=pc(orbit),mult=1u<<neutral;
      // Rows with the same transition vector impose identical residual
      // restrictions. For d changed components appearing in the union
      // of m nonempty choices, every one must be chosen at least once.
      std::array<mpz_class,max_blocks+1> weight;
      if(m>1){
        for(unsigned d=0;d<=unsigned(std::popcount(must));++d){
          for(unsigned j=0;j<=d;++j){
            auto term=split::power((mult<<j)-1,m);
            term*=unsigned(choose(d,j));
            if((d-j)&1)weight[d]-=term;else weight[d]+=term;
          }
        }
      }
      if(neutral){
        auto v=visit(rows,ids);
        if(m>1)total=v*weight[0];else total=v*(mult-1);
      }
      for(unsigned bits=must;bits;bits=(bits-1)&must){
        IDs child=ids;
        for(unsigned t=bits;t;t&=t-1){auto b=std::countr_zero(t);child[b]=next[b];}
        auto v=visit(rows,child);
        if(m>1)total+=v*weight[std::popcount(bits)];else total+=v*mult;
      }
    }
    total*=factor;
    if(memo.size()<200000)memo.emplace(key,total);
    return total;
  }
public:
  explicit Search(const Clock& timer):work{timer,3000000000ULL}{}
  mpz_class dual(unsigned rows){
    const unsigned size=1u<<rows;
    std::vector<std::vector<U>> tables;
    std::vector<int> ids(size);
    for(auto& [product,t]:distinct){
      auto& v=tables.emplace_back(size);
      for(unsigned bits=0;bits<size;++bits){
        work.pay(2);
        if(bits)ids[bits]=t.add(ids[bits&(bits-1)],std::countr_zero(bits));
        v[bits]=t.count(ids[bits]);
      }
      // v[S] is the number of assignments when just the selectors S
      // are active. Sum over every submask permitted in this component.
      for(unsigned bit=1;bit<size;bit<<=1){
        work.timer.check();
        for(unsigned base=0;base<size;base+=2*bit)
          for(unsigned j=base;j<base+bit;++j){
            need(v[j+bit]<=~U(0)-v[j],"domain transform overflow");
            v[j+bit]+=v[j];
          }
      }
    }
    mpz_class answer=0,term;
    for(unsigned bits=0;bits<size;++bits){
      work.pay(16);
      term=1;
      unsigned at=0;
      for(unsigned b=0;b<n;++b){
        at+=b && blocks[b]!=blocks[b-1];
        if constexpr(sizeof(unsigned long)>=sizeof(U))term*=static_cast<unsigned long>(tables[at][bits]);
        else term*=as_mpz(tables[at][bits]);
      }
      if((rows-std::popcount(bits))&1)answer-=term;else answer+=term;
    }
    return answer;
  }
  mpz_class run(const Layout& layout,std::string *method=nullptr) {
    need(layout.rows<=128,"domain rows");
    std::map<Product,unsigned> types;
    mpz_class independent=1;
    U remaining=10000000;
    for(auto &[_,p]:layout.parts){
      if(p.rows.empty())independent*=as_mpz(enumerate(p,work.timer,remaining)[0]);
      else {need(++n<=max_blocks,"domain blocks");++types[compile(p,layout.rows,work)];}
    }
    unsigned at=0;
    for(const auto &[product,k]:types){
      auto it=distinct.try_emplace(product,product,work).first;
      if(!it->second.viable())return 0;
      for(unsigned i=0;i<k;++i)blocks[at++]=&it->second;
    }
    if(method)*method="domain-intersections";
    if(layout.rows<=20){
      if(method)*method="domain-transform";
      return dual(layout.rows)*independent;
    }
    if(n>=4){
      Hist h;
      for(auto& [p,t]:distinct){
        auto other=t.histogram();
        if(other.empty())return 0;
        if(h.empty())h=std::move(other);
        else if(h!=other)return visit(ones(layout.rows),{})*independent;
      }
      if(method)*method="domain-closure";
      return Cover(work).run(h,n,layout.rows)*independent;
    }
    return visit(ones(layout.rows),{})*independent;
  }
};
} // namespace Structural::witness::domains
