// SPDX-License-Identifier: MIT
#pragma once
#include "core.hpp"
#include <tuple>
#include <type_traits>
// Variable elimination by separating supports incident on a pivot row.
// The outside traversal and local sums use bit-sliced binary counters.
// Keep integer bounds explicit. Every rejected plan returns no result.
namespace Structural::witness::split {
using U128=__uint128_t;
inline U compress(Mask s, Mask domain) {
  U out=0;
  unsigned j=0;
  while(domain){
    if(s&(domain&-domain))out|=U(1)<<j;
    ++j;
    domain&=domain-1;
  }
  return out;
}
template<typename T> struct Profile {
  T a=0,b=0,c=0;
  Profile plus(T s)const{
    return {a^s,b^(a&s),c^(a&b&s)};
  }
  Profile plus(Profile t)const{
    T x=a&t.a;
    return {a^t.a,b^t.b^x,c^t.c^((b&t.b)|(x&(b^t.b)))};
  }
  T covered()const{return a|b|c;}
  template<unsigned K>
  I exponent_key()const{
    I e=0;
    if constexpr(K>=2)e+=std::popcount(b&~a&~c);
    if constexpr(K>=3)e+=I(std::popcount(b&a&~c))<<6;
    if constexpr(K>=4)e+=I(std::popcount(c&~b&~a))<<12;
    if constexpr(K>=5)e+=I(std::popcount(c&~b&a))<<18;
    if constexpr(K>=6)e+=I(std::popcount(c&b&~a))<<24;
    return e;
  }
};
using Bits=Profile<U>;

// For a larger separator retain one more 64-bit limb in the local
// product and the outer accumulated sums. Both have explicit bounds.
struct Triple {
  U a=0,b=0,c=0;
  explicit operator bool()const{return a||b||c;}
  void multiply(U n){
    U128 x=U128(a)*n;
    a=U(x);x=U128(b)*n+(x>>64);
    b=U(x);c=c*n+U(x>>64);
  }
  void add(Triple t){
    U128 x=U128(a)+t.a;
    a=U(x);x=U128(b)+t.b+(x>>64);
    b=U(x);c+=t.c+U(x>>64);
  }
};
struct LargeSum {
  U a=0,b=0,c=0,d=0;
  void add(Triple t,U n){
    U128 x=U128(t.a)*n+a;
    a=U(x);x=U128(t.b)*n+b+(x>>64);
    b=U(x);x=U128(t.c)*n+c+(x>>64);
    c=U(x);d+=U(x>>64);
  }
  mpz_class as_integer()const{
    U w[4]{a,b,c,d};mpz_class z;
    mpz_import(z.get_mpz_t(),4,-1,sizeof(U),0,0,w);
    return z;
  }
};
// Sum of products with three limbs. An input bound checked before visiting
// a branch proves that the accumulator cannot overflow.
struct Sum {
  U lo=0,mi=0,hi=0;
  inline void add(U128 x,U w) {
    U128 temp=U128(U(x))*w+lo;
    lo=U(temp);
    temp=U128(U(x>>64))*w+mi+(temp>>64);
    mi=U(temp);
    hi+=U(temp>>64);
  }
  mpz_class as_integer() const {
    mpz_class z;
    U v[3]{lo,mi,hi};
    mpz_import(z.get_mpz_t(),3,-1,sizeof(U),0,0,v);
    return z;
  }
};
template<bool wide> struct Buckets {
  using SumType=std::conditional_t<wide,LargeSum,Sum>;
  static constexpr unsigned shift=wide?8:6;
  struct Bin {SumType sum; I code=~I(0);};
  std::vector<Bin> table;
  I used=0;
  Clock timer;
  explicit Buckets(Clock c):table(4096),timer(c){}
  inline SumType& get(I key){
    I mask=I(table.size())-1;
    I at=((key*2654435761u)>>(32-std::countr_zero(I(table.size()))));
    while(true){
      Bin& bin=table[at];
      if(bin.code==key) return bin.sum;
      if(bin.code==~I(0)){
        if(2*used>=table.size()){
          need(table.size()<(1u<<(wide?23:21)),"bucket limit");
          std::vector<Bin> old;
          old.swap(table);
          timer.grow(table,2*old.size());
          used=0;
          for(size_t i=0;i<old.size();++i){
            if(!(i&4095))timer.check();
            if(old[i].code!=~I(0))get(old[i].code)=old[i].sum;
          }
          return get(key);
        }
        ++used;bin.code=key;
        return bin.sum;
      }
      at=(at+1)&mask;
    }
  }
  mpz_class finish() const {
    mpz_class ans=0;
    for(size_t i=0;i<table.size();++i){
      if(!(i&4095))timer.check();
      const auto& entry=table[i];
      if(entry.code==~I(0))continue;
      auto t=entry.sum.as_integer();
      I code=entry.code;
      for(unsigned j=2;code;++j,code>>=shift){
        mpz_class p;
        mpz_ui_pow_ui(p.get_mpz_t(),(1ul<<j)-1,code&((1u<<shift)-1));
        t*=p;
      }
      ans+=t;
    }
    return ans;
  }
};
template<typename T> struct Entry {
  T outside;U local;
  U h;
  I projection,capacity;
};
struct Term {Bits profile; U weight;};
inline U factorial(unsigned k) {U f=1;for(unsigned i=2;i<=k;i++)f*=i;return f;}
inline mpz_class power(U a,unsigned k) {
  mpz_class z=as_mpz(a);
  mpz_pow_ui(z.get_mpz_t(),z.get_mpz_t(),k);
  return z;
}
template<bool wide> class Engine {
  using Local=std::conditional_t<wide,Triple,U128>;
  using Outer=std::conditional_t<wide,Mask,U>;
  using Item=Entry<Outer>;
  using Outside=Profile<Outer>;
  std::array<Mask,8> planes{};
  unsigned nplanes=0;
  // A row class of multiplicity m contributes m copies of the exponent.
  unsigned expanded(Mask x)const{
    if constexpr(!wide)return pc(x);
    unsigned n=0;
    for(unsigned j=0;j<nplanes;++j)n+=pc(x&planes[j])<<j;
    return n;
  }
  I key(Outside x)const{
    if constexpr(!wide)return x.template exponent_key<6>();
    else return expanded(x.b&~x.a&~x.c) | (expanded(x.b&x.a&~x.c)<<8) |
         (expanded(x.c&~x.b&~x.a)<<16) | (expanded(x.c&~x.b&x.a)<<24);
  }
  std::array<unsigned,8> chunk{};
  const Clock &timer;
  std::vector<Item> A,B;
  std::vector<Term> terms;
  unsigned k,nw,nv,pivot;
  Outer V;U W,h_a=0,h_b=0,h_max=0;
  unsigned a_bound=0,b_bound=0;
  I radix=0;
  std::array<std::vector<I>,wide?128:64> candidates;
  std::array<std::array<U128,64>,8> powers{};
  std::vector<Local> memo;
  std::vector<I> stamp;
  I epoch=0;
  U ticks=0;

  Buckets<wide> buckets;
  void check(U units=1) {
    if((ticks+=units)>65536){ticks=0;timer.check();}
  }
  void next_epoch(){
    need(++epoch!=0,"cache stamp budget");
  }
  void build(unsigned left, I at, unsigned rep, Bits profile,U weight) {
    if(!left){
      need(terms.size()<(1u<<20),"local expansion");
      terms.push_back({profile,weight});
      check();
      return;
    }
    for(I i=at;i<A.size();++i) {
      auto r=i==at?rep+1:1;
      build(left-1,i,r,profile.plus(A[i].local),(weight/r)*A[i].h);
    }
  }
  Local local(Bits b,I idx) {
    if(stamp[idx]==epoch)return memo[idx];

    stamp[idx]=epoch;
    Local total{};
    size_t visited=0;
    for(const auto &t:terms) {
      if(!(++visited&16383))timer.check();
      auto x=b.plus(t.profile);
      if(x.covered()!=W) continue;
      I code=x.exponent_key<6>();
      if constexpr(wide){
        Triple w{t.weight};
        for(unsigned j=2;code;++j,code>>=6){
          unsigned n=code&63;
          while(n>chunk[j]){w.multiply(U(powers[j][chunk[j]]));n-=chunk[j];}
          if(n)w.multiply(U(powers[j][n]));
        }
        total.add(w);
      }else{
        U128 w=t.weight;
        for(unsigned j=2;code;++j,code>>=6)w*=powers[j][code&63];
        if(k==7)w*=powers[7][std::popcount(x.a&x.b&x.c)];
        total+=w;
      }
    }

    check(terms.size());
    memo[idx]=total;
    return total;
  }
  // After all outside rows are covered, the last three choices have no
  // feasibility test. The packed exponent key is additive per row modulo
  // 2^32. Expand each row's contribution in the three Boolean membership
  // bits. Singleton and pair terms can be tabulated once. Only the cubic
  // difference on the three-way intersection remains in the inner loop.
  void tail(I start,unsigned repeated,Outside out,Bits inner,U weight){
    const I n=I(B.size())-start;
    std::vector<Item> items(B.begin()+start,B.end());
    std::vector<I> freq(radix);
    for(const auto& b:items)++freq[b.projection];
    // Keep the boundary item first for repetitions in the fixed prefix.
    // Remaining supports may be put in any fixed order for this suffix.
    std::sort(items.begin()+1,items.end(),[&](const auto& a,const auto& b){
      return std::tie(freq[a.projection],a.projection,a.outside)<
             std::tie(freq[b.projection],b.projection,b.outside);
    });
    const I base=key(out);
    std::vector<I> one(n),pairs,end(n);
    timer.grow(pairs,size_t(n)*n);
    for(I i=n;i--;){
      one[i]=key(out.plus(items[i].outside))-base;
      end[i]=(i+1<n && items[i].projection==items[i+1].projection)?end[i+1]:i+1;
    }
    for(I i=0;i<n;++i){
      check(n);
      const auto a=out.plus(items[i].outside);
      for(I j=i;j<n;++j)pairs[i*n+j]=key(a.plus(items[j].outside))-base-one[i]-one[j];
    }
    std::array<I,128> cube{};
    for(Outer bits=V;bits;bits&=bits-1){
      Outer bit=bits&-bits;
      auto a=out.plus(bit),b=a.plus(bit),c=b.plus(bit);
      cube[first(bit)]=key(c)-3*key(b)+3*key(a)-base;
    }
    for(I i=0;i<n;++i){
      const I rep_i=i?1:repeated+1;
      const U wi=(weight/rep_i)*items[i].h;
      const Bits ai=inner.plus(items[i].local);
      for(I j=i;j<n;++j){
        check(n-j);
        const I rep_j=i==j?rep_i+1:1;
        const U wj=(wi/rep_j)*items[j].h;
        const Bits aj=ai.plus(items[j].local);
        const I pre=(items[i].projection*radix+items[j].projection)*radix;
        const auto *a=pairs.data()+i*n,*b=pairs.data()+j*n;
        const I fixed=base+one[i]+one[j]+a[j];
        const Outer both=items[i].outside&items[j].outside;
        for(I at=j;at<n;at=end[at]){
          const auto z=local(aj.plus(items[at].local),pre+items[at].projection);
          if(!z)continue;
          for(I t=at;t<end[at];++t){
            I code=fixed+one[t]+a[t]+b[t];
            for(Outer m=both&items[t].outside;m;m&=m-1)code+=cube[first(m)];
            U w=(t==j?wj/(rep_j+1):wj)*items[t].h;
            buckets.get(code).add(z,w);
          }
        }
      }
    }
  }
  template<unsigned R>
  void walk(I start, unsigned repeated, Outside out, Bits inner,U weight,I idx) {
    auto u=V&~out.covered();
    auto need_count=pc(u);
    if constexpr(R==3) {
      next_epoch();idx=0;
      if(!u && B.size()-start>=48 && B.size()-start<=4096)
        return tail(start,repeated,out,inner,weight);
    }
    if constexpr(R==1){
      auto visit=[&](I j,U p){
        auto &s=B[j];
        Local z=local(inner.plus(s.local),idx*radix+s.projection);

        if(!z) return;
        auto y=out.plus(s.outside);
        buckets.get(key(y)).add(z,p*s.h);
      };
      if(u) {
        auto &list=candidates[first(u)];
        check(list.size());
        for(auto j:list){
          if(j<start)continue;
          if(B[j].capacity<need_count)break;
          if(u&~B[j].outside)continue;
          visit(j,j==start?weight/(repeated+1):weight);
        }
      } else {
        check(B.size()-start);
        visit(start,weight/(repeated+1));
        for(I j=start+1;j<B.size();j++)visit(j,weight);
      }
    } else {
      auto hi=I(B.size());
      for(Outer v=u;v;v&=v-1)
        hi=std::min<I>(hi,candidates[first(v)].back()+1);
      check(B.size()-start);
      for(I j=start;j<hi;++j) {
        auto &s=B[j];
        if(R*s.capacity<need_count)break;
        if(pc(u&~s.outside)>(R-1)*s.capacity)continue;
        auto m=(j==start)?repeated+1:1;
        const I code=R>3?0:idx*radix+s.projection;
        walk<R-1>(j,m,out.plus(s.outside),inner.plus(s.local),(weight/m)*s.h,code);
      }
    }
  }
  template<unsigned Bn>
  mpz_class group(){
    if(Bn>=k || nv>Bn*B.front().capacity)return 0;
    const unsigned An=k-Bn;
    const U mult=choose(k,Bn);
    // Prove all local, outer and bucket accumulator widths.
    const mpz_class zmax=power(h_a,An)<<(An*a_bound+Bn*b_bound);
    need(mpz_sizeinbase(zmax.get_mpz_t(),2)<=(wide?192:128),"local integer bound");
    const mpz_class vmax=zmax*power(h_b,Bn);
    need(mpz_sizeinbase(vmax.get_mpz_t(),2)<=(wide?256:192),"bucket integer bound");
    // Every prefix of length d is <= Bn!/d! times h_b^d by
    // the multinomial identity. The maximum over d is bounded
    // by max(h_b,Bn)^Bn, independently of repeated supports.
    const mpz_class pmax=power(std::max<U>(h_b,Bn),Bn);
    need(mpz_sizeinbase(pmax.get_mpz_t(),2)<=64,"outer integer bound");
    const mpz_class tmax=power(std::max<U>(h_a,An),An);
    need(mpz_sizeinbase(tmax.get_mpz_t(),2)<=64,"local term bound");
    terms.clear();
    build(An,0,0,{},factorial(An));
    buckets=Buckets<wide>(timer);
    next_epoch();

    walk<Bn>(0,0,{},{},factorial(Bn),0);
    mpz_class z=buckets.finish()*as_mpz(mult);
    return z;
  }
public:
  explicit Engine(const Clock &c):timer(c),buckets(c){}
  mpz_class run(const Input& data,const std::vector<unsigned>& mult={}) {
    timer.check();
    k=data.k;
    need(k>=2 && k<=(wide?6u:7u) && data.r<=(wide?128u:126u) && data.r>=2 && data.h.size()<=8192,"split dimensions");
    if constexpr(wide){
      need(mult.size()==data.r,"class dimensions");
      unsigned physical=0;
      for(unsigned j=0;j<data.r;++j){
        need(mult[j] && mult[j]<=255 && (physical+=mult[j])<=255,"row multiplicity");
        for(unsigned i=0;i<8;++i)if(mult[j]>>i&1){
          planes[i]|=Mask(1)<<j;
          nplanes=std::max(nplanes,i+1);
        }
      }
    }
    std::array<Mask,128> neighbors{};
    std::array<unsigned,128> degrees{};
    for(auto [s,h]:data.h){
      need((s&~ones(data.r))==0 && h && h<=U(1)<<32,"bad histogram");
      for(Mask t=s;t;t&=t-1){auto r=first(t);neighbors[r]|=s;++degrees[r];}
    }
    auto best=std::tuple{~0u,~0u,~0u};
    for(unsigned i=0;i<data.r;i++){
      if(!degrees[i])return 0;
      auto n=expanded(neighbors[i]);
      if(n<64 && pc(neighbors[i])<data.r && (wide||data.r-n<64))
        best=std::min(best,std::tuple{degrees[i],n,i});
    }
    pivot=std::get<2>(best);
    need(pivot<data.r,"no low-width pivot");
    auto w=neighbors[pivot],v=ones(data.r)^w;
    nw=expanded(w);nv=pc(v);W=U(ones(nw));V=wide?v:ones(nv);
    std::map<U,I> ids;
    for(auto [s,h]:data.h){
      Outer x;U y=0;
      if constexpr(wide){
        x=s&v;
        unsigned at=0;
        for(Mask t=w;t;t&=t-1){
          unsigned n=mult[first(t)];
          if(t&s&-t)y|=U(ones(n))<<at;
          at+=n;
        }
      }else{x=compress(s,v);y=compress(s,w);}
      if((s>>pivot)&1){
        A.push_back({0,y,h,0,0});h_a+=h;
        a_bound=std::max(a_bound,unsigned(std::popcount(y)));
      } else {
        auto [it,_]=ids.try_emplace(y,I(ids.size()));
        B.push_back({x,y,h,it->second,pc(x)});h_b+=h;
        b_bound=std::max(b_bound,unsigned(std::popcount(y)));
        h_max=std::max(h_max,h);
      }
    }
    radix=ids.size();
    std::sort(B.begin(),B.end(),[](auto &a,auto &b){
      if(a.capacity!=b.capacity)return a.capacity>b.capacity;
      if(a.projection!=b.projection)return a.projection<b.projection;
      return a.outside>b.outside;
    });
    for(I i=0;i<B.size();i++)for(Outer s=B[i].outside;s;s&=s-1)
      candidates[first(s)].push_back(i);
    for(Outer t=V;t;t&=t-1)if(candidates[first(t)].empty())return 0;
    U slots=1;
    for(unsigned j=0;j<std::min(k-1,3u);j++)slots*=radix;
    need(slots<=(1u<<24),"projection table memory");
    timer.grow(memo,slots);timer.grow(stamp,slots);
    for(unsigned i=2;i<=k;i++){
      powers[i][0]=1;
      for(unsigned j=1;j<=nw;j++){
        powers[i][j]=powers[i][j-1]*((U(1)<<i)-1);
        if constexpr(wide){
          if(powers[i][j]>~U(0))break;
          chunk[i]=j;
        }
      }
    }
    mpz_class answer=0;
    answer+=group<1>();
    answer+=group<2>();
    answer+=group<3>();
    answer+=group<4>();
    answer+=group<5>();
    if constexpr(!wide)answer+=group<6>();
    timer.check();
    return answer;
  }
};
using Counter=Engine<false>;
using Wide=Engine<true>;
}
