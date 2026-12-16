// SPDX-License-Identifier: MIT
#pragma once
#include "generic.hpp"
#include "lanes.hpp"

namespace Structural::witness::mixed {
using namespace generic;
using Z=mpz_class;
using Groups=std::vector<Mask>;
using I64=int64_t;

inline Groups compress_rows(const std::map<Mask,unsigned>& support,unsigned r,const Clock& timer){
  Groups groups{ones(r)};
  size_t visits=0;
  for(auto [s,_]:support){
    if(groups.size()==r)break;
    if(!(visits++&1023))timer.check();
    const auto n=groups.size();
    for(unsigned j=0;j<n;j++)if((groups[j]&s) && (groups[j]&~s)){
      groups.push_back(groups[j]&s);
      groups[j]&=~s;
    }
  }
  return groups;
}
struct Plan {Mask left,right;U estimates;};
inline Plan plan(const Groups& groups,const std::map<Mask,unsigned>& support,unsigned rows,unsigned types,unsigned D,const Clock& timer,U work_cap){
  const Mask all=ones(rows);
  std::set<Mask> sets{all};
  std::vector<Mask> compatible;
  size_t visits=0;
  for(auto g:groups){
    timer.check();
    Mask other=all^g;
    for(auto [s,_]:support){
      if(!(visits++&4095))timer.check();
      if(s&g)other&=~s;
    }
    compatible.push_back(other);
    Groups before(sets.begin(),sets.end());
    for(auto l:before)sets.insert(l&other);
    need(sets.size()<=32768,"separator candidate budget");
  }
  Plan best{0,0,~U(0)};
  for(auto l:sets){
    timer.check();
    Mask r=all;
    for(unsigned i=0;i<groups.size();i++)if(l&groups[i]) r&=compatible[i];
    U a=1,b=1,z=1;
    for(auto g:groups){
      auto &target=g&l?a:g&r?b:z;
      target*=1+pc(g);
    }
    if(a*types>(1u<<20) || b*types>(1u<<20) || z>(1u<<25))continue;
    const U work=(a+b)*z*D+z*support.size()*types;
    if(work<best.estimates)best={l,r,work};
  }
  need(best.estimates<=work_cap,"mixed-moment work cap");
  return best;
}
struct State {Mask allowed;I64 sign;};
inline std::vector<State> states(const Groups &g,const Clock& timer){
  std::vector<State> out{{0,1}};
  for(auto s:g){
    unsigned n=pc(s);
    std::vector<State> next;
    next.reserve(out.size()*(n+1));
    Mask t=s;
    for(unsigned j=0;j<=n;++j){
      I64 w=I64(choose(n,j))*(((n-j)&1)?-1:1);
      for(auto [m,v]:out){
        if(!(next.size()&16383))timer.check();
        next.push_back({m|(s^t),v*w});
      }
      if(t)t&=t-1;
    }
    out.swap(next);
  }
  return out;
}
// Exact short accumulator. A caller has already checked that the sum of
// absolute contributions fits in L limbs. Every product and partial sum
// is nonnegative, so discarding the proven-zero last carry is harmless.
template<unsigned L>
struct Small {
  std::array<U,L> w{};
  inline void muladd(U x,Small &sum) {
    U c=0;
    for(unsigned j=0;j<L;j++){
      Mask p=Mask(w[j])*x+c;
      w[j]=U(p);
      c=U(p>>64);
    }
    U a=0;
    for(unsigned j=0;j<L;j++){
      Mask t=Mask(sum.w[j])+w[j]+a;
      sum.w[j]=U(t);a=U(t>>64);
    }
  }
  Z as_integer() const {
    Z z;mpz_import(z.get_mpz_t(),L,-1,sizeof(U),0,0,w.data());return z;
  }
};
struct Side {
  struct Term {Mask mask;U weight;I pos;};
  Groups g;
  std::vector<State> choice;
  std::vector<std::vector<Term>> terms;
  std::vector<std::vector<U>> values;
  std::vector<unsigned> copies;
  unsigned r=0,D=1,limbs=0;
  std::vector<I64> signs;
  bool required=false;
  Mask separator=0;
  Side(Groups groups,const std::vector<unsigned>&k,const Clock& timer)
    :g(std::move(groups)),choice(states(g,timer)),terms(k.size()),values(k.size()),copies(k){
    for(auto &v:values)timer.grow(v,choice.size());
    for(auto q:k)D*=q+1;
    for(auto m:g)r+=pc(m);
  }
  void add(I t,Mask mask,U h){
    I pos=0,stride=1;
    for(auto m:g){
      if(mask&m)pos+=stride;
      stride*=pc(m)+1;
    }
    terms[t].push_back({mask,h,pos});
  }
  void bounds(){
    if(copies.size()!=1)return;
    U bound=0;
    for(auto t:terms[0])bound+=t.weight<<(required?0:pc(t.mask));
#ifdef GANAK_MOMENT_IFMA
    if(bound<(U(1)<<29) && r<=11 && copies[0]<=lanes::degree &&
       choice.size()%8==0 && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512ifma")){
      for(const auto& item:choice)signs.push_back(item.sign);
    }
#endif
    Z max=split::power(std::max<U>(bound,1),copies[0])<<r;
    limbs=(mpz_sizeinbase(max.get_mpz_t(),2)+63)/64;
  }
  template<unsigned L> void powers(std::vector<Z> &ans,const Clock& timer){
    std::array<Small<L>,33> positive{},negative{};
    const unsigned k=copies[0];
    auto &v=values[0];
    for(size_t j=0;j<choice.size();++j){
      if(j && !(j&4095))timer.check();
      auto s=choice[j].sign;
      auto &dest=s<0?negative:positive;
      Small<L> p;
      p.w[0]=s<0?U(-s):U(s);
      for(unsigned d=1;d<=k;d++)p.muladd(v[j],dest[d]);
    }
    ans[0]=choice.size()==1?1:0;
    for(unsigned d=1;d<=k;d++)ans[d]=positive[d].as_integer()-negative[d].as_integer();
  }
  bool accelerate(std::vector<Z> &ans,const Clock&)const{
#ifdef GANAK_MOMENT_IFMA
    if(!signs.empty()){
      lanes::sum(values[0].data(),signs.data(),signs.size(),copies[0],ans);
      return true;
    }
#else
    (void)ans;
#endif
    return false;
  }
  void compute(Mask z,std::vector<Z> &ans,const Clock& timer){
    for(unsigned t=0;t<copies.size();++t){
      auto &v=values[t];
      std::fill(v.begin(),v.end(),0);
      if(required){
        for(auto term:terms[t])if(!(term.mask&separator&~z))v[term.pos]+=term.weight;
      }else{
        for(auto term:terms[t])v[term.pos]+=term.weight<<pc(z&term.mask);
      }
      unsigned stride=1;
      for(auto group:g){
        if(v.size()>=65536)timer.check();
        unsigned n=pc(group);
        const unsigned block=(n+1)*stride;
        for(unsigned base=0;base<v.size();base+=block){
          for(unsigned j=base;j<base+stride;++j){
            U a=v[j],b=v[j+stride];
            if(required){
              // A fixed satisfaction mask contributes once only when
              // every touched row is permitted.
              for(unsigned q=0;q<n;q++)v[j+q*stride]=a;
              v[j+n*stride]=a+b;
            }else{
              v[j]=a+b;v[j+stride]=a+2*b;
              for(unsigned q=2;q<=n;q++)v[j+q*stride]=a+(b<<q);
            }
          }
        }
        stride=block;
      }
    }
    if(accelerate(ans,timer))return;
    switch(limbs){
      case 1:return powers<1>(ans,timer);
      case 2:return powers<2>(ans,timer);
      case 3:return powers<3>(ans,timer);
      case 4:return powers<4>(ans,timer);
      case 5:return powers<5>(ans,timer);
      case 6:return powers<6>(ans,timer);
      default:break;
    }
    // Mixed-radix joint moments. GMP is used for heterogeneous systems
    // and high-degree homogeneous systems outside the fixed-limb bound.
    std::fill(ans.begin(),ans.end(),0);
    std::vector<Z> a(D);
    for(unsigned j=0;j<choice.size();j++){
      if (!(j%256)) timer.check();
      I64 w=choice[j].sign;
      a[0]=as_mpz(U(w<0?-w:w));if(w<0)a[0]=-a[0];
      unsigned stride=1;
      for(unsigned t=0;t<copies.size();t++){
        U f=values[t][j];
        const unsigned end=stride*(copies[t]+1);
        for(unsigned i=stride;i<end;i++){
          if constexpr(sizeof(unsigned long)>=sizeof(U))mpz_mul_ui(a[i].get_mpz_t(),a[i-stride].get_mpz_t(),static_cast<unsigned long>(f));
          else a[i]=a[i-stride]*as_mpz(f);
        }
        stride=end;
      }
      for(unsigned d=0;d<D;d++)ans[d]+=a[d];
    }
  }
};
inline Z solve(const System &sys,const Clock &timer,bool required=false,U work_cap=36000000000ULL){
  timer.check();
  if(sys.independent==0)return 0;
  size_t visits=0;
  need(sys.rows && sys.rows<=60 && !sys.types.empty(),"moment row limit");
  std::map<Mask,unsigned> support;
  Mask seen=0;
  std::vector<unsigned> copies;
  unsigned D=1;
  for(auto &[h,k]:sys.types){
    need(k>=1 && k<=32 && D*(k+1)<=4096,"joint degree cap");
    D*=k+1;copies.push_back(k);
    Mask bound=0;
    for(auto [s,n]:h){
      if(!(visits++&4095))timer.check();
      need((s&~ones(sys.rows))==0 && n>0 && n<=U(1)<<32,"bad support");
      seen|=s;++support[s];bound+=Mask(n)<<(required?0:pc(s));
      need(bound<=~U(0),"local moment integer bound");
    }
  }
  if(seen!=ones(sys.rows))return 0;
  auto groups=compress_rows(support,sys.rows,timer);
  auto p=plan(groups,support,sys.rows,sys.types.size(),D,timer,work_cap);
  Groups l,r,z;
  for(auto g:groups){if(g&p.left)l.push_back(g);else if(g&p.right)r.push_back(g);else z.push_back(g);}
  Side a(l,copies,timer),b(r,copies,timer);
  // Split separator assignments into two short independent tables. The
  // Cartesian product recovers each state and its signed multiplicity
  // exactly, including groups of rows with equivalent incidence.
  Groups z0,z1;
  U n0=1,n1=1;
  for(auto g:z){
    if(n0<=n1){z0.push_back(g);n0*=pc(g)+1;}
    else {z1.push_back(g);n1*=pc(g)+1;}
  }
  auto sep0=states(z0,timer),sep1=states(z1,timer);
  a.required=b.required=required;
  a.separator=b.separator=ones(sys.rows)^p.left^p.right;
  unsigned type=0;
  for(auto &[h,k]:sys.types){
    for(auto [s,n]:h) {
      if(!(visits++&4095))timer.check();
      need(!(s&p.left) || !(s&p.right),"crossing support");
      (s&p.right?b:a).add(type,s,n);
    }
    ++type;
  }
  a.bounds();b.bounds();
  std::vector<Z> coeff{1};
  for(auto k:copies){
    unsigned stride=coeff.size();coeff.resize(stride*(k+1));
    for(unsigned j=1;j<=k;j++)for(unsigned i=0;i<stride;i++)coeff[j*stride+i]=coeff[i]*as_mpz(choose(k,j));
  }
  std::vector<Z> left(D),right(D);
  Z total=0,subtotal=0,prod=0;
  for(auto [lmask,lweight]:sep0)for(auto [rmask,rweight]:sep1){
    const auto m=lmask|rmask;
    const auto w=lweight*rweight;
    timer.check();
    a.compute(m,left,timer);b.compute(m,right,timer);
    subtotal=0;
    for(unsigned d=0;d<D;d++){
      prod=left[d]*right[D-1-d];
      mpz_addmul(subtotal.get_mpz_t(),prod.get_mpz_t(),coeff[d].get_mpz_t());
    }
    subtotal*=as_mpz(U(w<0?-w:w));
    if(w<0)total-=subtotal;else total+=subtotal;
  }
  timer.check();
  return total*sys.independent;
}
}
