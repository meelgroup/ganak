// SPDX-License-Identifier: MIT
#pragma once
#include "core.hpp"
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)) && !defined(GANAK_NO_IFMA)
#include <immintrin.h>
#define GANAK_MOMENT_IFMA 1
namespace Structural::witness::mixed::lanes {
// Signed moments for at most 2^11 choices. Each unsigned digit is
// <2^52, so the final signed sum per position fits in int64_t.
// Use radix 2^51. Multiplying by 2*x gives both halves via madd52.
// Keeping the shifted low half plus the previous high half requires
// no carry chain: (2^51-1)+(2^29-1) is still below 2^52.
constexpr unsigned degree=12;
constexpr unsigned length(unsigned d){return (11+29*d+50)/51;}
struct Totals {__m512i col[degree+1][length(degree)];};
#define GANAK_IFMA_FN __attribute__((target("avx512f,avx512ifma")))
template<unsigned d>
GANAK_IFMA_FN inline void accumulate(__m512i x,__m512i* p,__mmask8 minus,Totals& s,unsigned k){
  auto zero=_mm512_setzero_si512();
  for(unsigned j=length(d);j--;){
    auto lo=j<length(d-1)?_mm512_madd52lo_epu64(zero,p[j],x):zero;
    auto digit=_mm512_maskz_srli_epi64(255,lo,1);
    if(j)digit=_mm512_madd52hi_epu64(digit,p[j-1],x);
    p[j]=digit;
    auto term=_mm512_mask_sub_epi64(digit,minus,zero,digit);
    s.col[d][j]=_mm512_add_epi64(s.col[d][j],term);
  }
  if constexpr(d<degree)if(k>d)accumulate<d+1>(x,p,minus,s,k);
}
GANAK_IFMA_FN inline void sum(const U* values,const int64_t* signs,unsigned n,unsigned k,
                              std::vector<mpz_class>& ans){
  Totals s{};
  for(unsigned at=0;at<n;at+=8){
    auto v=_mm512_loadu_si512(values+at),w=_mm512_loadu_si512(signs+at);
    auto minus=_mm512_cmpgt_epi64_mask(_mm512_setzero_si512(),w);
    __m512i p[length(degree)];
    p[0]=_mm512_maskz_abs_epi64(255,w);
    accumulate<1>(_mm512_add_epi64(v,v),p,minus,s,k);
  }
  ans[0]=0;
  for(unsigned d=1;d<=k;++d){
    U a[length(degree)];
    int64_t carry=0;
    for(unsigned j=0;j<length(d);++j){
      int64_t lanes[8];_mm512_storeu_si512(lanes,s.col[d][j]);
      for(auto x:lanes)carry+=x;
      a[j]=U(carry)&((U(1)<<51)-1);
      carry>>=51;
    }
    // A signed moment counts covers of the side, hence nonnegative.
    need(!carry,"moment carry");
    mpz_import(ans[d].get_mpz_t(),length(d),-1,sizeof(U),0,13,a);
  }
}
#undef GANAK_IFMA_FN
}
#endif
