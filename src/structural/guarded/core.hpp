// SPDX-License-Identifier: MIT
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <limits>
#include <vector>
#include <gmpxx.h>

// Bounded exact counter for labeled copies of a common support histogram.
// GCC or Clang on a platform supporting 128-bit unsigned arithmetic.
namespace Structural::witness {
using Mask = __uint128_t;
using U = uint64_t;
using I = uint32_t;
using Hist = std::map<Mask, U>;
struct Unsupported : std::runtime_error { using std::runtime_error::runtime_error; };
inline void need(bool ok,const char* why) { if (!ok) throw Unsupported(why); }
inline unsigned pc(Mask x) {return std::popcount(U(x))+std::popcount(U(x>>64));}
inline unsigned first(Mask x){return U(x)?std::countr_zero(U(x)):64+std::countr_zero(U(x>>64));}
inline Mask ones(unsigned r) {return r==128?~Mask(0):(Mask(1)<<r)-1;}
inline mpz_class as_mpz(Mask x) {
  mpz_class r;
  uint64_t w[2]{U(x),U(x>>64)};
  mpz_import(r.get_mpz_t(),2,-1,sizeof(U),0,0,w);
  return r;
}
struct Clock {
  std::chrono::steady_clock::time_point deadline;
  void check() const { need(std::chrono::steady_clock::now()<deadline,"wall budget"); }
  // One table can contain millions of entries. Avoid initializing all
  // of them after the caller has exhausted the shared time allowance.
  template<class T> void grow(std::vector<T>& values,size_t target) const {
    check();
    values.reserve(target);
    while(values.size()<target){
      values.resize(std::min(target,values.size()+16384));
      check();
    }
  }
};
struct Input {
  unsigned k,r;
  Hist h;
};
inline U choose(unsigned n,unsigned j){
  if(n<j) return 0;
  U ans=1;for(unsigned i=1;i<=j;i++)ans=ans*(n+1-i)/i;
  return ans;
}
}
