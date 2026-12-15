/******************************************
Copyright (C) 2026 Authors of GANAK, see AUTHORS file

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
***********************************************/

// A small reduced ordered BDD with a node budget, for the circuit counter.
// Level i is the i-th variable of the order; terminals are nodes 0 and 1.
// When the budget is exceeded every operation returns 0 and over() is set,
// so callers build freely and check once.
#pragma once

#include <gmpxx.h>

#include <algorithm>
#include <cstdint>
#include <vector>

namespace GanakInt::circuit {

class Bdd {
 public:
  using Ref = uint32_t;
  static constexpr Ref False = 0, True = 1;

  Bdd(uint32_t num_levels, size_t max_nodes)
      : levels(num_levels), budget(max_nodes) {
    nodes.push_back({num_levels, 0, 0});
    nodes.push_back({num_levels, 1, 1});
    unique.assign(1 << 16, 0);
    cache.assign(1 << 16, {0, 0, 0, 0});
  }

  bool over() const { return exceeded; }
  size_t size() const { return nodes.size(); }
  uint32_t num_levels() const { return levels; }
  uint32_t level(Ref f) const { return nodes[f].level; }
  Ref lo(Ref f) const { return nodes[f].lo; }
  Ref hi(Ref f) const { return nodes[f].hi; }

  Ref var(uint32_t lev) { return make(lev, False, True); }
  Ref ite(Ref f, Ref g, Ref h) {
    if (exceeded) return False;
    if (f == True) return g;
    if (f == False) return h;
    if (g == h) return g;
    if (g == True && h == False) return f;
    const size_t slot = hash3(f, g, h) & (cache.size() - 1);
    const auto& e = cache[slot];
    if (e.f == f && e.g == g && e.h == h && e.r) return e.r - 1;
    const uint32_t v = std::min({level(f), level(g), level(h)});
    const Ref r1 = ite(cof(f, v, true), cof(g, v, true), cof(h, v, true));
    const Ref r0 = ite(cof(f, v, false), cof(g, v, false), cof(h, v, false));
    const Ref r = make(v, r0, r1);
    if (exceeded) return False;
    cache[slot & (cache.size() - 1)] = {f, g, h, r + 1};
    return r;
  }
  Ref land(Ref f, Ref g) { return ite(f, g, False); }
  Ref lor(Ref f, Ref g) { return ite(f, True, g); }
  Ref lnot(Ref f) { return ite(f, False, True); }
  Ref lxor(Ref f, Ref g) { return ite(f, lnot(g), g); }

  // Number of assignments to all levels that satisfy f.
  mpz_class count(Ref f) {
    std::vector<mpz_class> memo(nodes.size());
    std::vector<char> done(nodes.size(), 0);
    return count_rec(f, memo, done) << level(f);
  }

  // Calls fn(values of all levels) for every satisfying assignment; stops
  // early if fn returns false or after `limit` calls. False if stopped.
  template <typename Fn>
  bool for_each_model(Ref f, Fn&& fn, uint64_t limit) {
    std::vector<int8_t> val(levels, 0);
    uint64_t calls = 0;
    return enum_rec(f, 0, val, fn, calls, limit);
  }

 private:
  struct Node {
    uint32_t level;
    Ref lo, hi;
  };
  struct Entry {
    Ref f, g, h, r;
  };
  uint32_t levels;
  size_t budget;
  bool exceeded = false;
  std::vector<Node> nodes;
  std::vector<Ref> unique;  // open addressing, 0 = empty
  std::vector<Entry> cache;

  static uint64_t hash3(uint64_t a, uint64_t b, uint64_t c) {
    uint64_t h = a * 0x9E3779B97F4A7C15ULL ^ b * 0xC2B2AE3D27D4EB4FULL ^ c * 0x165667B19E3779F9ULL;
    return h ^ (h >> 29);
  }
  Ref cof(Ref f, uint32_t v, bool b) const {
    return level(f) == v ? (b ? hi(f) : lo(f)) : f;
  }
  Ref make(uint32_t v, Ref l, Ref h) {
    if (l == h || exceeded) return exceeded ? False : l;
    size_t mask = unique.size() - 1, i = hash3(v, l, h) & mask;
    while (unique[i]) {
      const Node& n = nodes[unique[i]];
      if (n.level == v && n.lo == l && n.hi == h) return unique[i];
      i = (i + 1) & mask;
    }
    if (nodes.size() >= budget) { exceeded = true; return False; }
    nodes.push_back({v, l, h});
    unique[i] = Ref(nodes.size() - 1);
    if (nodes.size() * 2 > unique.size()) grow();
    return Ref(nodes.size() - 1);
  }
  void grow() {
    unique.assign(unique.size() * 2, 0);
    cache.assign(unique.size(), {0, 0, 0, 0});
    const size_t mask = unique.size() - 1;
    for (Ref r = 2; r < nodes.size(); r++) {
      size_t i = hash3(nodes[r].level, nodes[r].lo, nodes[r].hi) & mask;
      while (unique[i]) i = (i + 1) & mask;
      unique[i] = r;
    }
  }
  const mpz_class& count_rec(Ref f, std::vector<mpz_class>& memo, std::vector<char>& done) {
    if (done[f]) return memo[f];
    done[f] = 1;
    if (f <= True) { memo[f] = f; return memo[f]; }
    mpz_class a = count_rec(lo(f), memo, done), b = count_rec(hi(f), memo, done);
    a <<= level(lo(f)) - level(f) - 1;
    b <<= level(hi(f)) - level(f) - 1;
    memo[f] = a + b;
    return memo[f];
  }
  template <typename Fn>
  bool enum_rec(Ref f, uint32_t lev, std::vector<int8_t>& val, Fn& fn,
                uint64_t& calls, uint64_t limit) {
    if (f == False) return true;
    if (lev == levels) {
      if (++calls > limit) return false;
      return fn(val);
    }
    if (level(f) > lev) {
      for (int8_t b = 0; b < 2; b++) {
        val[lev] = b;
        if (!enum_rec(f, lev + 1, val, fn, calls, limit)) return false;
      }
    } else {
      val[lev] = 0;
      if (!enum_rec(lo(f), lev + 1, val, fn, calls, limit)) return false;
      val[lev] = 1;
      if (!enum_rec(hi(f), lev + 1, val, fn, calls, limit)) return false;
    }
    return true;
  }
};

}  // namespace GanakInt::circuit
