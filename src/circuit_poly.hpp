/******************************************
Copyright (C) 2026 Ganak contributors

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

// Polynomials over GF(2) (algebraic normal form) of circuit signals, in
// terms of the leaves. The polynomial of a signal does not depend on how its
// gates were encoded as clauses, only on the function they compute.

#pragma once

#include <algorithm>
#include <cstdint>
#include <optional>
#include <vector>

#include "circuit_recover.hpp"

namespace GanakInt::circuit {

using Mono = std::vector<uint32_t>;  // sorted leaf indices; empty = 1
using Poly = std::vector<Mono>;      // sorted, distinct monomials, XORed

inline Poly poly_one() { return {Mono{}}; }

// Sorts and cancels monomials that occur an even number of times.
inline Poly poly_normalize(Poly p) {
  std::sort(p.begin(), p.end());
  Poly r;
  for (size_t i = 0; i < p.size();) {
    size_t j = i;
    while (j < p.size() && p[j] == p[i]) j++;
    if ((j - i) & 1) r.push_back(std::move(p[i]));
    i = j;
  }
  return r;
}

inline Poly poly_add(const Poly& a, const Poly& b) {
  Poly r;
  r.reserve(a.size() + b.size());
  size_t i = 0, j = 0;
  while (i < a.size() || j < b.size()) {
    if (j == b.size() || (i < a.size() && a[i] < b[j])) r.push_back(a[i++]);
    else if (i == a.size() || b[j] < a[i]) r.push_back(b[j++]);
    else { i++; j++; }
  }
  return r;
}

inline uint32_t poly_degree(const Poly& p) {
  size_t d = 0;
  for (const auto& m : p) d = std::max(d, m.size());
  return uint32_t(d);
}

// Polynomials of signals, computed on demand and memoized; a signal whose
// polynomial has more than max_terms monomials, or that needs more than
// max_work monomial products in total, has none.
class PolyMap {
 public:
  PolyMap(const Circuit& circ, const std::vector<int>& leaf_index, size_t max_terms,
          uint64_t max_work)
      : c(circ), leaf_id(leaf_index), terms(max_terms), work_left(max_work),
        poly(circ.n + 1), state(circ.n + 1, 0) {}

  // The polynomial of variable v, or nullptr.
  const Poly* get(int v) {
    if (state[v] == 0) compute(v);
    return state[v] == 1 ? &poly[v] : nullptr;
  }

 private:
  const Circuit& c;
  const std::vector<int>& leaf_id;
  size_t terms;
  uint64_t work_left;
  std::vector<Poly> poly;
  std::vector<int8_t> state;  // 0 not computed, 1 done, -1 too large

  std::optional<Poly> mul(const Poly& a, const Poly& b) {
    const uint64_t w = uint64_t(a.size()) * b.size();
    if (w > work_left) return std::nullopt;
    work_left -= w;
    Poly r;
    r.reserve(size_t(w));
    for (const auto& x : a)
      for (const auto& y : b) {
        Mono m;
        std::set_union(x.begin(), x.end(), y.begin(), y.end(), std::back_inserter(m));
        r.push_back(std::move(m));
      }
    r = poly_normalize(std::move(r));
    if (r.size() > terms) return std::nullopt;
    return r;
  }

  std::optional<Poly> lit(int l) {
    const Poly& p = poly[var_of(l)];
    return l > 0 ? p : poly_add(p, poly_one());
  }

  std::optional<Poly> gate_poly(const Gate& g) {
    if (g.is_and) {
      Poly r = poly_one();
      for (int l : g.lits) {
        auto x = lit(l);
        auto m = mul(r, *x);
        if (!m) return std::nullopt;
        r = std::move(*m);
      }
      return r;
    }
    // Moebius transform of the truth table: the coefficient of each product
    // of inputs.
    const uint32_t k = uint32_t(g.in.size());
    std::vector<uint8_t> coef(size_t(1) << k);
    for (uint64_t r = 0; r < coef.size(); r++) coef[r] = table_bit(g.table, r);
    for (uint32_t j = 0; j < k; j++)
      for (uint64_t r = 0; r < coef.size(); r++)
        if (r >> j & 1) coef[r] ^= coef[r ^ (uint64_t(1) << j)];
    Poly sum;
    std::vector<Poly> prod(coef.size());  // product of the inputs in each subset
    prod[0] = poly_one();
    for (uint64_t r = 0; r < coef.size(); r++) {
      if (r) {
        const uint32_t low = uint32_t(__builtin_ctzll(r));
        // Only products below a needed one are built.
        bool needed = false;
        for (uint64_t s = r; s < coef.size() && !needed; s = (s + 1) | r) needed = coef[s];
        if (!needed) continue;
        auto m = mul(prod[r & (r - 1)], poly[g.in[low]]);
        if (!m) return std::nullopt;
        prod[r] = std::move(*m);
      }
      if (coef[r]) sum = poly_add(sum, prod[r]);
    }
    if (sum.size() > terms) return std::nullopt;
    return sum;
  }

  // Gates are topologically ordered, so the cone of v is evaluated in gate
  // order.
  void compute(int v) {
    std::vector<int> cone, st{v};
    while (!st.empty()) {
      const int u = st.back();
      st.pop_back();
      if (state[u] != 0) continue;
      if (c.gate_of[u] < 0) {
        poly[u] = {Mono{uint32_t(leaf_id[u])}};
        state[u] = 1;
        continue;
      }
      state[u] = 2;  // queued
      cone.push_back(c.gate_of[u]);
      for (int x : c.gates[c.gate_of[u]].inputs()) st.push_back(x);
    }
    std::sort(cone.begin(), cone.end());
    for (int gi : cone) {
      const Gate& g = c.gates[gi];
      bool ok = true;
      for (int x : g.inputs()) ok &= state[x] == 1;
      std::optional<Poly> p;
      if (ok) p = gate_poly(g);
      if (p) { poly[g.out] = std::move(*p); state[g.out] = 1; }
      else state[g.out] = -1;
    }
  }
};

}  // namespace GanakInt::circuit
