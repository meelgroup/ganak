/******************************************
Copyright (C) 2023 Authors of GANAK, see AUTHORS file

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

#pragma once
#include <arjun/arjun.h>
#include <gmpxx.h>
#include <memory>
#include <set>
#include <vector>

// Exact rational and complex weights are often decimals with long
// denominators, e.g. 0.70710678118654757..., and every sum and product of the
// count then reduces a fraction with gcds. Every model takes exactly one of the
// two weights of a variable, so both can be multiplied by a rational s_v > 0
// that makes them integers without a common factor: each model weight, and
// with it the count, grows by the product of all s_v, which is divided out
// once at the end.
namespace GanakInt {

inline mpz_class product(const std::vector<mpz_class>& f, size_t from, size_t to) {
  if (to - from == 0) return 1;
  if (to - from == 1) return f[from];
  const size_t mid = from + (to - from) / 2;
  return product(f, from, mid) * product(f, mid, to);
}

// Scales the rational or complex rational weights of `cnf`, as it is handed to
// the counter, in place. Returns the factor that the count of the scaled CNF
// must be multiplied by, or nullptr if no weight changed.
inline std::unique_ptr<CMSat::Field> scale_weights_to_integers(ArjunNS::SimplifiedCNF& cnf) {
  using ArjunNS::FComplex;
  using ArjunNS::FMpq;
  std::vector<mpz_class> nums, dens;
  bool complex = false;
  // Only variables the counter takes a weight of in every model, as in
  // setup_ganak(). Leaving a variable unscaled is always valid.
  const auto& counted = cnf.get_opt_sampl_vars_set() ? cnf.get_opt_sampl_vars() : cnf.get_sampl_vars();
  const std::set<uint32_t> counted_set(counted.begin(), counted.end());
  std::vector<uint32_t> vars;
  for (const auto& [var, w] : cnf.get_weights())
    if (counted_set.count(var)) vars.push_back(var);
  // get_weights() is read-only, the new values go in through set_lit_weight()
  for (const uint32_t var : vars) {
    const auto& w = cnf.get_weights().at(var);
    std::vector<mpq_class> parts;
    for (const CMSat::Field* side : {w.pos.get(), w.neg.get()}) {
      if (const auto* q = dynamic_cast<const FMpq*>(side)) parts.push_back(q->val);
      else if (const auto* c = dynamic_cast<const FComplex*>(side)) {
        parts.push_back(c->real);
        parts.push_back(c->imag);
        complex = true;
      } else return nullptr;
    }
    // Probabilities p and 1-p are left alone: a variable that drops out of the
    // formula contributes their sum, which is 1 only as long as they are not scaled.
    if (!complex && parts[0] + parts[1] == 1) continue;
    if (complex && parts[0] + parts[2] == 1 && parts[1] + parts[3] == 0) continue;

    mpz_class den = 1, num = 0;
    for (const auto& p : parts) mpz_lcm(den.get_mpz_t(), den.get_mpz_t(), p.get_den_mpz_t());
    for (const auto& p : parts) {
      const mpz_class scaled = p.get_num() * (den / p.get_den());
      mpz_gcd(num.get_mpz_t(), num.get_mpz_t(), scaled.get_mpz_t());
    }
    if (num == 0 || (num == 1 && den == 1)) continue;
    const mpq_class s(den, num); // coprime: num divides numerators over den
    for (auto& p : parts) p *= s;
    if (complex) {
      cnf.set_lit_weight(CMSat::Lit(var, false), FComplex(parts[0], parts[1]));
      cnf.set_lit_weight(CMSat::Lit(var, true), FComplex(parts[2], parts[3]));
    } else {
      cnf.set_lit_weight(CMSat::Lit(var, false), FMpq(parts[0]));
      cnf.set_lit_weight(CMSat::Lit(var, true), FMpq(parts[1]));
    }
    nums.push_back(num);
    dens.push_back(den);
  }
  if (nums.empty()) return nullptr;
  mpq_class back(product(nums, 0, nums.size()), product(dens, 0, dens.size()));
  back.canonicalize();
  if (complex) return std::make_unique<FComplex>(back, mpq_class(0));
  return std::make_unique<FMpq>(back);
}

}
