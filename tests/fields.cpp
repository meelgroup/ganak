// SPDX-License-Identifier: MIT

// The laws of arithmetic for the weights of every --mode, on random values, and the same results as GMP.

#include "modes/mparity.hpp"
#include "modes/mpoly.hpp"

#include <cstdlib>
#include <functional>
#include <iostream>
#include <random>
#include <sstream>

using CMSat::Field;
using FF = std::unique_ptr<Field>;

namespace {
std::mt19937 rng(1);

int64_t pick(int64_t lo, int64_t hi) { return std::uniform_int_distribution<int64_t>(lo, hi)(rng); }

struct Kind {
  std::string name;
  std::unique_ptr<CMSat::FieldGen> gen;
  std::function<std::string()> random;            // to be parsed
  std::function<std::string(mpz_class)> integer;  // how to write one
  bool inverses = true;                           // else only exact divisions
  bool throws = true;                             // on a division by zero
  bool reads_own_output = true;
};

std::string str(const FF& a) {
  std::ostringstream ss;
  ss << *a;
  return ss.str();
}

struct Laws {
  const Kind& k;
  std::vector<FF> used = {};  // the values of this round, for the message
  int failures = 0;

  void check(bool ok, const char* law) {
    if (ok) return;
    if (++failures > 10) return;
    std::cerr << "FAILED: " << k.name << ": " << law << ", with";
    for (const auto& u : used) std::cerr << "  [" << *u << "]";
    std::cerr << "\n";
  }
  FF read(const std::string& s) {
    auto r = k.gen->zero();
    if (!r->parse(s + " 0", 1)) check(false, ("cannot read " + s).c_str());
    return r;
  }
  static FF plus(const FF& a, const FF& b) { auto r = a->dup(); *r += *b; return r; }
  static FF minus(const FF& a, const FF& b) { auto r = a->dup(); *r -= *b; return r; }
  static FF times(const FF& a, const FF& b) { auto r = a->dup(); *r *= *b; return r; }
  static FF over(const FF& a, const FF& b) { auto r = a->dup(); *r /= *b; return r; }
  void same(const FF& a, const FF& b, const char* law) { check(*a == *b && *b == *a, law); }

  void add_sub(const FF& a, const FF& b, const FF& c) {
    const auto zero = k.gen->zero();
    same(plus(a, b), plus(b, a), "a + b = b + a");
    same(plus(plus(a, b), c), plus(a, plus(b, c)), "(a + b) + c = a + (b + c)");
    same(plus(a, zero), a, "a + 0 = a");
    same(minus(a, zero), a, "a - 0 = a");
    same(minus(plus(a, b), b), a, "(a + b) - b = a");
    same(plus(minus(a, b), b), a, "(a - b) + b = a");
    same(minus(a, b), minus(zero, minus(b, a)), "a - b = -(b - a)");
    same(minus(minus(a, b), c), minus(a, plus(b, c)), "(a - b) - c = a - (b + c)");
    check(minus(a, a)->is_zero(), "a - a is zero");
    const auto before = a->dup();
    same(a->add(*b), plus(a, b), "add() is +=");
    same(a, before, "add() leaves its value alone");
  }

  void mul(const FF& a, const FF& b, const FF& c) {
    const auto zero = k.gen->zero(), one = k.gen->one();
    same(times(a, b), times(b, a), "a * b = b * a");
    same(times(times(a, b), c), times(a, times(b, c)), "(a * b) * c = a * (b * c)");
    same(times(a, one), a, "a * 1 = a");
    check(times(a, zero)->is_zero(), "a * 0 is zero");
    same(times(a, plus(b, c)), plus(times(a, b), times(a, c)), "a * (b + c) = a * b + a * c");
    same(times(a, minus(b, c)), minus(times(a, b), times(a, c)), "a * (b - c) = a * b - a * c");
    check(times(a, b)->is_zero() == (a->is_zero() || b->is_zero()), "a * b is zero only if a or b is");
  }

  void div(const FF& a, const FF& b, const FF& c) {
    const auto one = k.gen->one();
    same(over(a, one), a, "a / 1 = a");
    if (!b->is_zero()) {
      same(over(times(a, b), b), a, "(a * b) / b = a");
      check(over(b, b)->is_one(), "b / b is one");
      check(over(k.gen->zero(), b)->is_zero(), "0 / b is zero");
    }
    if (!b->is_zero() && !c->is_zero()) {
      const auto bc = times(b, c);
      same(over(over(times(a, bc), b), c), a, "((a * b * c) / b) / c = a");
      same(over(plus(times(a, b), times(c, b)), b), plus(a, c), "(a * b + c * b) / b = a + c");
    }
    if (k.inverses && !b->is_zero()) {
      same(times(over(a, b), b), a, "(a / b) * b = a");
      same(times(over(one, b), a), over(a, b), "(1 / b) * a = a / b");
      if (!c->is_zero()) same(over(over(a, b), c), over(a, times(b, c)), "(a / b) / c = a / (b * c)");
    }
    if (k.throws) {
      bool thrown = false;
      try { over(a, k.gen->zero()); } catch (const std::runtime_error&) { thrown = true; }
      check(thrown, "a / 0 throws");
    }
  }

  // the same object on both sides
  void with_itself(const FF& a) {
    auto r = a->dup();
    *r += *r;
    same(r, plus(a, a), "a += a");
    r = a->dup();
    *r -= *r;
    check(r->is_zero(), "a -= a");
    r = a->dup();
    *r *= *r;
    same(r, times(a, a), "a *= a");
    if (!a->is_zero()) {
      r = a->dup();
      *r /= *r;
      check(r->is_one(), "a /= a");
    }
    r = a->dup();
    *r = *r;
    same(r, a, "a = a");
  }

  void values(const FF& a, const FF& b) {
    const auto zero = k.gen->zero(), one = k.gen->one();
    check(zero->is_zero() && !zero->is_one() && one->is_one() && !one->is_zero(), "zero() and one()");
    check(a->is_zero() == (*a == *zero) && a->is_one() == (*a == *one), "is_zero() and is_one() agree with ==");
    // one, but not from set_one()
    check(minus(plus(a, one), a)->is_one(), "(a + 1) - a is one");
    auto r = a->dup();
    *r += *one;
    check(!(*r == *a), "a + 1 is not a, and dup() is a copy");
    r->set_zero();
    check(r->is_zero() && *r == *zero, "set_zero()");
    r->set_one();
    check(r->is_one() && *r == *one, "set_one()");
    *r = *b;
    same(r, b, "assignment");
    check(a->bytes_used() > 0, "bytes_used()");
    const auto gen2 = k.gen->dup();
    same(plus(gen2->zero(), a), a, "values of a copied generator");
    const bool ab = k.gen->larger_than(*a, *b), ba = k.gen->larger_than(*b, *a);
    check(!(ab && ba) && !k.gen->larger_than(*a, *a), "larger_than() is an order");
    if (k.reads_own_output) same(read(str(a)), a, "reads what it prints");
  }

  void as_gmp() {
    const mpz_class x = pick(-1000000, 1000000), y = pick(-1000000, 1000000);
    const auto a = read(k.integer(x)), b = read(k.integer(y));
    used.clear();
    used.push_back(a->dup());
    used.push_back(b->dup());
    same(plus(a, b), read(k.integer(x + y)), "+ as in GMP");
    same(minus(a, b), read(k.integer(x - y)), "- as in GMP");
    same(times(a, b), read(k.integer(x * y)), "* as in GMP");
    if (!b->is_zero()) same(over(read(k.integer(x * y)), b), a, "/ as in GMP");
  }

  void run(const int rounds) {
    for (int i = 0; i < rounds; i++) {
      // zero and one often enough
      auto next = [&] { const auto x = pick(0, 11); return x == 0 ? k.gen->zero() : x == 1 ? k.gen->one() : read(k.random()); };
      const auto a = next(), b = next(), c = next();
      used.clear();
      for (const auto* x : {&a, &b, &c}) used.push_back((*x)->dup());
      add_sub(a, b, c);
      mul(a, b, c);
      div(a, b, c);
      with_itself(a);
      values(a, b);
      as_gmp();
    }
  }
};

std::string fraction() { return std::to_string(pick(-50, 50)) + "/" + std::to_string(pick(1, 20)); }
// a float has it exactly, and its products too
std::string dyadic() { return std::to_string(pick(-500, 500)) + "/" + std::to_string(1 << pick(0, 6)); }

std::string complex(const std::string& re, const std::string& im) { return re + (im[0] == '-' ? "" : "+") + im + "i"; }

std::string polynomial(const char* var, const int min_exp) {
  std::string r;
  for (auto terms = pick(1, 4); terms > 0; terms--) {
    const auto coeff = pick(1, 9);
    r += pick(0, 1) ? " + " : " - ";
    r += std::to_string(coeff) + "/" + std::to_string(pick(1, 4));
    for (int v = 0; v < 2; v++)
      if (const auto e = pick(min_exp, 3); e != 0) r += std::string("*") + var + std::to_string(v) + "^" + (e < 0 ? "(" + std::to_string(e) + ")" : std::to_string(e));
  }
  return r;
}

}

int main() {
  const auto plain = [](const mpz_class& x) { return x.get_str(); };
  const auto pair = [](const mpz_class& x) { return x.get_str() + "+0i"; };
  std::vector<Kind> kinds;
  const auto add = [&](const std::string& name, std::unique_ptr<CMSat::FieldGen> gen, std::function<std::string()> random,
                       std::function<std::string(mpz_class)> integer) -> Kind& {
    kinds.push_back({name, std::move(gen), std::move(random), std::move(integer)});
    return kinds.back();
  };
  add("mode 0, integers", std::make_unique<ArjunNS::FGenMpz>(),
      [] { return std::to_string(pick(-1000, 1000)) + (pick(0, 3) ? "" : "000000000000000000000"); }, plain).inverses = false;
  add("mode 1, rationals", std::make_unique<ArjunNS::FGenMpq>(), fraction, plain);
  add("mode 2, complex rationals", std::make_unique<ArjunNS::FGenComplex>(),
      [] { return complex(fraction(), fraction()); }, pair).reads_own_output = false;
  {
    auto& k = add("mode 3, polynomials", std::make_unique<FGenPoly>(2), [] { return polynomial("x", 0); }, plain);
    k.inverses = k.throws = false;
  }
  add("mode 4, parity", std::make_unique<FGenParity>(), [] { return std::to_string(pick(0, 9)); },
      [](const mpz_class& x) { return mpz_class(abs(x)).get_str(); });
  for (const int64_t p : {2LL, 3LL, 13LL, 1000003LL, 2147483647LL})
    add("mode 5, modulo " + std::to_string(p), std::make_unique<FGenPrime>(p),
        [p] { return std::to_string(pick(0, p - 1)); }, plain);
  {
    auto& k = add("mode 6, complex floats", std::make_unique<ArjunNS::FGenMPFComplex>(256),
        [] { return complex(dyadic(), dyadic()); }, pair);
    k.inverses = k.reads_own_output = false;  // rounded
  }
  {
    auto& k = add("mode 7, floats", std::make_unique<ArjunNS::FGenMpfr>(256), dyadic, plain);
    k.inverses = k.reads_own_output = false;
  }
  {
    auto& k = add("mode 13, Laurent polynomials", std::make_unique<LaurentPolyGen>(2), [] { return polynomial("z", -3); }, plain);
    k.inverses = k.throws = false;
  }
  bool ok = true;
  for (const auto& k : kinds) {
    Laws laws{k};
    laws.run(300);
    ok &= laws.failures == 0;
    std::cout << k.name << ": " << (laws.failures == 0 ? "OK" : "FAILED") << "\n";
  }
  return ok ? 0 : 1;
}
