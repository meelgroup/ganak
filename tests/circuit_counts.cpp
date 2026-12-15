// Checks the circuit counter (src/circuit_count.hpp) on random circuits in
// varied CNF encodings, under random signed renamings and clause and literal
// shuffles, against the count the generator knows; and on random CNFs that
// are no circuits, against brute force. Random circuits go to the counting
// methods directly (their constraints on inner signals make them fail the
// recognition); small BDD limits force the cut method. Every count must be
// exact; circuits and recognized word comparisons must be counted.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <optional>
#include <random>
#include <vector>

#include "src/circuit_count.hpp"

using GanakInt::circuit::Clause;
using GanakInt::circuit::CountLimits;
using GanakInt::circuit::Stats;

namespace {

std::mt19937_64 rng(12345);
int rnd(int n) { return int(rng() % uint64_t(n)); }

// A circuit under construction: variables 1..n, inputs first.
struct Gen {
  int n = 0;
  std::vector<Clause> cls;
  // Evaluators of all variables, given the input values.
  std::vector<std::function<bool(const std::vector<bool>&)>> f{nullptr};
  std::vector<int> inputs;
  std::vector<Clause> constraints;  // over any variables

  int input() {
    f.push_back([v = ++n](const std::vector<bool>& val) { return val[v]; });
    inputs.push_back(n);
    return n;
  }
  bool lit(const std::vector<bool>& val, int l) const { return l > 0 ? val[l] : !val[-l]; }
  // A new variable o with o <-> table(ins); clauses of a full truth table
  // encoding, or a minimal one for AND/OR/XOR shaped tables.
  int gate(std::vector<int> ins, uint64_t table) {
    const int o = ++n;
    const int k = int(ins.size());
    f.push_back([this, ins, table](const std::vector<bool>& val) {
      uint64_t r = 0;
      for (int j = 0; j < int(ins.size()); j++) r |= uint64_t(lit(val, ins[j])) << j;
      return bool(table >> r & 1);
    });
    if (rnd(2)) {  // one clause per row: (row differs) | (o == table[row])
      for (uint64_t r = 0; r < (1ULL << k); r++) {
        Clause c;
        for (int j = 0; j < k; j++) c.push_back(r >> j & 1 ? -ins[j] : ins[j]);
        c.push_back(table >> r & 1 ? o : -o);
        cls.push_back(c);
      }
    } else {  // merge rows pairwise where possible (a smaller encoding)
      std::vector<std::pair<uint64_t, uint64_t>> cubes;  // (care mask, value)
      for (uint64_t r = 0; r < (1ULL << k); r++) cubes.push_back({(1ULL << k) - 1, r});
      bool merged = true;
      while (merged) {
        merged = false;
        for (size_t a = 0; a < cubes.size() && !merged; a++)
          for (size_t b = a + 1; b < cubes.size() && !merged; b++) {
            auto [ma, va] = cubes[a];
            auto [mb, vb] = cubes[b];
            uint64_t d = va ^ vb;
            if (ma != mb || __builtin_popcountll(d) != 1) continue;
            bool same = true;
            for (uint64_t r = 0; r < (1ULL << k); r++)
              if (((r & ma) == va || (r & mb) == vb) && bool(table >> r & 1) != bool(table >> va & 1)) same = false;
            if (!same) continue;
            cubes[a] = {ma & ~d, va & ~d};
            cubes.erase(cubes.begin() + long(b));
            merged = true;
          }
      }
      for (auto [m, v] : cubes) {
        Clause c;
        for (int j = 0; j < k; j++)
          if (m >> j & 1) c.push_back(v >> j & 1 ? -ins[j] : ins[j]);
        c.push_back(table >> v & 1 ? o : -o);
        cls.push_back(c);
      }
    }
    return o;
  }
  int any() { return (1 + rnd(n)) * (rnd(2) ? 1 : -1); }
  int random_gate() {
    switch (rnd(5)) {
      case 0: return gate({any(), any()}, 0x8);                // and
      case 1: return gate({any(), any(), any()}, 0xFE);        // or3
      case 2: return gate({any(), any()}, 0x6);                // xor
      case 3: return gate({any(), any(), any()}, 0xE8);        // majority
      default: return gate({any(), any(), any()}, 0xCA);       // mux
    }
  }
  // Ripple sum bits of two words (half/full adders as xor and majority).
  std::vector<int> add(const std::vector<int>& a, const std::vector<int>& b) {
    std::vector<int> s;
    int carry = 0;
    for (size_t i = 0; i < a.size(); i++) {
      if (!carry) {
        s.push_back(gate({a[i], b[i]}, 0x6));
        carry = gate({a[i], b[i]}, 0x8);
      } else {
        int t = gate({a[i], b[i]}, 0x6);
        s.push_back(gate({t, carry}, 0x6));
        carry = gate({a[i], b[i], carry}, 0xE8);
      }
    }
    s.push_back(carry);
    return s;
  }
  // a < b for words given MSB last.
  int less(const std::vector<int>& a, const std::vector<int>& b) {
    int lt = 0;
    for (size_t i = 0; i < a.size(); i++) {
      int bit_lt = gate({a[i], b[i]}, 0x4);  // !a & b
      int eq = gate({a[i], b[i]}, 0x9);
      lt = lt ? gate({bit_lt, eq, lt}, 0xEA) : bit_lt;  // bit_lt | (eq & lt)
    }
    return lt;
  }

  mpz_class truth() const {
    mpz_class total = 0;
    std::vector<bool> val(n + 1);
    for (uint64_t a = 0; a < (1ULL << inputs.size()); a++) {
      for (size_t i = 0; i < inputs.size(); i++) val[inputs[i]] = a >> i & 1;
      for (int v = 1; v <= n; v++)
        if (std::find(inputs.begin(), inputs.end(), v) == inputs.end()) val[v] = f[v](val);
      bool ok = true;
      for (const auto& c : constraints) {
        bool sat = false;
        for (int l : c) sat |= lit(val, l);
        ok &= sat;
      }
      total += ok;
    }
    return total;
  }
  std::vector<Clause> cnf() const {
    std::vector<Clause> all = cls;
    all.insert(all.end(), constraints.begin(), constraints.end());
    return all;
  }
};

// Random signed renaming, clause and literal order, a few duplicates.
std::vector<Clause> scramble(int n, std::vector<Clause> cls) {
  std::vector<int> perm(n + 1);
  for (int v = 0; v <= n; v++) perm[v] = v;
  std::shuffle(perm.begin() + 1, perm.end(), rng);
  for (int v = 1; v <= n; v++) if (rnd(2)) perm[v] = -perm[v];
  for (auto& c : cls) {
    for (int& l : c) l = l > 0 ? perm[l] : -perm[-l];
    std::shuffle(c.begin(), c.end(), rng);
  }
  for (int i = rnd(3); i > 0; i--) cls.push_back(cls[rnd(int(cls.size()))]);
  std::shuffle(cls.begin(), cls.end(), rng);
  return cls;
}

mpz_class brute(int n, const std::vector<Clause>& cls) {
  mpz_class total = 0;
  for (uint64_t a = 0; a < (1ULL << n); a++) {
    bool ok = true;
    for (const auto& c : cls) {
      bool sat = false;
      for (int l : c) sat |= bool(a >> (std::abs(l) - 1) & 1) == (l > 0);
      if (!(ok = sat)) break;
    }
    total += ok;
  }
  return total;
}

int failures = 0;
void report(const char* what, int n, const std::vector<Clause>& cls, const mpz_class& truth,
            const std::optional<mpz_class>& r, const Stats& st) {
  failures++;
  std::printf("FAIL %s: expected %s, got %s (recognized %d: %u gates, %u leaves, %u constraints)\n"
              "p cnf %d %zu\n", what, truth.get_str().c_str(), r ? r->get_str().c_str() : "decline",
              st.recognized, st.gates, st.leaves, st.constraints, n, cls.size());
  for (const auto& c : cls) {
    for (int l : c) std::printf("%d ", l);
    std::printf("0\n");
  }
}

// Through count(), with recognition.
void check(const char* what, int n, const std::vector<Clause>& cls, const mpz_class& truth,
           bool must_count, const CountLimits& lim, Stats& st) {
  auto r = GanakInt::circuit::count(uint32_t(n), cls, st, 0, lim);
  if ((r && *r != truth) || (!r && must_count && st.recognized)) report(what, n, cls, truth, r, st);
}

// The counting methods on the recovered circuit, without recognition.
bool check_engine(const char* what, int n, const std::vector<Clause>& cls, const mpz_class& truth) {
  GanakInt::circuit::Circuit c = GanakInt::circuit::simplify(uint32_t(n), cls);
  Stats st;
  if (c.unsat) {
    if (truth != 0) report(what, n, cls, truth, mpz_class(0), st);
    return true;
  }
  GanakInt::circuit::recover_gates(c);
  GanakInt::circuit::reorient_parities(c);
  GanakInt::circuit::CircuitCounter cc(c, CountLimits{}, 0);
  auto r = cc.count();
  if (!r || *r != truth) report(what, n, cls, truth, r, st);
  return r.has_value();
}

}  // namespace

int main() {
  const CountLimits normal;
  CountLimits tiny;  // the direct BDD fails, so components go through cuts
  tiny.bdd_nodes = 2000;
  CountLimits few = tiny;  // and X models are counted in bulk where possible
  few.enum_models = 128;
  uint32_t counted = 0, recognized = 0, cuts = 0, bulk = 0;

  // Random circuits with random constraints over their signals.
  for (int t = 0; t < 400; t++) {
    Gen g;
    const int k = 3 + rnd(8);
    for (int i = 0; i < k; i++) g.input();
    for (int i = 3 * k + rnd(30); i > 0; i--) g.random_gate();
    for (int i = rnd(5); i > 0; i--) {
      Clause c;
      for (int j = 1 + rnd(3); j > 0; j--) c.push_back(g.any());
      g.constraints.push_back(c);
    }
    if (rnd(3) == 0) {  // a signal computed twice, the copies asserted equal
      const int p = g.any(), q = g.any();
      const int a = g.gate({p, q}, 0x8), b = g.gate({q, p}, 0x8);
      g.constraints.push_back({-a, b});
      g.constraints.push_back({a, -b});
    }
    const mpz_class truth = g.truth();
    for (int rep = 0; rep < 3; rep++) counted += check_engine("circuit", g.n, scramble(g.n, g.cnf()), truth);
  }

  // Two words, each with its own narrow constraints, compared through a
  // ripple adder: x + y < z needs the cut when BDDs are tiny.
  for (int t = 0; t < 150; t++) {
    Gen g;
    const int w = 3 + rnd(3);
    std::vector<int> x, y, z;
    for (int i = 0; i < w; i++) x.push_back(g.input());
    for (int i = 0; i < w; i++) y.push_back(g.input());
    for (int i = 0; i <= w; i++) z.push_back(g.input());
    auto sum = g.add(x, y);
    const int lt = g.less(sum, z);
    g.constraints.push_back({g.gate({x[0], x[w - 1]}, 0xE)});
    if (rnd(2)) {
      g.constraints.push_back({lt});
      g.constraints.push_back({x[0], -y[0], z[1]});
      g.constraints.push_back({g.gate({z[0], z[w]}, 0x6)});
    } else {
      // The x word is the largest block; the other literal is over y and z
      // only, so X models that satisfy it need no enumeration.
      g.constraints.push_back({lt, g.gate({y[1], y[2], z[1], z[2]}, 0xFFFE)});
    }
    const mpz_class truth = g.truth();
    for (int rep = 0; rep < 2; rep++) {
      Stats st;
      check("words", g.n, scramble(g.n, g.cnf()), truth, true, normal, st);
      recognized += st.recognized;
      Stats st2, st3;
      check("words, tiny BDDs", g.n, scramble(g.n, g.cnf()), truth, false, tiny, st2);
      check("words, bulk", g.n, scramble(g.n, g.cnf()), truth, false, few, st3);
      cuts += st2.by_cut + st3.by_cut;
      bulk += st3.bulk;
    }
  }

  // Random CNFs: almost never circuits; any count must be exact.
  for (int t = 0; t < 300; t++) {
    const int n = 4 + rnd(12);
    std::vector<Clause> cls;
    for (int i = rnd(4 * n); i > 0; i--) {
      Clause c;
      for (int j = 1 + rnd(4); j > 0; j--) c.push_back((1 + rnd(n)) * (rnd(2) ? 1 : -1));
      cls.push_back(c);
    }
    Stats st;
    check("random", n, cls, brute(n, cls), false, normal, st);
  }

  // Deeper than the stack: a chain of 100000 alternating AND and OR gates.
  {
    Gen g;
    for (int i = 0; i < 8; i++) g.input();
    int s = 1;
    for (int i = 1; i <= 100000; i++) s = g.gate({s, 1 + i % 8}, i % 2 ? 0xE : 0x8);
    g.constraints.push_back({s, -3});
    const auto cls = scramble(g.n, g.cnf());
    Stats st;
    check("deep chain", g.n, cls, g.truth(), true, normal, st);
    if (!st.recognized) report("deep chain not recognized", g.n, {}, g.truth(), std::nullopt, st);
  }

  // Two clauses of 200000 literals: declines in linear time.
  {
    const int n = 200000;
    std::vector<Clause> cls(2);
    for (int v = 1; v <= n; v++) cls[0].push_back(v), cls[1].push_back(-v);
    mpz_class truth = 1;
    truth <<= n;
    Stats st;
    check("long clauses", n, cls, truth - 2, false, normal, st);
  }

  std::printf("circuit counts: %d failures, %u circuits counted, %u word comparisons recognized, "
              "%u components by cut, %u in bulk\n", failures, counted, recognized, cuts, bulk);
  if (counted < 1000 || recognized < 200 || cuts < 100 || bulk < 20) {
    std::printf("FAIL: too little coverage\n");
    return 1;
  }
  return failures ? 1 : 0;
}
