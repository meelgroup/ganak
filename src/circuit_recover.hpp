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

// Recover a Boolean circuit from an ordinary CNF without relying on variable
// numbering, literal polarity, or clause and literal order.
//
// A gate is a set D of clauses and a variable v such that, for every
// assignment of the other variables of D, exactly one value of v satisfies D.
// Then D is equivalent to v <-> f(inputs) and places no constraint on the
// inputs. If the chosen gates are acyclic and use disjoint clauses, every
// assignment of the remaining (leaf) variables extends to exactly one
// assignment of the gate outputs, so the model count of the CNF equals the
// number of leaf assignments that satisfy the remaining clauses (the
// constraints). This holds for any such choice; the heuristics below only
// decide which choice is most useful for the counting methods.
#pragma once

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <optional>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace GanakInt::circuit {

using Clause = std::vector<int>;  // DIMACS literals

inline int var_of(int lit) { return lit < 0 ? -lit : lit; }

// Truth table over up to max_table_inputs inputs: bit r is the output for
// the input row r, where input j is bit j of r.
constexpr int max_table_inputs = 10;
using Table = std::vector<uint64_t>;

inline size_t table_words(int k) { return k <= 6 ? 1 : size_t(1) << (k - 6); }
inline uint64_t table_tail(int k) { return k >= 6 ? ~0ULL : (1ULL << (1u << k)) - 1; }
inline bool table_bit(const Table& t, uint64_t r) { return t[r >> 6] >> (r & 63) & 1; }

// Column j of a k-input truth table as a bitmask over the rows.
inline Table table_column(int k, int j) {
  Table col(table_words(k), 0);
  for (uint64_t r = 0; r < (1ULL << k); r++)
    if (r >> j & 1) col[r >> 6] |= 1ULL << (r & 63);
  return col;
}

struct Gate {
  int out = 0;
  bool is_and = false;      // and: out = AND(lits), any width
  std::vector<int> lits;    // and only
  std::vector<int> in;      // table only: input variables
  Table table;              // table only
  std::vector<uint32_t> clauses;  // defining clause indices
  std::vector<int> inputs() const {
    if (!is_and) return in;
    std::vector<int> r;
    for (int l : lits) r.push_back(var_of(l));
    return r;
  }
};

struct Circuit {
  uint32_t n = 0;                       // variables after renumbering into 1..n
  std::vector<Clause> clauses;          // simplified clauses
  std::vector<Gate> gates;              // topologically ordered (inputs first)
  std::vector<int> gate_of;             // var -> gate index or -1
  std::vector<uint32_t> constraints;    // clause indices that are not part of a gate
  std::vector<int> leaves;              // variables occurring in clauses, not gate outputs
  uint64_t free_vars = 0;               // input variables that vanished: factor 2 each
  bool unsat = false;
};

// ---------------------------------------------------------------------------
// Simplification: unit propagation and substitution of binary equivalences.
// Both preserve the model count exactly: fixed and substituted variables are
// determined, and variables that no longer occur are free.
namespace detail {

class Simplifier {
 public:
  explicit Simplifier(uint32_t n) : rep(n + 1), value(n + 1, 0) {
    std::iota(rep.begin(), rep.end(), 0);
  }
  std::vector<int> rep;    // signed representative literal of each variable
  std::vector<int8_t> value;  // +1 / -1 fixed value of a representative

  // With path compression: merge chains can be as long as the input.
  int find(int lit) {
    int root = var_of(lit), s = 1;  // var_of(lit) == s * root
    while (rep[root] != root) {
      if (rep[root] < 0) s = -s;
      root = var_of(rep[root]);
    }
    for (int u = var_of(lit), su = s; rep[u] != u;) {
      const int next = rep[u];
      rep[u] = su * root;
      if (next < 0) su = -su;
      u = var_of(next);
    }
    return (lit < 0 ? -s : s) * root;
  }
  // literal value: 1 true, -1 false, 0 unknown
  int val(int lit) {
    int r = find(lit), x = value[var_of(r)];
    return r < 0 ? -x : x;
  }
  bool assign(int lit) {  // false on conflict
    int r = find(lit), v = var_of(r), x = r < 0 ? -1 : 1;
    if (value[v] == -x) return false;
    value[v] = int8_t(x);
    return true;
  }
  bool merge(int a, int b) {  // a <-> b; false on conflict
    a = find(a); b = find(b);
    if (a == b) return true;
    if (a == -b) return false;
    if (var_of(a) < var_of(b)) std::swap(a, b);
    int va = var_of(a);
    // a <-> b  ==>  var(a) <-> sign(a) * b
    rep[va] = a < 0 ? -b : b;
    if (value[va] != 0) {  // move the fixed value to the new representative
      const int fixed = va * value[va];
      value[va] = 0;
      return assign(fixed);
    }
    return true;
  }
};

inline uint64_t pair_key(int a, int b) {
  if (a > b) std::swap(a, b);
  return (uint64_t(uint32_t(a)) << 32) | uint32_t(b);
}

}  // namespace detail

// Returns the simplified clauses over representatives, renumbered densely.
inline Circuit simplify(uint32_t n, const std::vector<Clause>& input) {
  Circuit c;
  detail::Simplifier s(n);
  std::vector<Clause> cur = input;
  for (int round = 0;; round++) {
    // Rewrite, drop satisfied/tautological clauses, propagate units.
    bool changed = false;
    std::vector<Clause> next;
    next.reserve(cur.size());
    for (const auto& cl : cur) {
      Clause out;
      bool sat = false;
      for (int l : cl) {
        int r = s.find(l), x = s.val(r);
        if (x > 0) { sat = true; break; }
        if (x < 0) continue;
        out.push_back(r);
      }
      if (sat) continue;
      std::sort(out.begin(), out.end(), [](int a, int b) {
        return var_of(a) != var_of(b) ? var_of(a) < var_of(b) : a < b;
      });
      out.erase(std::unique(out.begin(), out.end()), out.end());
      bool taut = false;
      for (size_t i = 1; i < out.size(); i++)
        if (out[i] == -out[i - 1]) taut = true;
      if (taut) continue;
      if (out.empty()) { c.unsat = true; return c; }
      if (out.size() == 1) {
        if (!s.assign(out[0])) { c.unsat = true; return c; }
        changed = true;
        continue;
      }
      next.push_back(std::move(out));
    }
    // Unit propagation to fixpoint over the rewritten clauses.
    {
      std::vector<std::vector<uint32_t>> occ(n + 1);
      for (uint32_t i = 0; i < next.size(); i++)
        for (int l : next[i]) occ[var_of(l)].push_back(i);
      std::vector<int> queue;
      for (uint32_t v = 1; v <= n; v++)
        if (s.rep[v] == int(v) && s.value[v] && !occ[v].empty()) queue.push_back(int(v));
      for (size_t qi = 0; qi < queue.size(); qi++)
        for (uint32_t ci : occ[queue[qi]]) {
          int open = 0, last = 0;
          bool sat = false;
          for (int l : next[ci]) {
            const int x = s.val(l);
            if (x > 0) { sat = true; break; }
            if (x == 0) { open++; last = l; }
          }
          if (sat || open > 1) continue;
          if (open == 0 || !s.assign(last)) { c.unsat = true; return c; }
          changed = true;
          queue.push_back(var_of(s.find(last)));
        }
    }
    // Binary resolution: (a | b) and (-a | b) give the unit b; (a | -b) and
    // (-a | b) give the equivalence a = b. Each round can expose new ones;
    // after max_rounds only propagation finishes (fewer merges are sound).
    constexpr int max_rounds = 32;
    if (round >= max_rounds) {
      cur = std::move(next);
      if (!changed) break;
      continue;
    }
    std::unordered_set<uint64_t> bins;
    for (const auto& cl : next)
      if (cl.size() == 2) bins.insert(detail::pair_key(cl[0], cl[1]));
    for (const auto& cl : next) {
      if (cl.size() != 2) continue;
      for (int k = 0; k < 2; k++) {
        const int a = cl[k], b = cl[1 - k];
        if (bins.count(detail::pair_key(-a, b)) && s.val(b) == 0) {
          if (!s.assign(s.find(b))) { c.unsat = true; return c; }
          changed = true;
        }
      }
      if (s.val(cl[0]) != 0 || s.val(cl[1]) != 0) continue;
      if (bins.count(detail::pair_key(-cl[0], -cl[1]))) {
        int a = s.find(cl[0]), b = s.find(-cl[1]);
        if (a != b) {
          if (!s.merge(a, b)) { c.unsat = true; return c; }
          changed = true;
        }
      }
    }
    cur = std::move(next);
    if (!changed) break;
  }
  // Deduplicate and renumber densely.
  std::sort(cur.begin(), cur.end());
  cur.erase(std::unique(cur.begin(), cur.end()), cur.end());
  std::vector<int> id(n + 1, 0);
  uint32_t m = 0;
  for (const auto& cl : cur)
    for (int l : cl)
      if (!id[var_of(l)]) id[var_of(l)] = int(++m);
  for (auto& cl : cur)
    for (int& l : cl) l = l < 0 ? -id[-l] : id[l];
  uint64_t reps_unfixed = 0;
  for (uint32_t v = 1; v <= n; v++)
    if (s.rep[v] == int(v) && !s.value[v]) reps_unfixed++;
  c.n = m;
  c.free_vars = reps_unfixed - m;
  c.clauses = std::move(cur);
  return c;
}

// ---------------------------------------------------------------------------
// Gate candidates.
namespace detail {

struct Candidate {
  std::vector<uint32_t> clauses;  // sorted
  Gate gate;
  bool unique;  // the clauses define no other variable
};

class Miner {
 public:
  Miner(const std::vector<Clause>& cls, uint32_t n) : C(cls), occ(n + 1) {
    for (uint32_t i = 0; i < C.size(); i++)
      for (int l : C[i]) occ[var_of(l)].push_back(i);
    for (uint32_t i = 0; i < C.size(); i++)
      if (C[i].size() == 2) binary.emplace(pair_key(C[i][0], C[i][1]), i);
  }

  const std::vector<Clause>& C;
  std::vector<std::vector<uint32_t>> occ;
  std::unordered_map<uint64_t, uint32_t> binary;

  // Cofactor masks over the inputs I: rows where v=0 resp. v=1 satisfy D.
  bool cofactors(int v, const std::vector<uint32_t>& D, const std::vector<int>& I, Table& m0, Table& m1) const {
    const int k = int(I.size());
    if (k > max_table_inputs) return false;
    const size_t w = table_words(k);
    const uint64_t tail = table_tail(k);
    std::vector<Table> col(k);
    for (int j = 0; j < k; j++) col[j] = table_column(k, j);
    m0.assign(w, ~0ULL); m1.assign(w, ~0ULL);
    m0[w - 1] &= tail; m1[w - 1] &= tail;
    Table s(w);
    for (uint32_t ci : D) {
      std::fill(s.begin(), s.end(), 0);
      bool pos = false, neg = false;
      for (int l : C[ci]) {
        int x = var_of(l);
        if (x == v) { (l > 0 ? pos : neg) = true; continue; }
        int j = int(std::lower_bound(I.begin(), I.end(), x) - I.begin());
        for (size_t t = 0; t < w; t++) s[t] |= l > 0 ? col[j][t] : ~col[j][t];
      }
      s[w - 1] &= tail;
      if (!neg) for (size_t t = 0; t < w; t++) m0[t] &= s[t];  // v=0 needs the rest
      if (!pos) for (size_t t = 0; t < w; t++) m1[t] &= s[t];
    }
    return true;
  }

  std::vector<int> inputs_of(int v, const std::vector<uint32_t>& D) const {
    std::vector<int> I;
    for (uint32_t ci : D)
      for (int l : C[ci])
        if (var_of(l) != v) I.push_back(var_of(l));
    std::sort(I.begin(), I.end());
    I.erase(std::unique(I.begin(), I.end()), I.end());
    return I;
  }

  bool has_both(int v, const std::vector<uint32_t>& D) const {
    bool p = false, q = false;
    for (uint32_t ci : D)
      for (int l : C[ci])
        if (l == v) p = true; else if (l == -v) q = true;
    return p && q;
  }

  // D defines v exactly: at most one and at least one value for every row.
  std::optional<Gate> table_gate(int v, const std::vector<uint32_t>& D) const {
    if (!has_both(v, D)) return {};
    auto I = inputs_of(v, D);
    Table m0, m1;
    if (!cofactors(v, D, I, m0, m1)) return {};
    const int k = int(I.size());
    for (size_t t = 0; t < m0.size(); t++) {
      if (m0[t] & m1[t]) return {};
      uint64_t want = t + 1 == m0.size() ? table_tail(k) : ~0ULL;
      if ((m0[t] | m1[t]) != want) return {};
    }
    Gate g;
    g.out = v; g.in = I; g.table = m1; g.clauses = D;
    return g;
  }

  bool at_most_one(int v, const std::vector<uint32_t>& D) const {
    auto I = inputs_of(v, D);
    Table m0, m1;
    if (!cofactors(v, D, I, m0, m1)) return false;
    for (size_t t = 0; t < m0.size(); t++)
      if (m0[t] & m1[t]) return false;
    return true;
  }

  // Drop clauses while v stays determined. Dropping clauses never removes a
  // satisfying value, so "at least one" is preserved.
  std::vector<uint32_t> minimize(int v, std::vector<uint32_t> D) const {
    std::vector<uint32_t> order = D;
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
      return C[a].size() != C[b].size() ? C[a].size() > C[b].size() : a < b;
    });
    for (uint32_t ci : order) {
      std::vector<uint32_t> T;
      for (uint32_t x : D) if (x != ci) T.push_back(x);
      if (has_both(v, T) && at_most_one(v, T)) D = std::move(T);
    }
    return D;
  }

  // AND pattern: clause c containing literal o and binaries (-o | -l) for the
  // other literals l of c; then o <-> AND(-l).
  std::optional<Gate> and_gate(int v, uint32_t ci) const {
    const auto& c = C[ci];
    if (c.size() < 3) return {};
    int o = 0;
    for (int l : c) if (var_of(l) == v) o = l;
    if (!o) return {};
    Gate g;
    g.is_and = true;
    g.out = v;
    g.clauses.push_back(ci);
    for (int l : c) {
      if (l == o) continue;
      auto it = binary.find(pair_key(-o, -l));
      if (it == binary.end()) return {};
      g.clauses.push_back(it->second);
      g.lits.push_back(-l);
    }
    if (o < 0) {  // -v <-> AND  ==>  v <-> NAND: store as table when small
      if (g.lits.size() > size_t(max_table_inputs)) return {};
      auto t = table_gate(v, g.clauses);
      if (!t) return {};
      std::sort(t->clauses.begin(), t->clauses.end());
      return t;
    }
    std::sort(g.clauses.begin(), g.clauses.end());
    return g;
  }

  // Candidate definitions of v. Adds the work done to `work` and stops
  // early once it exceeds max_work (fewer candidates are always sound).
  std::vector<Candidate> candidates(int v, uint64_t& work, uint64_t max_work) const {
    std::vector<Candidate> out;
    std::vector<std::vector<uint32_t>> seen;
    auto add = [&](Gate g) {
      std::sort(g.clauses.begin(), g.clauses.end());
      for (const auto& s : seen) if (s == g.clauses) return;
      seen.push_back(g.clauses);
      Candidate cd;
      cd.clauses = g.clauses;
      cd.unique = g.is_and || !defines_other(g);
      cd.gate = std::move(g);
      out.push_back(std::move(cd));
    };
    for (uint32_t ci : occ[v]) {
      work += C[ci].size();
      if (auto g = and_gate(v, ci)) add(std::move(*g));
    }
    // Table gates have at most max_table_inputs inputs: longer clauses are
    // never part of one.
    std::vector<uint32_t> R;
    for (uint32_t ci : occ[v])
      if (C[ci].size() <= size_t(max_table_inputs) + 1) R.push_back(ci);
    // Groups of clauses with the same variable set.
    std::unordered_map<uint64_t, std::vector<uint32_t>> bysets;
    for (uint32_t ci : R) {
      uint64_t h = 1469598103934665603ULL;
      for (int l : C[ci]) h = (h ^ uint64_t(var_of(l))) * 1099511628211ULL;
      bysets[h].push_back(ci);
    }
    std::vector<std::vector<uint32_t>> groups;
    for (auto& [h, g] : bysets) if (g.size() >= 2) groups.push_back(g);
    // Clusters of clauses connected through variables other than v.
    {
      std::vector<uint32_t> parent(R.size());
      std::iota(parent.begin(), parent.end(), 0);
      auto find = [&](uint32_t i) {
        while (parent[i] != i) i = parent[i] = parent[parent[i]];
        return i;
      };
      std::unordered_map<int, uint32_t> first;
      for (uint32_t i = 0; i < R.size(); i++)
        for (int l : C[R[i]]) {
          int x = var_of(l);
          if (x == v) continue;
          auto [it, fresh] = first.emplace(x, i);
          if (!fresh) parent[find(i)] = find(it->second);
        }
      std::unordered_map<uint32_t, std::vector<uint32_t>> cl;
      for (uint32_t i = 0; i < R.size(); i++) cl[find(i)].push_back(R[i]);
      for (auto& [r, g] : cl) groups.push_back(g);
    }
    auto try_group = [&](const std::vector<uint32_t>& g) {
      if (!table_gate(v, g)) return false;
      if (auto t = table_gate(v, minimize(v, g))) add(std::move(*t));
      return true;
    };
    for (auto& g : groups) {
      std::sort(g.begin(), g.end());
      const auto ins = inputs_of(v, g);
      if (ins.size() > size_t(max_table_inputs)) continue;
      work += (ins.size() + 1) * g.size() * g.size();  // minimize, per retry
      if (work > max_work) break;
      if (try_group(g)) continue;
      // A cluster may join a definition and an unrelated clause through a
      // shared input; retry without the clauses of each single input.
      for (int x : ins) {
        std::vector<uint32_t> sub;
        for (uint32_t ci : g) {
          bool has = false;
          for (int l : C[ci]) has |= var_of(l) == x;
          if (!has) sub.push_back(ci);
        }
        if (!sub.empty()) try_group(sub);
      }
    }
    return out;
  }

  bool defines_other(const Gate& g) const {
    for (int u : g.in)
      if (table_gate(u, g.clauses)) return true;
    return false;
  }
};

// Renaming- and polarity-invariant hash of each variable's neighbourhood,
// used only to break ties deterministically.
inline std::vector<uint64_t> structural_hash(const std::vector<Clause>& C, uint32_t n) {
  auto mix = [](uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x;
  };
  std::vector<uint64_t> h(n + 1, 1);
  for (int round = 0; round < 3; round++) {
    std::vector<uint64_t> nh(n + 1, 0);
    for (const auto& c : C) {
      uint64_t s = mix(c.size());
      for (int l : c) s += mix(h[var_of(l)]);
      for (int l : c) nh[var_of(l)] += mix(s - mix(h[var_of(l)]) + 7);
    }
    for (uint32_t v = 1; v <= n; v++) h[v] = mix(nh[v] + h[v]);
  }
  return h;
}

}  // namespace detail

// ---------------------------------------------------------------------------
// A parity gate o = c ^ x1 ^ ... ^ xk defines any of its variables in terms
// of the others, and recovery orients it by local readiness. That can make a
// primary input the output of a parity of deep signals, which hides cheap
// structure from the counting methods (e.g. a comparator over an input word
// then reaches a multiplier through that input). Swapping the output with a
// leaf input keeps the count and the numbers of leaves and constraints; a
// swap is kept when it lowers the total cone size of the constraint literals
// and stays acyclic. Run after recover_gates, for counting.
namespace detail {

inline bool is_parity(const Gate& g) {
  if (g.is_and || g.in.size() < 2) return false;
  const bool t0 = table_bit(g.table, 0);
  for (uint64_t r = 0; r < (1ULL << g.in.size()); r++)
    if (table_bit(g.table, r) != (t0 ^ bool(__builtin_popcountll(r) & 1))) return false;
  return true;
}

inline Table parity_table(size_t k, bool t0) {
  Table t(table_words(int(k)), 0);
  for (uint64_t r = 0; r < (1ULL << k); r++)
    if (t0 ^ bool(__builtin_popcountll(r) & 1)) t[r >> 6] |= 1ULL << (r & 63);
  return t;
}

class ConeCost {
 public:
  ConeCost(const Circuit& circ, uint64_t limit)
      : max_steps(limit), c(circ), stamp(circ.n + 1, 0) {
    std::vector<char> seen(c.n + 1, 0);
    for (uint32_t ci : c.constraints)
      for (int l : c.clauses[ci])
        if (!seen[var_of(l)]) { seen[var_of(l)] = 1; roots.push_back(var_of(l)); }
  }
  uint64_t steps = 0;  // work done so far
  const uint64_t max_steps;
  bool over() const { return steps > max_steps; }
  // Sum over constraint variables of the number of gates in their cones;
  // UINT64_MAX once over the step budget.
  uint64_t operator()() {
    uint64_t total = 0;
    for (int r : roots) {
      round++;
      st.assign(1, r);
      while (!st.empty()) {
        int v = st.back();
        st.pop_back();
        if (++steps > max_steps) return UINT64_MAX;
        if (stamp[v] == round || c.gate_of[v] < 0) continue;
        stamp[v] = round;
        total++;
        for (int x : c.gates[c.gate_of[v]].inputs()) st.push_back(x);
      }
    }
    return total;
  }
  // Whether `target` is in the cone of v; true once over the step budget.
  bool reaches(int v, int target) {
    round++;
    st.assign(1, v);
    while (!st.empty()) {
      int u = st.back();
      st.pop_back();
      if (u == target || ++steps > max_steps) return true;
      if (stamp[u] == round || c.gate_of[u] < 0) continue;
      stamp[u] = round;
      for (int x : c.gates[c.gate_of[u]].inputs()) st.push_back(x);
    }
    return false;
  }

 private:
  const Circuit& c;
  std::vector<int> roots, st;
  std::vector<uint32_t> stamp;
  uint32_t round = 0;
};

}  // namespace detail

inline void reorient_parities(Circuit& c, uint64_t max_work = 100'000'000) {
  std::vector<uint32_t> par;
  for (uint32_t i = 0; i < c.gates.size(); i++)
    if (detail::is_parity(c.gates[i])) par.push_back(i);
  if (par.empty()) return;
  detail::ConeCost cost(c, max_work);
  uint64_t best = cost();
  if (cost.over()) return;
  bool improved = true;
  for (int round = 0; improved && round < 4; round++) {
    improved = false;
    for (uint32_t gi : par) {
      for (size_t j = 0; j < c.gates[gi].in.size(); j++) {
        Gate& g = c.gates[gi];
        const int o = g.out, l = g.in[j];
        if (c.gate_of[l] >= 0) continue;
        if (cost.over()) goto done;
        bool cyclic = false;
        for (int x : g.in) if (x != l && cost.reaches(x, l)) cyclic = true;
        if (cyclic) continue;
        const Gate old = g;
        g.out = l;
        g.in[j] = o;
        g.table = detail::parity_table(g.in.size(), table_bit(old.table, 0));
        c.gate_of[l] = int(gi);
        c.gate_of[o] = -1;
        const uint64_t now = cost();
        if (now < best) {
          best = now;
          improved = true;
        } else {
          g = old;
          c.gate_of[o] = int(gi);
          c.gate_of[l] = -1;
        }
      }
    }
  }
done:
  // Restore the topological order and the leaves.
  std::vector<int> order, state(c.gates.size(), 0);
  for (uint32_t s = 0; s < c.gates.size(); s++) {
    if (state[s]) continue;
    std::vector<std::pair<int, size_t>> st{{int(s), 0}};
    state[s] = 1;
    while (!st.empty()) {
      auto& [g, k] = st.back();
      const auto ins = c.gates[g].inputs();
      if (k < ins.size()) {
        int h = c.gate_of[ins[k++]];
        if (h >= 0 && !state[h]) { state[h] = 1; st.emplace_back(h, 0); }
      } else {
        order.push_back(g);
        st.pop_back();
      }
    }
  }
  std::vector<Gate> sorted;
  for (int g : order) sorted.push_back(std::move(c.gates[g]));
  c.gates = std::move(sorted);
  for (uint32_t i = 0; i < c.gates.size(); i++) c.gate_of[c.gates[i].out] = int(i);
  c.leaves.clear();
  for (uint32_t v = 1; v <= c.n; v++)
    if (c.gate_of[v] < 0) c.leaves.push_back(int(v));
}

// ---------------------------------------------------------------------------
// Choose gates top-down: a definition of v is accepted once every other use
// of v is accounted for (inside accepted gates or constraints), so gates are
// oriented from the constraints towards the inputs. A variable without any
// other use is only accepted for a definition that cannot define anything
// else (dead logic); XOR-like groups thus never pick an unused input as output.
// Candidate search and orientation each stop after about max_work steps.
inline void recover_gates(Circuit& c, uint64_t max_work = 50'000'000) {
  const uint32_t n = c.n;
  detail::Miner M(c.clauses, n);
  std::vector<std::vector<detail::Candidate>> cand(n + 1);
  std::vector<uint32_t> in_cand(c.clauses.size(), 0);
  uint64_t work = 0;
  for (uint32_t v = 1; v <= n && work <= max_work; v++) {
    cand[v] = M.candidates(int(v), work, max_work);
    for (const auto& cd : cand[v]) for (uint32_t ci : cd.clauses) in_cand[ci]++;
  }
  std::vector<char> consumed(c.clauses.size(), 0), constraint(c.clauses.size(), 0);
  for (uint32_t i = 0; i < c.clauses.size(); i++)
    if (!in_cand[i]) consumed[i] = constraint[i] = 1;
  // Clauses of unique alternative definitions of v do not count as uses of
  // v; any_def[v] are the clauses of all candidate definitions of v.
  std::vector<std::vector<uint32_t>> alt(n + 1), any_def(n + 1);
  for (uint32_t v = 1; v <= n; v++) {
    for (const auto& cd : cand[v]) {
      if (cd.unique) alt[v].insert(alt[v].end(), cd.clauses.begin(), cd.clauses.end());
      any_def[v].insert(any_def[v].end(), cd.clauses.begin(), cd.clauses.end());
    }
    std::sort(alt[v].begin(), alt[v].end());
    std::sort(any_def[v].begin(), any_def[v].end());
  }
  const auto hash = detail::structural_hash(c.clauses, n);
  // Distance of each variable from the clauses that are no candidate's (the
  // top of the circuit); outputs of symmetric groups are taken nearest to it.
  std::vector<uint32_t> dist(n + 1, UINT32_MAX);
  {
    std::vector<uint32_t> bfs;
    std::vector<char> done(c.clauses.size(), 0);  // each clause is expanded once
    auto expand = [&](uint32_t ci, uint32_t d) {
      if (done[ci]) return;
      done[ci] = 1;
      for (int l : c.clauses[ci])
        if (dist[var_of(l)] == UINT32_MAX) { dist[var_of(l)] = d; bfs.push_back(uint32_t(var_of(l))); }
    };
    for (uint32_t i = 0; i < c.clauses.size(); i++)
      if (!in_cand[i]) expand(i, 0);
    for (size_t k = 0; k < bfs.size(); k++)
      for (uint32_t ci : M.occ[bfs[k]]) expand(ci, dist[bfs[k]] + 1);
  }
  c.gate_of.assign(n + 1, -1);
  std::vector<int> chosen(n + 1, -1);  // candidate index
  auto free_all = [&](const std::vector<uint32_t>& D) {
    for (uint32_t ci : D) if (consumed[ci]) return false;
    return true;
  };
  // Uses of v: its clauses outside alt[v]; open_uses[v] of them are not
  // consumed yet.
  auto is_alt = [&](uint32_t v, uint32_t ci) { return std::binary_search(alt[v].begin(), alt[v].end(), ci); };
  std::vector<uint32_t> num_uses(n + 1, 0), open_uses(n + 1, 0);
  for (uint32_t v = 1; v <= n; v++)
    for (uint32_t ci : M.occ[v])
      if (!is_alt(v, ci)) { num_uses[v]++; open_uses[v] += !consumed[ci]; }
  auto consume = [&](uint32_t ci) {
    if (consumed[ci]) return;
    consumed[ci] = 1;
    for (int l : c.clauses[ci])
      if (!is_alt(uint32_t(var_of(l)), ci)) open_uses[var_of(l)]--;
  };
  // Orientation work; once over budget, the clauses not yet consumed stay
  // constraints, which is always sound.
  uint64_t orient_work = 0;
  // Number of other uses if (v, D) is ready (all of them consumed), -1 otherwise.
  auto ready = [&](uint32_t v, const detail::Candidate& cd) -> int64_t {
    orient_work += cd.clauses.size();
    if (!free_all(cd.clauses)) return -1;
    uint32_t own = 0;  // uses of v inside D, the only open ones allowed
    for (uint32_t ci : cd.clauses) own += !is_alt(v, ci);
    if (open_uses[v] != own) return -1;
    const int64_t uses = num_uses[v] - own;
    if (uses == 0 && !cd.unique) return -1;
    return uses;
  };
  std::vector<uint32_t> queue(n);
  std::iota(queue.begin(), queue.end(), 1);
  std::vector<char> queued(n + 1, 1);
  queued[0] = 0;
  auto push_clause = [&](uint32_t ci) {
    for (int l : c.clauses[ci]) {
      uint32_t u = uint32_t(var_of(l));
      if (!queued[u] && chosen[u] < 0) { queued[u] = 1; queue.push_back(u); }
    }
  };
  auto accept = [&](uint32_t v, int i) {
    const auto& cd = cand[v][i];
    chosen[v] = i;
    for (uint32_t ci : cd.clauses) { consume(ci); push_clause(ci); }
    // Other unique definitions of v become constraints (they assert equalities).
    for (const auto& o : cand[v])
      if (o.unique && &o != &cd && free_all(o.clauses))
        for (uint32_t ci : o.clauses) { consume(ci); constraint[ci] = 1; push_clause(ci); }
    // Revisit the inputs, whose uses may now all be consumed.
    for (int x : cd.gate.inputs())
      if (!queued[x] && chosen[x] < 0) { queued[x] = 1; queue.push_back(uint32_t(x)); }
  };
  // A deadlock arises when a variable's only remaining uses are several
  // symmetric groups that could each define it, e.g. the merged end of two
  // parity chains asserted equal. Take one group as its definition; the
  // others then orient downwards or remain constraints.
  auto break_deadlock = [&]() {
    uint32_t best_v = 0;
    int best_i = -1;
    for (uint32_t v = 1; v <= n; v++) {
      orient_work++;
      if (chosen[v] >= 0 || cand[v].empty()) continue;
      bool only_groups = true;
      for (uint32_t ci : M.occ[v]) {
        orient_work++;
        if (consumed[ci]) continue;
        if (!std::binary_search(any_def[v].begin(), any_def[v].end(), ci)) { only_groups = false; break; }
      }
      if (!only_groups) continue;
      for (int i = 0; i < int(cand[v].size()); i++) {
        if (!free_all(cand[v][i].clauses)) continue;
        if (best_i < 0 || hash[v] < hash[best_v] || (hash[v] == hash[best_v] && v < best_v)) {
          best_v = v; best_i = i;
        }
        break;
      }
    }
    if (best_i < 0) return false;
    accept(best_v, best_i);
    return true;
  };
  // Best ready candidate of v (unique definitions first), or -1.
  auto best_candidate = [&](uint32_t v, int64_t& best_uses) {
    int best = -1;
    auto key = [&](int j) {
      const auto& cd = cand[v][j];
      return std::make_tuple(!cd.unique, cd.gate.inputs().size(), cd.clauses.size());
    };
    for (int i = 0; i < int(cand[v].size()); i++) {
      int64_t u = ready(v, cand[v][i]);
      if (u < 0) continue;
      if (best < 0 || key(i) < key(best)) { best = i; best_uses = u; }
    }
    return best;
  };
  auto has_unique = [&](uint32_t u) {
    for (const auto& o : cand[u])
      if (o.unique && free_all(o.clauses)) return true;
    return false;
  };
  for (size_t qi = 0; orient_work <= max_work;) {
    if (qi == queue.size()) {
      if (!break_deadlock()) break;
      continue;
    }
    const uint32_t v = queue[qi++];
    queued[v] = 0;
    if (chosen[v] >= 0) continue;
    int64_t best_uses = -1;
    int best = best_candidate(v, best_uses);
    if (best < 0) continue;
    uint32_t out = v;
    if (!cand[v][best].unique) {
      // Symmetric (XOR-like) group: its output is, among the ready variables
      // without a definition of their own, the one nearest the top, then
      // with most other uses.
      const auto D = cand[v][best].clauses;
      std::vector<uint32_t> group{v};
      for (int x : cand[v][best].gate.inputs())
        if (chosen[x] < 0) group.push_back(uint32_t(x));
      bool found = false;
      for (uint32_t u : group) {
        if (has_unique(u)) continue;
        for (int j = 0; j < int(cand[u].size()); j++) {
          if (cand[u][j].clauses != D) continue;
          int64_t r = ready(u, cand[u][j]);
          if (r < 0) continue;
          if (!found || std::make_tuple(dist[u], -r, hash[u]) <
                            std::make_tuple(dist[out], -best_uses, hash[out])) {
            out = u; best = j; best_uses = r; found = true;
          }
        }
      }
    }
    accept(out, best);
  }
  // Topological order; definitions on cycles fall back to constraints.
  std::vector<int> owner(n + 1, -1);
  std::vector<Gate> gates;
  for (uint32_t v = 1; v <= n; v++)
    if (chosen[v] >= 0) gates.push_back(cand[v][chosen[v]].gate);
  for (;;) {
    std::vector<int> idx(n + 1, -1);
    for (int i = 0; i < int(gates.size()); i++) idx[gates[i].out] = i;
    std::vector<int> state(gates.size(), 0), order;
    std::vector<int> cyclic;
    // iterative DFS
    for (int s = 0; s < int(gates.size()); s++) {
      if (state[s]) continue;
      std::vector<std::pair<int, size_t>> st{{s, 0}};
      state[s] = 1;
      while (!st.empty()) {
        auto& [g, k] = st.back();
        auto ins = gates[g].inputs();
        if (k < ins.size()) {
          int h = idx[ins[k++]];
          if (h < 0 || state[h] == 2) continue;
          if (state[h] == 1) { cyclic.push_back(h); continue; }
          state[h] = 1;
          st.emplace_back(h, 0);
        } else {
          state[g] = 2;
          order.push_back(g);
          st.pop_back();
        }
      }
    }
    if (cyclic.empty()) {
      std::vector<Gate> sorted;
      for (int g : order) sorted.push_back(std::move(gates[g]));
      gates = std::move(sorted);
      break;
    }
    std::sort(cyclic.begin(), cyclic.end());
    cyclic.erase(std::unique(cyclic.begin(), cyclic.end()), cyclic.end());
    std::vector<Gate> keep;
    for (int i = 0; i < int(gates.size()); i++)
      if (!std::binary_search(cyclic.begin(), cyclic.end(), i)) keep.push_back(std::move(gates[i]));
    gates = std::move(keep);
  }
  std::vector<char> in_gate(c.clauses.size(), 0);
  for (int i = 0; i < int(gates.size()); i++) {
    c.gate_of[gates[i].out] = i;
    for (uint32_t ci : gates[i].clauses) in_gate[ci] = 1;
  }
  c.gates = std::move(gates);
  c.constraints.clear();
  for (uint32_t i = 0; i < c.clauses.size(); i++)
    if (!in_gate[i]) c.constraints.push_back(i);
  c.leaves.clear();
  for (uint32_t v = 1; v <= n; v++)
    if (c.gate_of[v] < 0) c.leaves.push_back(int(v));
}

}  // namespace GanakInt::circuit
