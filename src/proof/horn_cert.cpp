// SPDX-License-Identifier: MIT

#include "horn_cert.hpp"

#include <algorithm>
#include <bit>
#include <cstdlib>
#include <map>
#include <set>
#include <string>
#include <utility>

using namespace GanakInt;
using Address = RouteCert::Address;

namespace {

using u32 = uint32_t;
using u64 = uint64_t;
using Failure = horn_cert::Failure;

constexpr u32 none = UINT32_MAX;

void add_num(std::string& s, const u64 x) { s += std::to_string(x); }

std::string list_of(const std::vector<u32>& xs) {
  std::string s = "[";
  for (size_t i = 0; i < xs.size(); i++) {
    if (i) s += ',';
    add_num(s, xs[i]);
  }
  return s + "]";
}

u64 mix(const u64 a, const u64 b, const u64 c) {
  u64 h = a * 0x9E3779B97F4A7C15ULL + b;
  h ^= h >> 29;
  h = h * 0xBF58476D1CE4E5B9ULL + c;
  h ^= h >> 32;
  return h * 0x94D049BB133111EBULL;
}

struct Node { u32 level, lo, hi; };
// r is the 'and' (both) or the 'or' of a and b, with a <= b. var 0: plain. Else lo and hi are the facts below
struct Fact { u32 a, b, r, lo, hi, var; bool both; };
struct Frame { u32 a, b, level, lo; int state; };

// All diagrams in one list, and all facts about them in another. Nothing is ever dropped: the certificate has it all
class Diagrams {
public:
  Diagrams(const std::vector<int>& _var_at, const u64 _limit) : var_at(_var_at), limit(_limit) {
    at.push_back({none, 0, 0});
    at.push_back({none, 0, 0});
    table.assign(1u << 16, 0);
    memo.assign(1u << 16, 0);
  }

  u32 make(const u32 level, const u32 lo, const u32 hi) {
    if (lo == hi) return lo;
    size_t p = mix(level, lo, hi) & (table.size() - 1);
    while (table[p]) {
      const Node& x = at[table[p]];
      if (x.level == level && x.lo == lo && x.hi == hi) return table[p];
      p = (p + 1) & (table.size() - 1);
    }
    if (at.size() + facts.size() >= limit) throw Failure{"the diagrams are too large"};
    if (at.size() >= none - 1) throw Failure{"the diagrams are too large"};
    at.push_back({level, lo, hi});
    table[p] = (u32)at.size() - 1;
    if (2 * at.size() > table.size()) {
      table.assign(2 * table.size(), 0);
      for (u32 i = 2; i < at.size(); i++) {
        size_t q = mix(at[i].level, at[i].lo, at[i].hi) & (table.size() - 1);
        while (table[q]) q = (q + 1) & (table.size() - 1);
        table[q] = i;
      }
    }
    return (u32)at.size() - 1;
  }

  [[nodiscard]] u32 below(const u32 a, const u32 level, const bool hi) const {
    const Node& x = at[a];
    return x.level == level ? (hi ? x.hi : x.lo) : a;
  }

  // The number of the fact about a and b
  u32 fact(const bool both, const u32 a0, const u32 b0) {
    std::vector<Frame>& stack = frames;
    stack.clear();
    stack.push_back({a0, b0, 0, 0, 0});
    u32 ret = 0;
    while (!stack.empty()) {
      const size_t top = stack.size() - 1;
      if (stack[top].state == 0) {
        if (stack[top].a > stack[top].b) std::swap(stack[top].a, stack[top].b);
        const u32 a = stack[top].a, b = stack[top].b;
        if (const u32 k = find(both, a, b)) {
          ret = k - 1;
          stack.pop_back();
          continue;
        }
        // a <= b: the plain cases
        int plain = -1;
        if (both) {
          if (a == 0) plain = 0;
          else if (a == 1 || a == b) plain = (int)b;
        } else {
          if (a == 0 || a == b) plain = (int)b;
          else if (a == 1) plain = 1;
        }
        if (plain >= 0) {
          ret = add({a, b, (u32)plain, 0, 0, 0, both});
          stack.pop_back();
          continue;
        }
        const u32 level = std::min(at[a].level, at[b].level);
        stack[top].level = level;
        stack[top].state = 1;
        stack.push_back({below(a, level, false), below(b, level, false), 0, 0, 0});
        continue;
      }
      if (stack[top].state == 1) {
        stack[top].lo = ret;
        stack[top].state = 2;
        const u32 a = stack[top].a, b = stack[top].b, level = stack[top].level;
        stack.push_back({below(a, level, true), below(b, level, true), 0, 0, 0});
        continue;
      }
      const Frame f = stack[top];
      const u32 r = make(f.level, facts[f.lo].r, facts[ret].r);
      ret = add({f.a, f.b, r, f.lo, ret, (u32)var_at[f.level], both});
      stack.pop_back();
    }
    return ret;
  }
  u32 op(const bool both, const u32 a, const u32 b) { return facts[fact(both, a, b)].r; }

  u32 neg(const u32 a0) {
    if (a0 < 2) return 1 - a0;
    std::vector<u32>& stack = todo;
    stack.clear();
    stack.push_back(a0);
    while (!stack.empty()) {
      const u32 a = stack.back();
      if (known(a)) {
        stack.pop_back();
        continue;
      }
      const Node x = at[a];
      if (x.lo >= 2 && !known(x.lo)) {
        stack.push_back(x.lo);
        continue;
      }
      if (x.hi >= 2 && !known(x.hi)) {
        stack.push_back(x.hi);
        continue;
      }
      const u32 r = make(x.level, x.lo < 2 ? 1 - x.lo : negs[x.lo], x.hi < 2 ? 1 - x.hi : negs[x.hi]);
      if (negs.size() < at.size()) negs.resize(at.size() + at.size() / 4 + 16, 0);
      negs[a] = r;
      negs[r] = a;
      stack.pop_back();
    }
    return negs[a0];
  }

  std::vector<Node> at;
  std::vector<Fact> facts;

private:
  [[nodiscard]] bool known(const u32 a) const { return a < negs.size() && negs[a]; }
  [[nodiscard]] u32 find(const bool both, const u32 a, const u32 b) const {
    for (size_t p = mix(a, b, both) & (memo.size() - 1);; p = (p + 1) & (memo.size() - 1)) {
      if (!memo[p]) return 0;
      const Fact& f = facts[memo[p] - 1];
      if (f.a == a && f.b == b && f.both == both) return memo[p];
    }
  }
  u32 add(const Fact& f) {
    if (at.size() + facts.size() >= limit) throw Failure{"the diagrams are too large"};
    if (facts.size() >= none - 1) throw Failure{"the diagrams are too large"};
    facts.push_back(f);
    place((u32)facts.size());
    if (2 * facts.size() > memo.size()) {
      memo.assign(2 * memo.size(), 0);
      for (u32 i = 1; i <= facts.size(); i++) place(i);
    }
    return (u32)facts.size() - 1;
  }
  void place(const u32 k) {
    const Fact& f = facts[k - 1];
    size_t p = mix(f.a, f.b, f.both) & (memo.size() - 1);
    while (memo[p]) p = (p + 1) & (memo.size() - 1);
    memo[p] = k;
  }

  const std::vector<int>& var_at;
  const u64 limit;
  std::vector<u32> table, memo, negs, todo;
  std::vector<Frame> frames;
};

struct Sides {
  u32 body = 1, lo = 0, up = 0, heads = 0;
  bool found = false;
  std::string atoms, ws;
};

struct Line {
  const char* fn;
  std::vector<std::pair<const char*, std::string>> args;
};

class Writer {
public:
  Writer(const horn_cert::Input& _in, bool& _begun)
    : in(_in), cert(_in.cert), out(_in.cert.out), f(_in.cert.formula()), o(_in.order), level(_in.level), begun(_begun),
      dd(_in.var_at, _in.limits.steps) {}

  Address run() {
    classify();
    functions();
    tests();
    rest();
    return emit();
  }

private:
  static std::string str(const u64 x) { return std::to_string(x); }
  void line(const char* fn, std::vector<std::pair<const char*, std::string>> args) { lines.push_back({fn, std::move(args)}); }

  // The clauses by what they do, as the polarity counter reads them
  void classify() {
    const auto& cls = *f.clauses;
    const u32 n = f.nvars;
    lit.assign(n + 1, 0);
    func.assign(n + 1, 0);
    up.assign(n + 1, 1);
    for (u32 v = 1; v <= n; v++) if (!in.visible[v]) {
      lit[v] = o.forced[v];
      if (in.used[v]) {
        if (!lit[v]) throw Failure{"a hidden variable without a forced literal"};
        gates.push_back(v);
      }
    }
    // What unit propagation fixes first, in its order, then the gates after those that their clauses read
    std::sort(gates.begin(), gates.end(), [&](const u32 a, const u32 b) {
      const bool fa = o.fixed[a] != 0, fb = o.fixed[b] != 0;
      if (fa != fb) return fa;
      if (o.rank[a] != o.rank[b]) return fa ? o.rank[a] > o.rank[b] : o.rank[a] < o.rank[b];
      return a < b;
    });
    std::vector<u32> place(n + 1, 0);
    for (size_t k = 0; k < gates.size(); k++) place[gates[k]] = (u32)k + 1;
    forcing.assign(n + 1, {});
    backs.assign(n + 1, {});
    kind.assign(cls.size(), 0);
    head_of.assign(cls.size(), 0);
    covered_at.assign(cls.size(), none);
    true_at.assign(cls.size(), none);
    reason_at.assign(cls.size(), none);
    fixv.assign(n + 1, 0);
    group.resize(n + 1);
    for (u32 v = 0; v <= n; v++) group[v] = v;
    for (size_t i = 0; i < cls.size(); i++) {
      if (in.skip[i]) continue;
      u32 heads = 0, head = 0, latest = 0, others = 0, other = 0, first = 0;
      bool made_true = false;
      for (const int l : cls[i]) {
        const u32 v = (u32)std::abs(l);
        if (lit[v]) {
          if (first) group[find(v)] = find(first);
          else first = v;
        }
        if (lit[v] == l) {
          if (head != v) heads++;
          head = v;
        } else {
          if (o.fixed[v] == l) made_true = true;
          if (lit[v]) {
            latest = std::max(latest, place[v]);
            if (!o.fixed[v]) {
              if (other != v) others++;
              other = v;
            }
          }
        }
      }
      // For a gate with its other literal here: if the other such literals are of gates that unit propagation fixes
      if (others == 1) backs[other].push_back((u32)i);
      else if (others == 0)
        for (const int l : cls[i]) if (lit[std::abs(l)] == -l) backs[std::abs(l)].push_back((u32)i);
      kind[i] = heads == 0 ? (made_true ? 1 : 2) : heads == 1 && latest < place[head] && !made_true ? 3 : 4;
      head_of[i] = head;
      // What unit propagation makes true: by the literal at true_at, unless the clause is the reason for that literal
      u32 trues = 0, falses = 0;
      for (size_t t = 0; t < cls[i].size(); t++) {
        const int l = cls[i][t];
        const u32 v = (u32)std::abs(l);
        if (o.fixed[v] == l) {
          trues++;
          if (true_at[i] == none || (in.visible[v] && !in.visible[std::abs(cls[i][true_at[i]])])) true_at[i] = (u32)t;
        } else if (o.fixed[v] == -l) falses++;
      }
      if (kind[i] == 1 && trues == 1 && falses + 1 == cls[i].size()) reason_at[i] = true_at[i];
      if (kind[i] == 3 || reason_at[i] != none) true_at[i] = none;
    }
    cover();
    for (size_t i = 0; i < cls.size(); i++) {
      if (in.skip[i] || covered_at[i] != none) continue;
      if (kind[i] == 3) forcing[head_of[i]].push_back((u32)i);
      else if (true_at[i] != none) sat.push_back((u32)i);
      else if (kind[i] == 1) unit_tests.push_back((u32)i);
      else if (kind[i] == 2) main_tests.push_back((u32)i);
      else holds.push_back((u32)i);
    }
    in.stats.work += cls.size() + n;
    in.stats.taken_out = gates.size();

    // The gates that need a function: those that a test or a clause with forced literals reads, and those that a clause
    // forcing such a gate reads
    needed.assign(n + 1, 0);
    std::vector<u32> stack;
    auto need = [&](const u32 v) {
      if (lit[v] && !needed[v]) {
        needed[v] = 1;
        stack.push_back(v);
      }
    };
    for (const auto* ts : {&unit_tests, &main_tests, &holds}) for (const u32 i : *ts) for (const int l : cls[i]) need((u32)std::abs(l));
    for (const u32 i : sat) need((u32)std::abs(cls[i][true_at[i]]));
    while (!stack.empty()) {
      const u32 y = stack.back();
      stack.pop_back();
      for (const u32 i : forcing[y]) for (const int l : cls[i]) need((u32)std::abs(l));
    }
  }

  // A clause is covered if it has the other literal of a gate, and each clause that forces the gate has the negation of
  // another of its literals: then it is true in the least assignment as it is, and it forces nothing. As in the polarity
  // counter. covered_at: the place of that literal
  void cover() {
    const auto& cls = *f.clauses;
    std::vector<std::vector<u32>> single(f.nvars + 1);
    std::vector<u32> open, rest;
    std::vector<int> seen(f.nvars + 1, 0);
    for (size_t i = 0; i < cls.size(); i++) {
      if (in.skip[i]) continue;
      if (kind[i] == 3) single[head_of[i]].push_back((u32)i);
      for (const int l : cls[i]) if (lit[std::abs(l)] == -l) {
        open.push_back((u32)i);
        break;
      }
    }
    for (bool again = true; again;) {
      again = false;
      rest.clear();
      for (const u32 i : open) {
        const auto& c = cls[i];
        for (const int l : c) seen[std::abs(l)] = l;
        for (size_t t = 0; t < c.size() && covered_at[i] == none; t++) {
          const u32 y = (u32)std::abs(c[t]);
          if (lit[y] != -c[t]) continue;
          bool all = true;
          for (const u32 j : single[y]) {
            if (covered_at[j] != none) continue;
            bool hit = false;
            for (const int m : cls[j]) if ((u32)std::abs(m) != y && seen[std::abs(m)] == -m) hit = true;
            in.stats.work += cls[j].size();
            if (!hit) {
              all = false;
              break;
            }
          }
          if (all) covered_at[i] = (u32)t;
        }
        for (const int l : c) seen[std::abs(l)] = 0;
        in.stats.work += c.size();
        if (covered_at[i] != none) again = true;
        else rest.push_back(i);
      }
      open.swap(rest);
    }
  }

  u32 find(u32 v) {
    while (group[v] != v) v = group[v] = group[group[v]];
    return v;
  }

  Sides sides(const std::vector<int>& c, const int skip) {
    Sides s;
    for (size_t t = 0; t < c.size(); t++) {
      const int l = c[t];
      const u32 v = (u32)std::abs(l);
      if (t) s.atoms += ',';
      u32 atom = 0;
      if (l == skip) s.found = true;
      else if (lit[v] == l) {
        s.heads++;
        const u32 w1 = dd.fact(false, s.lo, func[v]);
        s.lo = dd.facts[w1].r;
        const u32 w2 = dd.fact(false, s.up, up[v]);
        s.up = dd.facts[w2].r;
        if (!s.ws.empty()) s.ws += ',';
        add_num(s.ws, w1);
        s.ws += ',';
        add_num(s.ws, w2);
      } else {
        u32 x = func[v];
        if (!lit[v]) x = fixv[v] ? (fixv[v] == l ? 0 : 1) : (atom = dd.make(level[v], l < 0 ? 0 : 1, l < 0 ? 1 : 0));
        else if (!known[v]) throw Failure{"a gate is read that has no function"};
        const u32 w = dd.fact(true, s.body, x);
        s.body = dd.facts[w].r;
        if (!s.ws.empty()) s.ws += ',';
        add_num(s.ws, w);
      }
      add_num(s.atoms, atom);
    }
    s.atoms = "[" + s.atoms + "]";
    s.ws = "[" + s.ws + "]";
    return s;
  }

  u32 new_part(const u32 from) {
    line("hornPart", {{"int", str(from)}});
    bad.push_back(bad[from]);
    return (u32)bad.size() - 1;
  }

  // The clause joins the part: its literal at place t is true where the part is not bad
  bool true_by(const u32 i, const u32 t, const u32 part) {
    const int l = (*f.clauses)[i][t];
    const u32 v = (u32)std::abs(l);
    u32 x = 0, w = 0;
    bool ok = false;
    if (!lit[v] && fixv[v] == l) ok = true;
    else if (!lit[v]) {
      x = dd.make(level[v], l < 0 ? 0 : 1, l < 0 ? 1 : 0);
      w = dd.fact(true, x, bad[part]);
      ok = dd.facts[w].r == x;
    } else if (!known[v]) return false;
    else if (lit[v] == l) {
      w = dd.fact(false, func[v], bad[part]);
      ok = dd.facts[w].r == 1;
    } else {
      w = dd.fact(true, func[v], bad[part]);
      ok = dd.facts[w].r == func[v];
    }
    if (ok) line("hornTrue", {{"int", str(i)}, {"int", str(t)}, {"int", str(part)}, {"int", str(x)}, {"int", str(w)}});
    return ok;
  }

  // What unit propagation does: the clauses that are the reason for a fixed literal, as tests, each once the functions
  // of its gates are there and its other variables are fixed, or all that are left. After each, 'out' takes the part in,
  // and the literal of a shown variable is fixed: then it is a constant in all that follows, as in the polarity counter
  void drain(const bool all) {
    const auto& cls = *f.clauses;
    for (bool more = true; more && !pending.empty();) {
      more = false;
      std::vector<u32> still;
      for (const u32 i : pending) {
        const auto& c = cls[i];
        bool ready = true;
        for (size_t t = 0; t < c.size() && ready; t++) {
          const u32 v = (u32)std::abs(c[t]);
          if (lit[v] ? !known[v] : (t != reason_at[i] && !fixv[v])) ready = false;
        }
        in.stats.work += c.size();
        if (!ready && !all) {
          still.push_back(i);
          continue;
        }
        test(i, unit);
        const u32 w = dd.fact(false, out_node, bad[unit]);
        out_node = dd.facts[w].r;
        line("hornExclude", {{"int", str(unit)}, {"int", str(w)}});
        const int l = c[reason_at[i]];
        const u32 v = (u32)std::abs(l);
        if (!lit[v] && !fixv[v]) {
          const u32 x = dd.make(level[v], l < 0 ? 0 : 1, l < 0 ? 1 : 0);
          const u32 wx = dd.fact(true, x, out_node);
          if (dd.facts[wx].r == x) {
            line("hornFix", {{"int", std::to_string(l)}, {"int", str(x)}, {"int", str(wx)}});
            fixv[v] = l;
          }
        }
        more = true;
      }
      pending.swap(still);
    }
  }

  // The functions of the gates that need one. The clauses that force a gate, and the covered ones, join part 1 as they are
  void functions() {
    const auto& cls = *f.clauses;
    bad.push_back(0);
    unit = new_part(0);
    known.assign(f.nvars + 1, 0);
    pending = unit_tests;
    drain(false);
    bool fixing = true;
    for (const u32 y : gates) {
      if (fixing && !o.fixed[y]) {
        drain(true);
        fixing = false;
      }
      if (!needed[y]) continue;
      std::string atoms = "[", ws = "[";
      std::vector<u32> ors;
      u32 u = 0;
      for (size_t k = 0; k < forcing[y].size(); k++) {
        const Sides s = sides(cls[forcing[y][k]], lit[y]);
        if (!s.found || s.heads) throw Failure{"a clause does not force its gate"};
        if (k) atoms += ',', ws += ',';
        atoms += s.atoms;
        ws += s.ws;
        ors.push_back(dd.fact(false, u, s.body));
        u = dd.facts[ors.back()].r;
      }
      line("hornForce", {{"int", str(y)}, {"list(list(int))", atoms + "]"}, {"list(list(int))", ws + "]"}, {"list(int)", list_of(ors)}});
      func[y] = u;
      known[y] = 1;
      if (fixing) drain(false);
    }
    drain(true);
    for (const u32 y : gates)
      for (size_t j = 0; j < forcing[y].size(); j++) line("hornForcing", {{"int", str(y)}, {"int", str(j)}, {"int", str(unit)}});
    for (size_t i = 0; i < cls.size(); i++) {
      if (in.skip[i] || covered_at[i] == none) continue;
      const auto& c = cls[i];
      const u32 y = (u32)std::abs(c[covered_at[i]]);
      std::vector<u32> hits;
      for (const u32 j : forcing[y]) {
        const auto& d = cls[j];
        bool hit = false;
        for (size_t a = 0; a < d.size() && !hit; a++) {
          if ((u32)std::abs(d[a]) == y) continue;
          for (size_t b = 0; b < c.size() && !hit; b++) if (d[a] == -c[b]) {
            hits.push_back((u32)a);
            hits.push_back((u32)b);
            hit = true;
          }
        }
        if (!hit) throw Failure{"a covered clause is not covered"};
      }
      line("hornCovered", {{"int", str(i)}, {"int", str(covered_at[i])}, {"list(int)", list_of(hits)}, {"int", str(unit)}});
      in.stats.relative++;
    }
  }

  // A clause without forced literals joins the part: the part is bad where its body is true
  void test(const u32 i, const u32 part) {
    const Sides s = sides((*f.clauses)[i], 0);
    if (s.heads) throw Failure{"a test has a forced literal"};
    std::vector<u32> w = {dd.fact(true, s.body, s.up), dd.fact(true, s.body, s.body), dd.fact(false, bad[part], s.body)};
    bad[part] = dd.facts[w[2]].r;
    line("hornClause", {{"int", str(i)}, {"list(int)", s.atoms}, {"list(int)", s.ws}, {"int", str(part)}, {"int", str(s.body)},
                        {"list(int)", list_of(w)}});
  }

  void join(const u32 p, const u32 q) {
    const u32 w = dd.fact(false, bad[p], bad[q]);
    line("hornJoin", {{"int", str(p)}, {"int", str(q)}, {"int", str(w)}});
    bad[p] = dd.facts[w].r;
    bad[q] = 0;
  }

  // The tests from..to into the slot, which is empty: two halves, so that the diagrams that are joined are of one size
  void tree(const std::vector<u32>& ts, const size_t from, const size_t to, const u32 slot) {
    while (slots.size() <= slot) slots.push_back(new_part(0));
    if (to - from == 1) {
      test(ts[from], slots[slot]);
      return;
    }
    const size_t mid = from + (to - from) / 2;
    tree(ts, from, mid, slot);
    tree(ts, mid, to, slot + 1);
    join(slots[slot], slots[slot + 1]);
  }

  u32 part_of(const u32 g) {
    const auto it = group_part.find(g);
    if (it != group_part.end()) return it->second;
    const u32 p = new_part(unit);
    group_part[g] = p;
    swept.push_back(p);
    return p;
  }

  void tests() {
    const auto& cls = *f.clauses;
    for (const u32 i : sat) if (!true_by(i, true_at[i], unit)) throw Failure{"a clause that unit propagation makes true is not"};
    // The other tests: those of one group of gates together, and those without gates by their variables
    std::map<u32, std::vector<u32>> by_group;
    std::map<std::vector<u32>, std::vector<u32>> by_scope;
    for (const u32 i : main_tests) {
      u32 g = none;
      for (const int l : cls[i]) if (lit[std::abs(l)]) g = find((u32)std::abs(l));
      if (g != none) {
        by_group[g].push_back(i);
        continue;
      }
      std::vector<u32> scope;
      for (const int l : cls[i]) scope.push_back((u32)std::abs(l));
      std::sort(scope.begin(), scope.end());
      scope.erase(std::unique(scope.begin(), scope.end()), scope.end());
      by_scope[scope].push_back(i);
    }
    for (const auto& [g, ts] : by_group) {
      const u32 p = part_of(g);
      tree(ts, 0, ts.size(), 0);
      join(p, slots[0]);
    }
    for (const auto& [scope, ts] : by_scope) {
      const u32 p = new_part(0);
      swept.push_back(p);
      for (const u32 i : ts) test(i, p);
    }
  }

  // The upper function of gate y, from the clauses with its other literal whose forced literals are of gates that have
  // one. It is kept only if it is the function of y where unit propagation does not fail: then y is exact, and a clause
  // with its forced literal can be a test. Other upper functions only make the diagrams large
  void upper(const u32 y) {
    const auto& cls = *f.clauses;
    std::vector<u32> mine;
    for (const u32 i : backs[y]) {
      const auto& c = cls[i];
      bool fits = false;
      for (const int l : c) if (l == -lit[y]) fits = true;
      for (const int l : c) {
        const u32 v = (u32)std::abs(l);
        if (l == lit[y] || (lit[v] == -l && v != y && !known[v])) fits = false;
      }
      if (!fits) continue;
      mine.push_back(i);
    }
    const size_t before = lines.size();
    u32 t = 1;
    for (const u32 i : mine) {
      const auto& c = cls[i];
      bool all = true;
      for (const int l : c) if (lit[std::abs(l)] == l && !exact[std::abs(l)]) all = false;
      if (!all) continue;
      const Sides s = sides(c, -lit[y]);
      const u32 z = dd.op(false, dd.neg(s.body), s.up);
      if (z == 1) continue;
      const u32 w2 = dd.fact(true, t, z);
      if (dd.facts[w2].r == t) continue;
      const std::vector<u32> w = {dd.fact(false, z, s.body), dd.fact(true, z, s.up), w2};
      line("hornUpper", {{"int", str(y)}, {"int", str(i)}, {"list(int)", s.atoms}, {"list(int)", s.ws}, {"int", str(z)},
                         {"list(int)", list_of(w)}});
      t = dd.facts[w2].r;
    }
    const u32 wide = dd.op(false, func[y], out_node);
    const u32 w = dd.fact(true, t, wide);
    if (dd.facts[w].r != t) {
      lines.resize(before);
      return;
    }
    // The same upper function for all: the function of the gate, or unit propagation fails
    if (wide != t) line("hornWiden", {{"int", str(y)}, {"int", str(wide)}, {"int", str(w)}});
    up[y] = wide;
    exact[y] = 1;
    in.stats.exact++;
  }

  // Clause i with forced literals joins its part, if it is true where the part is not bad. With 'tighten': also if it is
  // once the gates of its forced literals have better upper functions; then the part is bad where the clause is a test
  bool hold(const u32 i, const bool tighten) {
    const auto& c = (*f.clauses)[i];
    u32 g = none;
    for (const int l : c) if (lit[std::abs(l)]) g = find((u32)std::abs(l));
    Sides s = sides(c, 0);
    u32 x = 0, p = unit;
    // True anyway, or where unit propagation does not fail: into that part
    if (dd.op(true, s.body, s.lo) != s.body && dd.op(true, s.body, dd.op(false, s.lo, bad[unit])) != s.body) {
      if (!tighten) return false;
      p = part_of(g);
      x = dd.op(true, s.body, dd.neg(s.up));
      if (x != s.body && dd.op(true, s.body, dd.op(false, s.lo, dd.op(false, bad[p], x))) != s.body) return false;
      in.stats.exact_tests++;
    }
    std::vector<u32> w = {dd.fact(true, x, s.up), dd.fact(true, x, s.body), dd.fact(false, bad[p], x)};
    const u32 nb = dd.facts[w[2]].r;
    if (x != s.body) {
      w.push_back(dd.fact(false, s.lo, nb));
      w.push_back(dd.fact(true, s.body, dd.facts[w[3]].r));
    }
    line("hornClause", {{"int", str(i)}, {"list(int)", s.atoms}, {"list(int)", s.ws}, {"int", str(p)}, {"int", str(x)},
                        {"list(int)", list_of(w)}});
    bad[p] = nb;
    return true;
  }

  // The clauses with forced literals that force no gate. First those that are true anyway, then the others, as long as
  // one more joins: a clause can be true only where a later one, as a test, makes the part bad
  void rest() {
    upper_done.assign(f.nvars + 1, 0);
    exact.assign(f.nvars + 1, 0);
    std::vector<u32> left, still;
    for (const u32 i : holds) if (!hold(i, false)) left.push_back(i);
    // The gates that have to be exact: those of the forced literals in these clauses, and in the clauses that show it.
    // In the order of the gates, so that a gate comes after those it reads
    {
      const auto& cls = *f.clauses;
      std::vector<u32> stack;
      auto need = [&](const std::vector<int>& c) {
        for (const int l : c) {
          const u32 v = (u32)std::abs(l);
          if (lit[v] == l && !upper_done[v]) upper_done[v] = 1, stack.push_back(v);
        }
      };
      for (const u32 i : left) need(cls[i]);
      while (!stack.empty()) {
        const u32 y = stack.back();
        stack.pop_back();
        for (const u32 i : backs[y]) need(cls[i]);
        in.stats.work += backs[y].size() + 1;
      }
      for (const u32 y : gates) if (upper_done[y]) upper(y);
    }
    while (!left.empty()) {
      still.clear();
      for (const u32 i : left) if (!hold(i, true)) still.push_back(i);
      if (still.size() == left.size()) {
        throw Failure{"a clause with a forced literal is not covered"};
      }
      left.swap(still);
    }
  }

  // The arguments of a call that are all entries or data of literal()
  static std::vector<UniCert::Arg> call(const std::vector<Address>& xs) { return {xs.begin(), xs.end()}; }

  // horn_at := name horn_at args..; the arguments are forgotten
  void step(const char* name, const std::vector<Address>& args) {
    std::vector<Address> all = {horn_at};
    all.insert(all.end(), args.begin(), args.end());
    const Address next = out.apply(name, call(all));
    out.forget(all);
    horn_at = next;
  }

  Address emit() {
    const u32 n = f.nvars;
    in.stats.steps = dd.at.size() + dd.facts.size();
    in.stats.hidden = in.stats.steps;
    const Address problem = cert.begin();
    begun = true;
    out.library("layers");
    Address formula = -1, implied = -1, determined = -1;
    if (cert.after_start()) {
      implied = out.implied();
      determined = out.determined();
    } else {
      formula = out.apply("formula", {problem});
      implied = out.apply("start", {formula});
    }
    const Address show = out.set(f.shown);
    const Address opt = out.set(f.decided);
    if (formula != -1) determined = out.apply("same", {formula, show});
    {
      std::set<int> gs;
      std::string ls = "[0";
      for (u32 v = 1; v <= n; v++) {
        ls += ',';
        ls += std::to_string(lit[v]);
        if (lit[v]) gs.insert((int)v);
      }
      std::vector<u32> order, place(n + 1, 0);
      for (const u32 y : gates) if (!forcing[y].empty()) {
        place[y] = (u32)order.size();
        order.push_back(y);
      }
      std::string fs = "[[]";
      for (u32 v = 1; v <= n; v++) fs += "," + list_of(forcing[v]);
      const std::vector<Address> args = {implied, show, opt, out.literal("list(int)", ls + "]"), out.set(gs), out.literal("list(list(int))", fs + "]"),
                                         out.literal("list(int)", list_of(order)), out.literal("list(int)", list_of(place))};
      horn_at = out.apply("hornStart", call(args));
      out.forget({args[3], args[4], args[5], args[6], args[7]});
    }
    const size_t chunk = 1u << 20;
    for (size_t from = 2; from < dd.at.size(); from += chunk) {
      const size_t to = std::min(dd.at.size(), from + chunk);
      std::string s = "[";
      for (size_t a = from; a < to; a++) {
        const Node& x = dd.at[a];
        s += a > from ? ",[" : "[";
        add_num(s, (u64)in.var_at[x.level]);
        s += ',';
        add_num(s, x.lo);
        s += ',';
        add_num(s, x.hi);
        s += ']';
      }
      step("hornGrow", {out.literal("list(Node)", s + "]")});
    }
    for (size_t from = 0; from < dd.facts.size(); from += chunk) {
      const size_t to = std::min(dd.facts.size(), from + chunk);
      std::string s = "[";
      for (size_t k = from; k < to; k++) {
        const Fact& x = dd.facts[k];
        s += k > from ? ",[" : "[";
        s += x.both ? "true," : "false,";
        add_num(s, x.a);
        s += ',';
        add_num(s, x.b);
        s += ',';
        add_num(s, x.var);
        s += ',';
        add_num(s, x.r);
        s += ',';
        add_num(s, x.lo);
        s += ',';
        add_num(s, x.hi);
        s += ']';
      }
      step("hornFacts", {out.literal("list(Fact)", s + "]")});
    }
    for (Line& l : lines) {
      std::vector<Address> args;
      for (const auto& [type, value] : l.args) args.push_back(out.literal(type, value));
      step(l.fn, args);
      l.args.clear();
    }
    lines.clear();
    lines.shrink_to_fit();

    // The sweep: all parts with clauses, through the shown variables in the order of the diagrams
    std::vector<u32> order, rank(n + 1, 0), all(n);
    for (const int v : in.var_at) if (in.visible[v]) {
      rank[v] = (u32)order.size();
      order.push_back((u32)v);
    }
    for (u32 v = 1; v <= n; v++) all[v - 1] = v;
    std::vector<u32> ps = {unit};
    ps.insert(ps.end(), swept.begin(), swept.end());
    Address sweep;
    {
      const std::vector<Address> args = {horn_at, out.literal("list(int)", list_of(ps)), out.literal("list(int)", list_of(all)),
                                         out.literal("list(int)", list_of(order)), out.literal("list(int)", list_of(rank))};
      sweep = out.apply("sweepStart", call(args));
      out.forget(args);
    }
    std::vector<u32> data, start = {0}, next_data, next_start;  // the states of a layer: the nodes of state i are data[start[i]..start[i+1])
    data.push_back(out_node);
    for (const u32 p : ps) data.push_back(bad[p]);
    start.push_back((u32)data.size());
    std::vector<u32> index;
    u64 total = 1, peak = 1;
    for (const u32 x : order) {
      const u32 lv = level[x];
      const size_t states = start.size() - 1;
      next_data.clear();
      next_start.assign(1, 0);
      index.assign(std::max<size_t>(64, std::bit_ceil(4 * states + 4)), 0);
      std::string succ = "[";
      for (size_t i = 0; i < states; i++) {
        for (const bool hi : {false, true}) {
          const size_t base = next_data.size();
          bool dead = false;
          u64 h = 0x1234;
          for (u32 k = start[i]; k < start[i + 1] && !dead; k++) {
            const u32 b = dd.below(data[k], lv, hi);
            if (b == 1) dead = true;
            else if (b > 1) {
              next_data.push_back(b);
              h = mix(h, b, 7);
            }
          }
          if (dead) {
            next_data.resize(base);
            continue;
          }
          u32 j = 0;  // 0: a new state, which gets the next place; else the place + 1
          {
            const size_t len = next_data.size() - base;
            size_t p = h & (index.size() - 1);
            for (;; p = (p + 1) & (index.size() - 1)) {
              if (!index[p]) break;
              const u32 q = index[p] - 1;
              if (next_start[q + 1] - next_start[q] == len && std::equal(next_data.begin() + base, next_data.end(), next_data.begin() + next_start[q])) break;
            }
            if (index[p]) {
              j = index[p];
              next_data.resize(base);
            } else {
              if (next_data.size() >= none) throw Failure{"the layers are too large"};
              index[p] = (u32)next_start.size();
              next_start.push_back((u32)next_data.size());
            }
          }
          if (succ.size() > 1) succ += ',';
          add_num(succ, j);
        }
      }
      data.swap(next_data);
      start.swap(next_start);
      const u64 now = start.size() - 1;
      total += now;
      peak = std::max(peak, now);
      if (in.stats.steps + total > in.limits.steps) throw Failure{"the layers are too large"};
      const std::vector<Address> args = {sweep, out.literal("int", str(now)), out.literal("list(int)", succ + "]")};
      sweep = out.apply("sweepStep", call(args));
      out.forget(args);
    }
    in.stats.steps += total;
    in.stats.largest = peak;
    in.stats.last = total;
    in.stats.relations = ps.size();
    Address end = out.apply("sweepEnd", {sweep});
    out.forget({sweep});
    const Address component = out.apply("sweepCount", {end});
    const Address counted = out.apply("whole", {component, determined, problem});
    out.forget({end, component, show, opt});
    return counted;
  }

  const horn_cert::Input& in;
  RouteCert& cert;
  UniCert& out;
  const RouteCert::Formula& f;
  const polarity::Order& o;
  const std::vector<u32>& level;
  bool& begun;
  Diagrams dd;

  std::vector<int> lit;                     // of a hidden variable: its forced literal
  std::vector<u32> func, up;                // of a gate: the nodes of its two functions
  std::vector<u32> gates;                   // in the order in which they get their functions
  std::vector<char> needed, known, upper_done, exact, kind;
  std::vector<u32> head_of, covered_at, true_at, reason_at, sat, pending;
  std::vector<int> fixv;                    // of a shown variable: its literal that is fixed
  u32 out_node = 0;                         // true where unit propagation fails
  std::vector<u32> group;                   // gates that share a clause are in one group
  std::vector<std::vector<u32>> forcing;    // the clauses that give a gate its function
  std::vector<std::vector<u32>> backs;      // of a gate: the clauses with its other literal and no such literal of another
  std::vector<u32> unit_tests, main_tests, holds;
  std::vector<u32> bad;                     // of each part: its node
  std::vector<u32> slots, swept;
  std::map<u32, u32> group_part;
  u32 unit = 0;
  std::vector<Line> lines;
  Address horn_at = -1;
};

}

Address horn_cert::write(const Input& in, bool& begun) {
  Writer w(in, begun);
  return w.run();
}
