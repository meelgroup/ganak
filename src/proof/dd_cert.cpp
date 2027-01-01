// SPDX-License-Identifier: MIT

#include "dd_cert.hpp"

#include <algorithm>
#include <charconv>
#include <cstdlib>
#include <gmpxx.h>
#include <queue>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

#include "direct_count/polarity/count.hpp"

using namespace GanakInt;
using Address = RouteCert::Address;

namespace {

using u32 = uint32_t;
using u64 = uint64_t;

struct Stop { const char* why; };

constexpr u32 none = UINT32_MAX;

void add_num(std::string& s, const u64 x) {
  char num[24];
  s.append(num, std::to_chars(num, num + sizeof(num), x).ptr);
}

std::string list_of(const std::vector<int>& xs) {
  std::string s = "[";
  for (size_t i = 0; i < xs.size(); i++) {
    if (i > 0) s += ',';
    char num[16];
    s.append(num, std::to_chars(num, num + sizeof(num), xs[i]).ptr);
  }
  return s += ']';
}

u64 mix(const u64 a, const u64 b, const u64 c) {
  u64 x = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x7F4A7C15) * 0xC2B2AE3D27D4EB4FULL ^ (c + 0x165667B1) * 0xFF51AFD7ED558CCDULL;
  x ^= x >> 29;
  x *= 0xBF58476D1CE4E5B9ULL;
  x ^= x >> 32;
  return x;
}

// Reduced ordered diagrams, all in one list: a node comes after the two below it. 0 and 1 are false and true. Nothing is
// ever removed: the limit on the certificate is a limit on this list, too
struct Nodes {
  struct Node { u32 level, lo, hi; };
  std::vector<Node> at;
  std::vector<u32> table;

  Nodes() {
    at.push_back({none, 0, 0});
    at.push_back({none, 1, 1});
    table.assign(1u << 12, 0);
  }
  u32 make(const u32 level, const u32 lo, const u32 hi) {
    if (lo == hi) return lo;
    size_t mask = table.size() - 1;
    size_t p = mix(level, lo, hi) & mask;
    while (table[p]) {
      const Node& x = at[table[p]];
      if (x.level == level && x.lo == lo && x.hi == hi) return table[p];
      p = (p + 1) & mask;
    }
    if (at.size() >= none - 1) throw Stop{"the diagrams are too large"};
    at.push_back({level, lo, hi});
    const u32 r = (u32)at.size() - 1;
    table[p] = r;
    if (2 * at.size() > table.size()) {
      table.assign(2 * table.size(), 0);
      mask = table.size() - 1;
      for (u32 i = 2; i < at.size(); i++) {
        size_t q = mix(at[i].level, at[i].lo, at[i].hi) & mask;
        while (table[q]) q = (q + 1) & mask;
        table[q] = i;
      }
    }
    return r;
  }
};

// The pairs of nodes that one 'and' or 'or' has computed, with the step of each
class Pairs {
public:
  void clear() {
    keys.assign(64, empty);
    values.assign(64, 0);
    used = 0;
  }
  u32* find(const u32 a, const u32 b) {
    const u64 k = key(a, b);
    for (size_t p = mix(a, b, 11) & (keys.size() - 1);; p = (p + 1) & (keys.size() - 1)) {
      if (keys[p] == k) return &values[p];
      if (keys[p] == empty) return nullptr;
    }
  }
  void add(const u32 a, const u32 b, const u32 value) {
    if (2 * (used + 1) > keys.size()) {
      std::vector<u64> old_keys(2 * keys.size(), empty);
      std::vector<u32> old_values(2 * keys.size(), 0);
      old_keys.swap(keys);
      old_values.swap(values);
      for (size_t i = 0; i < old_keys.size(); i++) if (old_keys[i] != empty) put(old_keys[i], old_values[i]);
    }
    put(key(a, b), value);
    used++;
  }

private:
  static constexpr u64 empty = UINT64_MAX;
  static u64 key(const u32 a, const u32 b) { return (u64)a << 32 | b; }
  void put(const u64 k, const u32 value) {
    size_t p = mix(k >> 32, (u32)k, 11) & (keys.size() - 1);
    while (keys[p] != empty) p = (p + 1) & (keys.size() - 1);
    keys[p] = k;
    values[p] = value;
  }
  std::vector<u64> keys;
  std::vector<u32> values;
  size_t used = 0;
};

// As in the library. level none: a plain step
struct Step { u32 a, b, level, r, lo, hi; };
struct Move { u32 a, r, lo, hi; };

// A Relation of the library
struct Relation {
  Address at = -1;
  u32 root = 0;
  std::vector<u32> list;  // its nodes but 0 and 1, ascending: node list[i] has the number i + 2 in the certificate
  std::vector<int> vars;  // ascending
  bool live = true;
};

class Writer {
public:
  Writer(RouteCert& _cert, const dd_cert::Limits& _limits, dd_cert::Stats& _stats)
    : cert(_cert), out(_cert.out), f(_cert.formula()), limits(_limits), stats(_stats) {}

  Address run() {
    const auto& cls = *f.clauses;
    const u32 n = f.nvars;
    std::vector<char> visible(n + 1, 0);
    for (const int v : f.decided) if (v < 1 || v > (int)n) throw Stop{"a variable is out of range"};
    for (const int v : f.shown) {
      if (v < 1 || v > (int)n || !f.decided.count(v)) throw Stop{"a shown variable that the search may not decide"};
      visible[v] = 1;
    }
    if (!cert.after_start() && f.shown != f.decided) throw Stop{"no proof that the shown variables determine the others"};
    if (cls.size() > limits.steps) throw Stop{"the diagrams are too large"};

    // The clauses: a tautology is left out
    std::vector<char> skip(cls.size(), 0);
    std::vector<char> used(n + 1, 0);
    std::vector<std::vector<u32>> with(n + 1);  // the clauses of each hidden variable
    {
      std::vector<int> twice(n + 1, 0);
      for (size_t i = 0; i < cls.size(); i++) {
        for (const int l : cls[i]) {
          const int v = std::abs(l);
          if (v < 1 || v > (int)n) throw Stop{"a variable is out of range"};
          if (twice[v] == l && !limits.horn) throw Stop{"a clause has a literal twice"};
          if (twice[v] == -l) skip[i] = 1;
          twice[v] = l;
        }
        for (const int l : cls[i]) twice[std::abs(l)] = 0;
        stats.work += cls[i].size() + 1;
        if (skip[i]) continue;
        for (const int l : cls[i]) {
          const int v = std::abs(l);
          used[v] = 1;
          if (!visible[v]) with[v].push_back((u32)i);
        }
      }
    }
    if (stats.work > limits.work) throw Stop{"finding the orders takes too long"};

    const auto order = polarity::order(n, cls, visible, limits.work, stats.work);
    if (!order) throw Stop{"not a formula for the polarity counter"};

    horn_order = &*order;
    // The places of the variables in the diagrams. Those that unit propagation fixes are at the top: a diagram then
    // has one test of them. A hidden variable is below the shown ones that it depends on
    {
      std::vector<std::tuple<u64, u64, u32>> keys;
      for (u32 v = 1; v <= n; v++) {
        if (visible[v]) {
          if (order->fixed[v]) keys.emplace_back(0, v, v);
          else if (order->position[v] != none) keys.emplace_back(2 + 2 * (u64)order->position[v], 0, v);
          else keys.emplace_back(4 + 2 * (u64)n, v, v);
        } else if (order->cone[v] != none) keys.emplace_back(3 + 2 * (u64)order->cone[v], order->rank[v], v);
        else keys.emplace_back(1, order->rank[v], v);
      }
      std::sort(keys.begin(), keys.end());
      level.assign(n + 1, none);
      var_at.clear();
      for (const auto& k : keys) {
        level[std::get<2>(k)] = (u32)var_at.size();
        var_at.push_back((int)std::get<2>(k));
      }
    }
    if (limits.horn) return horn(skip, visible, used);

    // The hidden variables, in the order in which they leave
    std::vector<u32> leaving;
    for (u32 v = 1; v <= n; v++) if (!visible[v] && used[v]) leaving.push_back(v);
    std::sort(leaving.begin(), leaving.end(), [&](const u32 a, const u32 b) {
      return order->rank[a] != order->rank[b] ? order->rank[a] > order->rank[b] : a < b;
    });
    stats.work += n;

    const Address problem = cert.begin();
    begun = true;
    out.library("ganak");
    Address formula = -1;
    if (cert.after_start()) {
      implied = out.implied();
      determined = out.determined();
    } else {
      formula = out.apply("formula", {problem});
      implied = out.apply("start", {formula});
    }
    show = out.set(f.shown);
    opt = out.set(f.decided);
    if (formula != -1) determined = out.apply("same", {formula, show});
    yes = out.literal("bool", "true");
    no = out.literal("bool", "false");

    std::vector<char> made(cls.size(), 0);
    std::vector<char> gone(n + 1, 0);
    std::vector<std::vector<u32>> in(n + 1);  // the relations with a hidden variable that has not left
    std::vector<u32> bucket;
    for (const u32 y : leaving) {
      bucket.clear();
      for (const u32 r : in[y]) if (rels[r].live) bucket.push_back(r);
      // A relation that was alone for an earlier variable is here twice
      std::sort(bucket.begin(), bucket.end());
      bucket.erase(std::unique(bucket.begin(), bucket.end()), bucket.end());
      std::vector<u32>().swap(in[y]);
      for (const u32 i : with[y]) if (!made[i]) {
        made[i] = 1;
        bucket.push_back(clause(i));
      }
      std::vector<u32>().swap(with[y]);
      gone[y] = 1;
      if (bucket.empty()) continue;
      u32 r = join(bucket);
      if (tests(rels[r], level[y])) r = without(r, y);
      for (const int v : rels[r].vars) if (!visible[v] && !gone[v]) in[v].push_back(r);
    }

    stats.hidden = stats.steps;

    // What is left has no hidden variable. Those that are true or false first, then the others in the order of their
    // first variables, neighbours first: the diagrams of functions that are far apart share little
    for (size_t i = 0; i < cls.size(); i++) if (!skip[i] && !made[i]) clause((u32)i);
    {
      std::vector<int> rest;
      for (u32 v = 1; v <= n; v++) if (!used[v]) rest.push_back((int)v);
      if (!rest.empty() || rels.empty()) {
        const Address vs = out.literal("list(int)", list_of(rest));
        Relation t;
        t.at = out.apply("ddTrue", {implied, show, opt, vs});
        t.root = 1;
        t.vars = std::move(rest);
        out.forget({vs});
        charge(t.vars.size() + 1);
        rels.push_back(std::move(t));
        stats.relations++;
      }
    }
    std::vector<u32> plain, wide;
    for (u32 r = 0; r < rels.size(); r++) if (rels[r].live) (rels[r].list.empty() ? plain : wide).push_back(r);
    std::stable_sort(wide.begin(), wide.end(), [&](const u32 a, const u32 b) {
      return nodes.at[rels[a].root].level < nodes.at[rels[b].root].level;
    });
    u32 last = none;
    for (const u32 r : plain) last = last == none ? r : conj(last, r);
    if (!wide.empty()) {
      const u32 w = halves(wide, 0, wide.size());
      last = last == none ? w : conj(last, w);
    }

    const Address component = count(rels[last], n);
    const Address counted = out.apply("whole", {component, determined, problem});
    out.forget({rels[last].at, component, show, opt, yes, no});
    return counted;
  }

  bool begun = false;  // there is something to take back

private:
  void charge(const u64 units) {
    if (!charging) return;
    stats.steps += units;
    if (stats.steps > limits.steps) throw Stop{"the diagrams are too large"};
  }

  // In loc: the number in the certificate of each node of the list
  void number(std::vector<u32>& loc, const std::vector<u32>& list) const {
    if (loc.size() < nodes.at.size()) loc.resize(nodes.at.size() + nodes.at.size() / 4 + 16);
    loc[0] = 0;
    loc[1] = 1;
    for (size_t i = 0; i < list.size(); i++) loc[list[i]] = (u32)i + 2;
  }

  // The nodes below this one, ascending
  std::vector<u32> below(const u32 root) {
    std::vector<u32> list;
    if (root < 2) return list;
    if (seen.size() < nodes.at.size()) seen.resize(nodes.at.size() + nodes.at.size() / 4 + 16, 0);
    epoch++;
    std::vector<u32> stack = {root};
    seen[root] = epoch;
    while (!stack.empty()) {
      const u32 a = stack.back();
      stack.pop_back();
      list.push_back(a);
      for (const u32 b : {nodes.at[a].lo, nodes.at[a].hi}) if (b >= 2 && seen[b] != epoch) {
        seen[b] = epoch;
        stack.push_back(b);
      }
    }
    std::sort(list.begin(), list.end());
    stats.largest = std::max<u64>(stats.largest, list.size());
    return list;
  }

  // The diagram as data. loc: the numbers of its nodes
  Address diagram(const std::vector<u32>& list, const std::vector<u32>& loc) {
    charge(list.size() + 1);
    std::string s = "[[0,0,0],[0,0,0]";
    s.reserve(20 + 24 * list.size());
    for (const u32 a : list) {
      const auto& x = nodes.at[a];
      s += ",[";
      add_num(s, var_at[x.level]);
      s += ',';
      add_num(s, loc[x.lo]);
      s += ',';
      add_num(s, loc[x.hi]);
      s += ']';
    }
    s += ']';
    return out.literal("list(Node)", s);
  }

  Address steps_of(const std::vector<Step>& steps, const std::vector<u32>& na, const std::vector<u32>& nb,
                   const std::vector<u32>& nr) {
    std::string s = "[";
    s.reserve(2 + 40 * steps.size());
    for (size_t i = 0; i < steps.size(); i++) {
      const Step& t = steps[i];
      s += i ? ",[" : "[";
      add_num(s, na[t.a]);
      s += ',';
      add_num(s, nb[t.b]);
      s += ',';
      add_num(s, t.level == none ? 0 : var_at[t.level]);
      s += ',';
      add_num(s, nr[t.r]);
      s += ',';
      add_num(s, t.lo);
      s += ',';
      add_num(s, t.hi);
      s += ']';
    }
    s += ']';
    return out.literal("list(Step)", s);
  }

  // The 'and' (both) or the 'or' of two nodes, with a step for each pair of nodes on the way
  u32 apply(const bool both, const u32 ra, const u32 rb, std::vector<Step>& steps) {
    struct Frame { u32 a, b, lo; char state; };
    steps.clear();
    pairs.clear();
    std::vector<Frame> stack;
    stack.push_back({ra, rb, 0, 0});
    u32 ret = 0;  // the step of the pair that was finished last
    while (!stack.empty()) {
      Frame& t = stack.back();
      const u32 a = t.a, b = t.b;
      if (t.state == 0) {
        if (const u32* k = pairs.find(a, b)) {
          ret = *k;
          stack.pop_back();
          continue;
        }
        int64_t plain = -1;
        if (both) {
          if (a == 0 || b == 0) plain = 0;
          else if (a == 1 && b == 1) plain = 1;
        } else {
          if (a == 1 || b == 1) plain = 1;
          else if (a == 0 && b == 0) plain = 0;
        }
        // All diagrams of a Horn are in one list: one node that decides nothing, or twice the same one
        if (plain < 0 && limits.horn) {
          if (a == b) plain = a;
          else if (a < 2) plain = b;
          else if (b < 2) plain = a;
        }
        if (plain >= 0) {
          charge(1);
          ret = (u32)steps.size();
          steps.push_back({a, b, none, (u32)plain, 0, 0});
          pairs.add(a, b, ret);
          stack.pop_back();
          continue;
        }
        const u32 v = std::min(nodes.at[a].level, nodes.at[b].level);
        t.state = 1;
        stack.push_back({nodes.at[a].level == v ? nodes.at[a].lo : a, nodes.at[b].level == v ? nodes.at[b].lo : b, 0, 0});
        continue;
      }
      const u32 v = std::min(nodes.at[a].level, nodes.at[b].level);
      if (t.state == 1) {
        t.lo = ret;
        t.state = 2;
        stack.push_back({nodes.at[a].level == v ? nodes.at[a].hi : a, nodes.at[b].level == v ? nodes.at[b].hi : b, 0, 0});
        continue;
      }
      charge(1);
      const u32 lo = t.lo, hi = ret;
      const u32 r = nodes.make(v, steps[lo].r, steps[hi].r);
      ret = (u32)steps.size();
      steps.push_back({a, b, v, r, lo, hi});
      pairs.add(a, b, ret);
      stack.pop_back();
    }
    return steps.back().r;
  }

  u32 add(Relation&& r) {
    stats.relations++;
    rels.push_back(std::move(r));
    return (u32)rels.size() - 1;
  }

  void drop(const u32 r) {
    out.forget({rels[r].at});
    rels[r].live = false;
    std::vector<u32>().swap(rels[r].list);
    std::vector<int>().swap(rels[r].vars);
  }

  // Clause i, as the library makes it: a chain with the first entry of the order at the top
  u32 clause(const u32 i) {
    const auto& c = (*f.clauses)[i];
    std::vector<int> places(c.size()), inverse(c.size());
    for (size_t k = 0; k < c.size(); k++) places[k] = (int)k;
    std::sort(places.begin(), places.end(), [&](const int a, const int b) { return level[std::abs(c[a])] < level[std::abs(c[b])]; });
    for (size_t k = 0; k < c.size(); k++) inverse[places[k]] = (int)k;
    Relation r;
    u32 root = 0;
    for (size_t k = c.size(); k-- > 0;) {
      const int l = c[places[k]];
      root = l < 0 ? nodes.make(level[-l], 1, root) : nodes.make(level[l], root, 1);
      r.list.push_back(root);
      r.vars.push_back(std::abs(l));
    }
    std::sort(r.vars.begin(), r.vars.end());
    r.root = root;
    charge(c.size() + 1);
    stats.largest = std::max<u64>(stats.largest, r.list.size());
    const Address at = out.literal("int", std::to_string(i));
    const Address o = out.literal("list(int)", list_of(places));
    const Address p = places == inverse ? o : out.literal("list(int)", list_of(inverse));
    r.at = out.apply("ddClause", {implied, show, opt, at, o, p});
    out.forget(p == o ? std::vector<Address>{at, o} : std::vector<Address>{at, o, p});
    return add(std::move(r));
  }

  // Two relations as one. They are not used again
  u32 conj(const u32 x, const u32 y) {
    std::vector<Step> steps;
    Relation r;
    r.root = apply(true, rels[x].root, rels[y].root, steps);
    r.list = below(r.root);
    number(la, rels[x].list);
    number(lb, rels[y].list);
    number(lr, r.list);
    const Address ns = diagram(r.list, lr);
    const Address ss = steps_of(steps, la, lb, lr);
    r.at = out.apply("ddAnd", {rels[x].at, rels[y].at, ns, ss});
    out.forget({ns, ss});
    std::set_union(rels[x].vars.begin(), rels[x].vars.end(), rels[y].vars.begin(), rels[y].vars.end(), std::back_inserter(r.vars));
    stats.work += r.vars.size();
    drop(x);
    drop(y);
    return add(std::move(r));
  }

  // All of them as one: the two smallest first
  u32 join(const std::vector<u32>& rs) {
    using Entry = std::pair<size_t, u32>;
    std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> queue;
    for (const u32 r : rs) queue.emplace(rels[r].list.size(), r);
    while (queue.size() > 1) {
      const u32 x = queue.top().second;
      queue.pop();
      const u32 y = queue.top().second;
      queue.pop();
      const u32 z = conj(x, y);
      queue.emplace(rels[z].list.size(), z);
    }
    return queue.top().second;
  }

  u32 halves(const std::vector<u32>& rs, const size_t from, const size_t to) {
    if (to - from == 1) return rs[from];
    const size_t mid = from + (to - from) / 2;
    const u32 x = halves(rs, from, mid);
    return conj(x, halves(rs, mid, to));
  }

  bool tests(const Relation& r, const u32 lv) {
    stats.work += r.list.size();
    for (const u32 a : r.list) if (nodes.at[a].level == lv) return true;
    return false;
  }

  // The relation with one value of the variable at level lv: a Cofactor of the library
  struct Half { Address at; u32 root; std::vector<u32> list; };
  Half half(const Relation& x, const Address v, const u32 lv, const bool hi) {
    struct Frame { u32 a, lo; char state; };
    std::vector<Move> moves;
    std::vector<u32> done(x.list.size() + 2, none);  // the move of each node of x
    std::vector<Frame> stack;
    stack.push_back({x.root, 0, 0});
    u32 ret = 0;
    while (!stack.empty()) {
      Frame& t = stack.back();
      const u32 a = t.a;
      const auto node = nodes.at[a];
      if (t.state == 0) {
        if (done[la[a]] != none) {
          ret = done[la[a]];
          stack.pop_back();
          continue;
        }
        if (a < 2) {
          charge(1);
          ret = done[la[a]] = (u32)moves.size();
          moves.push_back({a, a, 0, 0});
          stack.pop_back();
          continue;
        }
        t.state = 1;
        if (node.level == lv) {
          t.state = 2;
          stack.push_back({hi ? node.hi : node.lo, 0, 0});
        } else {
          stack.push_back({node.lo, 0, 0});
        }
        continue;
      }
      if (t.state == 1) {
        t.lo = ret;
        t.state = 3;
        stack.push_back({node.hi, 0, 0});
        continue;
      }
      charge(1);
      Move m;
      if (t.state == 2) m = {a, moves[ret].r, ret, ret};
      else m = {a, nodes.make(node.level, moves[t.lo].r, moves[ret].r), t.lo, ret};
      ret = done[la[a]] = (u32)moves.size();
      moves.push_back(m);
      stack.pop_back();
    }
    Half h;
    h.root = moves.back().r;
    h.list = below(h.root);
    number(lr, h.list);
    const Address ns = diagram(h.list, lr);
    std::string s = "[";
    s.reserve(2 + 32 * moves.size());
    for (size_t i = 0; i < moves.size(); i++) {
      const Move& m = moves[i];
      s += i ? ",[" : "[";
      add_num(s, la[m.a]);
      s += ',';
      add_num(s, lr[m.r]);
      s += ',';
      add_num(s, m.lo);
      s += ',';
      add_num(s, m.hi);
      s += ']';
    }
    s += ']';
    const Address ms = out.literal("list(Move)", s);
    h.at = out.apply("ddCofactor", {x.at, v, hi ? yes : no, ns, ms});
    out.forget({ns, ms});
    return h;
  }

  // The relation without the hidden variable y, which is in no other relation: the 'or' of its two halves
  u32 without(const u32 x, const u32 y) {
    stats.taken_out++;
    const Address v = out.literal("int", std::to_string(y));
    number(la, rels[x].list);
    const Half h0 = half(rels[x], v, level[y], false), h1 = half(rels[x], v, level[y], true);
    std::vector<Step> steps;
    Relation r;
    r.root = apply(false, h0.root, h1.root, steps);
    r.list = below(r.root);
    number(la, h0.list);
    number(lb, h1.list);
    number(lr, r.list);
    const Address ns = diagram(r.list, lr);
    const Address ss = steps_of(steps, la, lb, lr);
    r.at = out.apply("ddExists", {rels[x].at, h0.at, h1.at, ns, ss});
    out.forget({ns, ss, h0.at, h1.at, v});
    r.vars = std::move(rels[x].vars);
    drop(x);
    return add(std::move(r));
  }

  // For each node, the number of ways to set the shown variables for which it is true
  Address count(const Relation& x, const u32 n) {
    stats.last = x.list.size();
    u32 size = 0;
    for (const int v : x.vars) size += f.shown.count(v) ? 1 : 0;
    charge((x.list.size() + 2) * (1 + size / 64) + n);
    std::vector<int> rank(n + 1, 0);
    for (u32 v = 1; v <= n; v++) rank[v] = (int)level[v] + 1;
    number(la, x.list);
    std::vector<mpz_class> ways(x.list.size() + 2);
    ways[0] = 0;
    ways[1] = 1;
    ways[1] <<= size;
    std::string s = "[0,";
    s += ways[1].get_str();
    for (size_t i = 0; i < x.list.size(); i++) {
      const auto& node = nodes.at[x.list[i]];
      ways[i + 2] = ways[la[node.lo]] + ways[la[node.hi]];
      ways[i + 2] >>= 1;
      s += ',';
      s += ways[i + 2].get_str();
    }
    s += ']';
    const Address r = out.literal("list(int)", list_of(rank));
    const Address c = out.literal("list(int)", s);
    const Address component = out.apply("ddCount", {x.at, r, c});
    out.forget({r, c});
    return component;
  }

  // ---- With limits.horn: the lines of horn.lib, which has no proof yet. Each hidden variable is a gate with the literal
  // that the polarity counter says is forced, and gets its function from the clauses that force it; each other clause
  // is a test, or has to be true anyway. Everything is computed twice: the first time for the nodes, which the
  // certificate has before all else, the second time for the steps.

  std::string steps_text(const std::vector<Step>& steps) const {
    std::string s = "[";
    s.reserve(2 + 40 * steps.size());
    for (size_t i = 0; i < steps.size(); i++) {
      const Step& t = steps[i];
      s += i ? ",[" : "[";
      add_num(s, t.a);
      s += ',';
      add_num(s, t.b);
      s += ',';
      add_num(s, t.level == none ? 0 : var_at[t.level]);
      s += ',';
      add_num(s, t.r);
      s += ',';
      add_num(s, t.lo);
      s += ',';
      add_num(s, t.hi);
      s += ']';
    }
    return s += ']';
  }

  struct Sides { u32 body, head, others; };
  // As 'sides' of the library. atoms, walks: its data, if wanted
  Sides sides(const std::vector<int>& c, const u32 y, std::string* atoms, std::string* walks) {
    u32 body = 1, head = 0, others = 0;
    bool first = true;
    auto walk = [&] {
      if (!walks) return;
      if (!first) *walks += ',';
      first = false;
      *walks += steps_text(trail);
    };
    if (atoms) *atoms = "[", *walks = "[";
    for (size_t t = 0; t < c.size(); t++) {
      const int l = c[t];
      const u32 v = (u32)std::abs(l);
      u32 x = 0;
      bool is_head = false;
      if (!lit[v]) x = nodes.make(level[v], l > 0 ? 1 : 0, l > 0 ? 0 : 1);
      else if (lit[v] == l) {
        is_head = true;
        if (v != y) {
          others++;
          if (head == 0) head = func[v];
          else {
            head = apply(false, head, func[v], trail);
            walk();
          }
        }
      } else x = func[v];
      if (atoms) {
        if (t) *atoms += ',';
        add_num(*atoms, lit[v] ? 0 : x);
      }
      if (!is_head) {
        if (body == 1) body = x;
        else {
          body = apply(true, body, x, trail);
          walk();
        }
      }
    }
    if (atoms) *atoms += ']', *walks += ']';
    charge(c.size() + 1);
    return {body, head, others};
  }

  // horn_at := name horn_at args..; the arguments are forgotten
  void step(const char* name, const std::vector<Address>& args) {
    std::vector<Address> all = {horn_at};
    all.insert(all.end(), args.begin(), args.end());
    const Address next = out.apply(name, std::vector<UniCert::Arg>(all.begin(), all.end()));
    all[0] = horn_at;
    out.forget(all);
    horn_at = next;
  }
  Address num(const u64 x) {
    std::string s;
    add_num(s, x);
    return out.literal("int", s);
  }

  void horn_clause(const u32 i, const u32 part, const std::string& atoms, const std::string& walks, const std::string& last) {
    step("hornClause", {num(i), out.literal("list(int)", atoms), out.literal("list(list(Step))", walks), num(part),
                        out.literal("list(list(Step))", last)});
  }

  bool is_exact(const u32 v) const { return exact_ok[v] == 1 || exact_ok[v] == 3; }

  // 'not' of a node. Its steps are not needed: the library is only told the result
  u32 negate(const u32 a) {
    if (a < 2) return 1 - a;
    const std::vector<u32> list = below(a);
    number(lb, list);
    std::vector<u32> neg = {1, 0};
    neg.resize(list.size() + 2);
    for (size_t i = 0; i < list.size(); i++) {
      const auto x = nodes.at[list[i]];
      neg[i + 2] = nodes.make(x.level, neg[lb[x.lo]], neg[lb[x.hi]]);
    }
    charge(list.size());
    return neg.back();
  }

  // As 'upper' of the library: the node of a clause with the other literal of gate y, without that literal
  u32 upper(const std::vector<int>& c, const u32 y, std::string* atoms, std::string* walks) {
    u32 r = 0;
    bool first = true;
    if (atoms) *atoms = "[", *walks = "[";
    for (size_t t = 0; t < c.size(); t++) {
      const int l = c[t];
      const u32 v = (u32)std::abs(l);
      u32 x = 0;
      auto walk = [&] {
        if (!walks) return;
        if (!first) *walks += ',';
        first = false;
        *walks += steps_text(trail);
      };
      if (v != y) {
        if (!lit[v]) x = nodes.make(level[v], l > 0 ? 0 : 1, l > 0 ? 1 : 0);
        else if (lit[v] == l) x = func[v];
        else {
          // The other literal of a gate: true only where its function is false
          x = negate(func[v]);
          apply(false, x, func[v], trail);
          walk();
        }
      }
      if (atoms) {
        if (t) *atoms += ',';
        add_num(*atoms, v == y || lit[v] == l ? 0 : x);
      }
      if (v == y) continue;
      if (r == 0) r = x;
      else {
        r = apply(false, r, x, trail);
        walk();
      }
    }
    if (atoms) *atoms += ']', *walks += ']';
    charge(c.size() + 1);
    return r;
  }

  // Gate y is exact, by the clauses of exact_cls[y]? 1: yes, 3: where part 1 is not bad, 2: no. With emit, the line
  char exact(const u32 y, const u32 unit_bad, const bool emit) {
    const auto& cls = *f.clauses;
    std::string atoms, walks, a_all = "[", w_all = "[", ands = "[", list = "[";
    u32 t = 1;
    const auto& mine = exact_cls[y];
    for (size_t k = 0; k < mine.size(); k++) {
      const u32 r = upper(cls[mine[k]], y, emit ? &atoms : nullptr, emit ? &walks : nullptr);
      if (emit && k) a_all += ',', w_all += ',', ands += ',', list += ',';
      if (t == 1) {
        t = r;
        if (emit) ands += "[]";
      } else {
        t = apply(true, t, r, trail);
        if (emit) ands += steps_text(trail);
      }
      if (emit) a_all += atoms, w_all += walks, add_num(list, mine[k]);
    }
    std::string last = "[[],[]]";
    char how = 1;
    if (emit) how = exact_ok[y];
    else if (t != func[y] && apply(true, t, func[y], trail) != t) how = unit_bad ? 3 : 2;
    if (how == 1 && emit && t != func[y]) {
      apply(true, t, func[y], trail);
      last = "[[]," + steps_text(trail) + "]";
    }
    if (how == 3) {
      const u32 m = apply(false, func[y], unit_bad, trail);
      if (emit) last = "[" + steps_text(trail) + ",";
      if (t != m && apply(true, t, m, trail) != t) return 2;
      if (emit) last += (t != m ? steps_text(trail) : std::string("[]")) + "]";
    }
    if (emit)
      step("hornExact", {num(y), out.literal("list(int)", list + "]"), out.literal("list(list(int))", a_all + "]"),
                         out.literal("list(list(list(Step)))", w_all + "]"), out.literal("list(list(Step))", ands + "]"),
                         num(how == 3 ? 1 : 0), out.literal("list(list(Step))", last)});
    return how;
  }

  // Clause i as a test with forced literals of exact gates: the node of its body without its head. With emit, it joins
  // the empty part 'slot'
  u32 exact_test(const u32 i, const u32 slot, const bool emit) {
    const auto& cls = *f.clauses;
    std::string atoms, walks;
    const Sides s = sides(cls[i], 0, emit ? &atoms : nullptr, emit ? &walks : nullptr);
    const u32 x = emit ? body_of[i] : apply(true, s.body, negate(s.head), trail);
    std::string last = "[";
    bool ok = apply(true, x, s.head, trail) == 0;
    if (emit) last += steps_text(trail) + ",";
    ok = ok && apply(true, x, s.body, trail) == x;
    if (emit) last += steps_text(trail) + ",";
    const u32 m = apply(false, s.head, x, trail);
    if (emit) last += steps_text(trail) + ",";
    ok = ok && apply(true, s.body, m, trail) == s.body;
    if (!ok) throw Stop{"a test with forced literals went wrong"};
    if (emit) {
      last += steps_text(trail) + "]";
      step("hornTest", {num(i), out.literal("list(int)", atoms), out.literal("list(list(Step))", walks), num(slot), num(x),
                        out.literal("list(list(Step))", last)});
    }
    return x;
  }

  // The tests from..to join the part 'slot', which is empty; the parts after it are empty before and after
  u32 tree(const std::vector<u32>& tests, const size_t from, const size_t to, const u32 slot, const bool emit) {
    const auto& cls = *f.clauses;
    if (to - from == 1) {
      const u32 i = tests[from];
      if (!emit) return body_of[i];
      if (kind[i] == 3) return exact_test(i, slot, true);
      std::string atoms, walks;
      const Sides s = sides(cls[i], 0, &atoms, &walks);
      horn_clause(i, slot, atoms, walks, "[]");
      return s.body;
    }
    const size_t mid = from + (to - from) / 2;
    const u32 a = tree(tests, from, mid, slot, emit);
    const u32 b = tree(tests, mid, to, slot + 1, emit);
    std::vector<Step> st;
    const u32 r = apply(false, a, b, st);
    if (emit) step("hornJoin", {num(slot), num(slot + 1), out.literal("list(Step)", steps_text(st))});
    return r;
  }

  // One round: without emit, the nodes and the kinds of the clauses; with emit, the lines. Returns the bad node of all
  u32 horn_round(const bool emit) {
    const auto& cls = *f.clauses;
    std::string atoms, walks, a_all, w_all, ors, list;
    for (const u32 y : gates) {
      u32 u = 0;
      a_all = "[", w_all = "[", ors = "[", list = "[";
      for (size_t k = 0; k < forcing[y].size(); k++) {
        const u32 i = forcing[y][k];
        const Sides s = sides(cls[i], y, emit ? &atoms : nullptr, emit ? &walks : nullptr);
        if (emit && k) a_all += ',', w_all += ',', ors += ',', list += ',';
        if (u == 0) {
          u = s.body;
          if (emit) ors += "[]";
        } else {
          u = apply(false, u, s.body, trail);
          if (emit) ors += steps_text(trail);
        }
        if (emit) a_all += atoms, w_all += walks, add_num(list, i);
      }
      func[y] = u;
      if (emit)
        step("hornForce", {num(y), out.literal("list(int)", list + "]"), out.literal("list(list(int))", a_all + "]"),
                           out.literal("list(list(list(Step)))", w_all + "]"), out.literal("list(list(Step))", ors + "]"),
                           num(0)});
    }
    // Part 1: the tests that unit propagation makes true
    u32 bad = 0;
    for (const u32 i : unit_tests) {
      const Sides s = sides(cls[i], 0, emit ? &atoms : nullptr, emit ? &walks : nullptr);
      std::string last = "[]";
      if (bad == 0) bad = s.body;
      else {
        bad = apply(false, bad, s.body, trail);
        if (emit) last = "[" + steps_text(trail) + "]";
      }
      if (emit) horn_clause(i, 1, atoms, walks, last);
    }
    // Clauses with a forced literal that force nothing: true anyway (part 0), or where no unit test fails (part 1)
    auto hold = [&](const u32 i, const u32 part, const u32 part_bad) {
      const Sides s = sides(cls[i], 0, emit ? &atoms : nullptr, emit ? &walks : nullptr);
      std::string last = "[[],";
      u32 m = s.head;
      if (part_bad != 0) {
        m = apply(false, s.head, part_bad, trail);
        if (emit) last = "[" + steps_text(trail) + ",";
      }
      const bool ok = apply(true, s.body, m, trail) == s.body;
      if (emit) {
        if (!ok) throw Stop{"the second round differs from the first"};
        horn_clause(i, part, atoms, walks, last + steps_text(trail) + "]");
      }
      return ok;
    };
    for (const u32 i : holds) {
      if (!emit) kind[i] = hold(i, 0, 0) ? 0 : bad != 0 && hold(i, 1, bad) ? 1 : 4;
      else if (kind[i] == 0) hold(i, 0, 0);
      else if (kind[i] == 1) hold(i, 1, bad);
    }
    // The others are tests, if the gates of their forced literals are exact. Which gates need to be: those, and the
    // gates of the forced literals in the clauses that show it
    if (!emit) {
      std::vector<char> needed(f.nvars + 1, 0);
      std::vector<u32> stack;
      auto need = [&](const std::vector<int>& c) {
        for (const int l : c) {
          const u32 v = (u32)std::abs(l);
          if (lit[v] == l && !needed[v]) needed[v] = 1, stack.push_back(v);
        }
      };
      for (const u32 i : holds) if (kind[i] == 4) need(cls[i]);
      while (!stack.empty()) {
        const u32 y = stack.back();
        stack.pop_back();
        for (const u32 i : backs[y]) need(cls[i]);
        stats.work += backs[y].size() + 1;
      }
      for (const u32 y : gates) if (needed[y]) {
        auto& mine = exact_cls[y];
        for (const u32 i : backs[y]) {
          bool all = true;
          for (const int l : cls[i]) if (lit[std::abs(l)] == l && !is_exact(std::abs(l))) all = false;
          if (all) mine.push_back(i);
        }
        exact_ok[y] = exact(y, bad, false);
        stats.exact += is_exact(y);
      }
      for (const u32 i : holds) if (kind[i] == 4) {
        bool all = true;
        for (const int l : cls[i]) if (lit[std::abs(l)] == l && !is_exact(std::abs(l))) all = false;
        kind[i] = all ? 3 : 2;
        if (all) {
          body_of[i] = exact_test(i, 0, false);
          main_tests.push_back(i);
          stats.exact_tests++;
        }
      }
    } else {
      for (const u32 y : gates) if (is_exact(y)) exact(y, bad, true);
    }
    // The other tests, from part 2 on
    if (!emit) {
      for (const u32 i : main_tests) if (kind[i] != 3) body_of[i] = sides(cls[i], 0, nullptr, nullptr).body;
      std::stable_sort(main_tests.begin(), main_tests.end(), [&](const u32 a, const u32 b) {
        return nodes.at[body_of[a]].level < nodes.at[body_of[b]].level;
      });
    }
    if (!emit) stats.hidden = stats.steps;  // until here, all is for the gates
    u32 rest = 0;
    if (!main_tests.empty()) rest = tree(main_tests, 0, main_tests.size(), 2, emit);
    if (!main_tests.empty()) {
      std::vector<Step> st;
      bad = apply(false, bad, rest, st);
      if (emit) step("hornJoin", {num(1), num(2), out.literal("list(Step)", steps_text(st))});
    }
    for (const u32 i : holds) if (kind[i] == 2) {
      if (!hold(i, 1, bad)) throw Stop{"a gate is used both ways"};
      if (!emit) stats.relative++;
    }
    if (emit) {
      std::vector<Step> st;
      apply(false, bad, 0, st);
      step("hornJoin", {num(1), num(0), out.literal("list(Step)", steps_text(st))});
    }
    return bad;
  }

  Address horn(const std::vector<char>& skip, const std::vector<char>& visible, const std::vector<char>& used) {
    const auto& cls = *f.clauses;
    const u32 n = f.nvars;
    const auto& o = *horn_order;
    lit.assign(n + 1, 0);
    func.assign(n + 1, 0);
    for (u32 v = 1; v <= n; v++) if (!visible[v]) {
      lit[v] = o.forced[v];
      if (used[v]) gates.push_back(v);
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
    exact_cls.assign(n + 1, {});
    exact_ok.assign(n + 1, 0);
    kind.assign(cls.size(), 0);
    body_of.assign(cls.size(), 0);
    for (size_t i = 0; i < cls.size(); i++) {
      if (skip[i]) continue;
      u32 heads = 0, head = 0, latest = 0, others = 0, other = 0;
      bool made_true = false;
      for (const int l : cls[i]) {
        const u32 v = (u32)std::abs(l);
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
      if (heads == 0) (made_true ? unit_tests : main_tests).push_back((u32)i);
      else if (heads == 1 && latest < place[head] && !made_true) forcing[head].push_back((u32)i);
      else holds.push_back((u32)i);
    }
    stats.work += cls.size() + n;
    stats.taken_out = gates.size();

    horn_round(false);
    charge(nodes.at.size());

    const Address problem = cert.begin();
    begun = true;
    out.library("horn");
    Address formula = -1;
    if (cert.after_start()) {
      implied = out.implied();
      determined = out.determined();
    } else {
      formula = out.apply("formula", {problem});
      implied = out.apply("start", {formula});
    }
    show = out.set(f.shown);
    opt = out.set(f.decided);
    if (formula != -1) determined = out.apply("same", {formula, show});
    {
      const Address l = out.literal("list(int)", list_of(lit));
      horn_at = out.apply("hornStart", {implied, show, opt, l});
      out.forget({l});
    }
    // All nodes, then the parts: 0 for the gates, 1 for what unit propagation does, and those of the tree of tests
    for (size_t from = 2; from < nodes.at.size();) {
      const size_t to = std::min(nodes.at.size(), from + (1u << 20));
      std::string s = "[";
      for (size_t a = from; a < to; a++) {
        const auto& x = nodes.at[a];
        s += a > from ? ",[" : "[";
        add_num(s, var_at[x.level]);
        s += ',';
        add_num(s, x.lo);
        s += ',';
        add_num(s, x.hi);
        s += ']';
      }
      s += ']';
      step("hornGrow", {out.literal("list(Node)", s)});
      from = to;
    }
    u32 depth = 2;
    for (size_t k = main_tests.size(); k > 1; k = (k + 1) / 2) depth++;
    for (u32 k = 0; k < depth + 1; k++) step("hornPart", {});
    charging = false;
    const size_t before = nodes.at.size();
    const u32 bad = horn_round(true);
    if (nodes.at.size() != before) throw Stop{"the second round differs from the first"};

    // The relation: the same diagram with 0 and 1 the other way round, and its count
    const std::vector<u32> below_bad = below(bad);
    stats.last = below_bad.size();
    stats.relations = 1;
    number(la, below_bad);
    auto other = [&](const u32 a) { return a < 2 ? 1 - a : la[a]; };
    std::string ns = "[[0,0,0],[0,0,0]", ms = bad == 0 ? "[[0,1,0,0]" : "[[0,1,0,0],[1,0,0,0]";
    u32 size = 0;
    for (u32 v = 1; v <= n; v++) size += f.shown.count((int)v) ? 1 : 0;
    std::vector<mpz_class> ways(below_bad.size() + 2);
    ways[0] = 0;
    ways[1] = 1;
    ways[1] <<= size;
    std::string cs = "[0," + ways[1].get_str();
    for (size_t i = 0; i < below_bad.size(); i++) {
      const u32 a = below_bad[i];
      const auto& x = nodes.at[a];
      ns += ",[";
      add_num(ns, var_at[x.level]);
      ns += ',';
      add_num(ns, other(x.lo));
      ns += ',';
      add_num(ns, other(x.hi));
      ns += ']';
      ms += ",[";
      add_num(ms, a);
      ms += ',';
      add_num(ms, i + 2);
      ms += ',';
      add_num(ms, la[x.lo]);
      ms += ',';
      add_num(ms, la[x.hi]);
      ms += ']';
      ways[i + 2] = ways[la[x.lo]] + ways[la[x.hi]];
      ways[i + 2] >>= 1;
      cs += ',';
      cs += mpz_class(ways[1] - ways[i + 2]).get_str();
    }
    std::vector<int> all(n), rank(n + 1, 0);
    for (u32 v = 1; v <= n; v++) all[v - 1] = (int)v, rank[v] = (int)level[v] + 1;
    const Address relation = out.apply("hornRelation", {horn_at, num(1), out.literal("list(int)", list_of(all)),
      out.literal("list(Node)", ns + "]"), out.literal("list(Move)", ms + "]")});
    out.forget({horn_at});
    const Address r = out.literal("list(int)", list_of(rank));
    const Address c = out.literal("list(int)", cs + "]");
    const Address component = out.apply("ddCount", {relation, r, c});
    const Address counted = out.apply("whole", {component, determined, problem});
    out.forget({r, c, relation, component, show, opt});
    return counted;
  }

  const polarity::Order* horn_order = nullptr;
  std::vector<int> lit;                      // of a hidden variable: its forced literal
  std::vector<u32> func;                     // of a gate: the node of its function
  std::vector<u32> gates;                    // in the order in which they get their functions
  std::vector<std::vector<u32>> forcing;     // the clauses that give a gate its function
  std::vector<u32> unit_tests, main_tests, holds, body_of;
  std::vector<char> kind;                    // of a clause in holds: the part it joins; 3: a test with forced literals
  std::vector<std::vector<u32>> backs;       // of a gate: the clauses with its other literal and no such literal of another
  std::vector<std::vector<u32>> exact_cls;   // of a gate: those that show that it is exact
  std::vector<char> exact_ok;                // of a gate: 1 exact, 3 exact where part 1 is not bad, 2 not
  std::vector<Step> trail;
  Address horn_at = -1;
  bool charging = true;

  RouteCert& cert;
  UniCert& out;
  const RouteCert::Formula& f;
  const dd_cert::Limits& limits;
  dd_cert::Stats& stats;

  Address implied = -1, determined = -1, show = -1, opt = -1, yes = -1, no = -1;
  Nodes nodes;
  Pairs pairs;
  std::vector<u32> level;   // of each variable in the diagrams, 0 is the top
  std::vector<int> var_at;
  std::vector<Relation> rels;
  std::vector<u32> la, lb, lr;  // numbers of nodes in the certificate, for the diagrams of one call
  std::vector<u32> seen;
  u32 epoch = 0;
};

}

std::optional<Address> dd_cert::prove(RouteCert& cert, const Limits& limits, Stats& stats) {
  stats = {};
  if (!cert.formula().clauses) {
    stats.why = "the problem is not known";
    return std::nullopt;
  }
  Writer w(cert, limits, stats);
  try {
    return w.run();
  } catch (const Stop& s) {
    stats.why = s.why;
  } catch (const std::bad_alloc&) {
    stats.why = "out of memory";
  }
  if (w.begun) cert.cancel();
  return std::nullopt;
}
