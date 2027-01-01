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
#include "proof/horn_cert.hpp"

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
      std::vector<int> seen(n + 1, 0);
      for (size_t i = 0; i < cls.size(); i++) {
        for (const int l : cls[i]) {
          const int v = std::abs(l);
          if (v < 1 || v > (int)n) throw Stop{"a variable is out of range"};
          if (seen[v] == l && !limits.horn) throw Stop{"a clause has a literal twice"};
          if (seen[v] == -l) skip[i] = 1;
          seen[v] = l;
        }
        for (const int l : cls[i]) seen[std::abs(l)] = 0;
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
    // With the libraries horn and layers: see horn_cert.hpp
    if (limits.horn) {
      try {
        return horn_cert::write({cert, limits, stats, *order, level, var_at, skip, visible, used}, begun);
      } catch (const horn_cert::Failure& e) {
        throw Stop{e.why};
      }
    }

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

  Address steps_of(const std::vector<Step>& steps, const std::vector<u32>& la, const std::vector<u32>& lb,
                   const std::vector<u32>& lr) {
    std::string s = "[";
    s.reserve(2 + 40 * steps.size());
    for (size_t i = 0; i < steps.size(); i++) {
      const Step& t = steps[i];
      s += i ? ",[" : "[";
      add_num(s, la[t.a]);
      s += ',';
      add_num(s, lb[t.b]);
      s += ',';
      add_num(s, t.level == none ? 0 : var_at[t.level]);
      s += ',';
      add_num(s, lr[t.r]);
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
        int plain = -1;
        if (both) {
          if (a == 0 || b == 0) plain = 0;
          else if (a == 1 && b == 1) plain = 1;
        } else {
          if (a == 1 || b == 1) plain = 1;
          else if (a == 0 && b == 0) plain = 0;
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
