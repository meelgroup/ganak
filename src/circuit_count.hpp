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

// Count a CNF that encodes a Boolean circuit with constraints on its signals.
//
// circuit_recover.hpp turns the CNF into gates over leaf variables plus
// constraint clauses; the count is the number of leaf assignments satisfying
// the constraints (times 2 per vanished variable). The leaves split into
// components by the leaf support of the constraints; each component is
// counted by one of:
//  * a BDD of all its constraints, if that stays within the node budget;
//  * a cut: the widest constraints couple blocks of leaves that are each
//    constrained only by narrow constraints. All blocks but the one with most
//    models (Y) are enumerated (X); the coupling constraints see X only
//    through frontier signals (maximal subcircuits over X only). Grouping
//    the X models by their frontier values, the count is the sum over
//    distinct values of multiplicity times the models of one BDD over the
//    frontier signals and Y with the frontier fixed.
// Any component that no method handles makes the whole count decline.
#pragma once

#include <gmpxx.h>

#include <algorithm>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "circuit_bdd.hpp"
#include "circuit_recover.hpp"

namespace GanakInt::circuit {

struct CountLimits {
  size_t bdd_nodes = 2'000'000;         // per BDD
  uint64_t total_nodes = 6'000'000;     // over all BDDs: bounds the time to decline
  uint64_t enum_models = 1ULL << 21;    // enumerated X models per cut
  uint64_t sum_work = 4'000'000'000;    // X model groups times coupling BDD nodes
  uint64_t group_bytes = 1ULL << 29;    // memory for the X model groups
  int cut_sizes = 3;                    // support sizes tried as cut thresholds
};

class CircuitCounter {
 public:
  CircuitCounter(const Circuit& circ, CountLimits lim, int verbosity)
      : c(circ), limits(lim), verb(verbosity) {}

  uint32_t by_bdd = 0, by_cut = 0;  // components counted by each method
  uint32_t bulk_cuts = 0;           // cuts that counted X models in bulk
  uint64_t nodes_used = 0;          // BDD nodes, all attempts

  std::optional<mpz_class> count() {
    index_leaves();
    compute_supports();
    mpz_class total = 1;
    total <<= c.free_vars;
    std::vector<int> uf(L);
    std::iota(uf.begin(), uf.end(), 0);
    std::function<int(int)> find = [&](int x) { return uf[x] == x ? x : uf[x] = find(uf[x]); };
    for (uint32_t k = 0; k < cons.size(); k++) {
      int first = -1;
      for_bits(cons_sup[k], [&](uint32_t i) {
        if (first < 0) first = int(i);
        else uf[find(int(i))] = find(first);
      });
      if (first < 0) return std::nullopt;  // cannot happen: clauses are never empty
    }
    std::map<int, std::vector<uint32_t>> comps;  // root -> constraints
    std::vector<char> constrained(L, 0);
    for (uint32_t k = 0; k < cons.size(); k++) {
      int r = -1;
      for_bits(cons_sup[k], [&](uint32_t i) { constrained[i] = 1; if (r < 0) r = find(int(i)); });
      comps[r].push_back(k);
    }
    for (uint32_t i = 0; i < L; i++)
      if (!constrained[i]) total <<= 1;
    for (const auto& [root, ks] : comps) {
      std::vector<uint32_t> leaves;
      for (uint32_t i = 0; i < L; i++)
        if (find(int(i)) == root) leaves.push_back(i);
      auto r = count_component(leaves, ks);
      if (!r) return std::nullopt;
      total *= *r;
      if (total == 0) break;
    }
    return total;
  }

 private:
  using Bits = std::vector<uint64_t>;
  const Circuit& c;
  CountLimits limits;
  int verb;
  uint32_t L = 0, W = 0;
  std::vector<int> leaf_id;              // var -> leaf index or -1
  std::vector<Bits> sup;                 // var -> leaf support
  std::vector<const Clause*> cons;       // constraint clauses
  std::vector<Bits> cons_sup;

  // A BDD within the per-BDD and the remaining total node budget; spend()
  // charges its nodes once it is no longer extended.
  std::unique_ptr<Bdd> new_bdd(size_t levels, size_t budget) {
    const uint64_t left = limits.total_nodes > nodes_used ? limits.total_nodes - nodes_used : 0;
    return std::make_unique<Bdd>(uint32_t(levels), size_t(std::min<uint64_t>(budget, left)));
  }
  void spend(const Bdd& b) { nodes_used += b.size(); }

  template <typename Fn>
  static void for_bits(const Bits& b, Fn&& fn) {
    for (uint32_t w = 0; w < b.size(); w++)
      for (uint64_t x = b[w]; x; x &= x - 1) fn(w * 64 + uint32_t(__builtin_ctzll(x)));
  }
  static uint32_t popcount(const Bits& b) {
    uint32_t s = 0;
    for (uint64_t x : b) s += uint32_t(__builtin_popcountll(x));
    return s;
  }
  static bool subset(const Bits& a, const Bits& b) {
    for (size_t i = 0; i < a.size(); i++) if (a[i] & ~b[i]) return false;
    return true;
  }
  static bool disjoint(const Bits& a, const Bits& b) {
    for (size_t i = 0; i < a.size(); i++) if (a[i] & b[i]) return false;
    return true;
  }

  void index_leaves() {
    leaf_id.assign(c.n + 1, -1);
    for (int v : c.leaves) leaf_id[v] = int(L++);
    W = (L + 63) / 64;
  }
  void compute_supports() {
    sup.assign(c.n + 1, Bits(W, 0));
    for (int v : c.leaves) sup[v][leaf_id[v] / 64] |= 1ULL << (leaf_id[v] % 64);
    for (const auto& g : c.gates)
      for (int x : g.inputs())
        for (uint32_t w = 0; w < W; w++) sup[g.out][w] |= sup[x][w];
    for (uint32_t ci : c.constraints) {
      cons.push_back(&c.clauses[ci]);
      Bits s(W, 0);
      for (int l : c.clauses[ci])
        for (uint32_t w = 0; w < W; w++) s[w] |= sup[var_of(l)][w];
      cons_sup.push_back(std::move(s));
    }
  }

  // Builds BDDs of signals over variables that have a level (leaves or
  // frontier signals); other variables must be gates.
  struct Builder {
    const Circuit& c;
    Bdd& b;
    std::unordered_map<int, Bdd::Ref> memo;
    // Iterative: circuits can be deeper than the stack.
    Bdd::Ref signal(int v) {
      std::vector<int> st{v};
      while (!st.empty()) {
        const int u = st.back();
        if (memo.count(u)) { st.pop_back(); continue; }
        const Gate& g = c.gates[c.gate_of[u]];
        const size_t pending = st.size();
        for (int x : g.inputs()) if (!memo.count(x)) st.push_back(x);
        if (st.size() > pending) continue;
        st.pop_back();
        Bdd::Ref r;
        if (g.is_and) {
          r = Bdd::True;
          for (int l : g.lits) r = b.land(r, memo_lit(l));
        } else {
          std::vector<Bdd::Ref> in;
          for (int x : g.in) in.push_back(memo.at(x));
          r = table(g, in, int(in.size()) - 1, 0);
        }
        memo[u] = r;
      }
      return memo.at(v);
    }
    Bdd::Ref memo_lit(int l) const { return l > 0 ? memo.at(l) : b.lnot(memo.at(-l)); }
    Bdd::Ref lit(int l) { return l > 0 ? signal(l) : b.lnot(signal(-l)); }
    Bdd::Ref clause(const Clause& cl) {
      Bdd::Ref r = Bdd::False;
      for (int l : cl) r = b.lor(r, lit(l));
      return r;
    }
    Bdd::Ref table(const Gate& g, const std::vector<Bdd::Ref>& in, int j, uint64_t row) {
      if (j < 0) return table_bit(g.table, row) ? Bdd::True : Bdd::False;
      return b.ite(in[j], table(g, in, j - 1, row | (1ULL << j)), table(g, in, j - 1, row));
    }
  };

  // Fan-in DFS order of the leaves (or `stop` variables) below `roots`.
  // Inputs with smaller support go first, so bit-level inputs come before
  // long carry chains and words compared bitwise end up interleaved,
  // independently of the input order in the encoding.
  template <typename Stop>
  void dfs_order(const std::vector<int>& roots, Stop&& stop, std::vector<int>& order,
                 std::vector<char>& seen) const {
    struct Frame { int v; std::vector<int> ins; size_t k; };
    std::vector<Frame> st;
    auto push = [&](int v) {
      seen[v] = 1;
      Frame f{v, {}, 0};
      if (!stop(v)) {
        f.ins = c.gates[c.gate_of[v]].inputs();
        std::stable_sort(f.ins.begin(), f.ins.end(), [&](int a, int b) {
          return popcount(sup[a]) < popcount(sup[b]);
        });
      }
      st.push_back(std::move(f));
    };
    for (int r : roots) {
      if (seen[r]) continue;
      push(r);
      while (!st.empty()) {
        Frame& f = st.back();
        if (stop(f.v)) { order.push_back(f.v); st.pop_back(); continue; }
        if (f.k < f.ins.size()) {
          int x = f.ins[f.k++];
          if (!seen[x]) push(x);
        } else {
          st.pop_back();
        }
      }
    }
  }
  std::vector<int> clause_vars(const std::vector<uint32_t>& ks) const {
    std::vector<int> r;
    for (uint32_t k : ks) for (int l : *cons[k]) r.push_back(var_of(l));
    return r;
  }

  // Variable orders for BDDs of functions below `roots`, with `stop`
  // variables as levels. In ripple arithmetic the depth of a bit below the
  // output tracks its position, so the orders are based on depth: if `side`
  // splits the variables into two words (frontier signals and leaves), the
  // two depth-sorted lists interleaved by rank (the second one both ways);
  // then all variables by depth, fan-in DFS, and by depth reversed.
  // Variables only below more_roots, then `rest`, are appended.
  template <typename Stop>
  std::vector<std::vector<int>> orders_below(const std::vector<int>& roots, Stop&& stop,
                                             const std::vector<int>& more_roots,
                                             const std::vector<int>& rest,
                                             const std::function<bool(int)>& side = {}) const {
    std::vector<int> dfs;
    std::vector<char> seen(c.n + 1, 0);
    dfs_order(roots, stop, dfs, seen);
    dfs_order(more_roots, stop, dfs, seen);
    std::vector<uint32_t> depth(c.n + 1, UINT32_MAX);
    std::vector<int> bfs;
    for (int v : roots) if (depth[v] == UINT32_MAX) { depth[v] = 0; bfs.push_back(v); }
    for (size_t i = 0; i < bfs.size(); i++) {
      if (stop(bfs[i])) continue;
      for (int x : c.gates[c.gate_of[bfs[i]]].inputs())
        if (depth[x] == UINT32_MAX) { depth[x] = depth[bfs[i]] + 1; bfs.push_back(x); }
    }
    // Variables below more_roots only come last either way.
    auto key = [&](int v, bool down) {
      return std::make_pair(depth[v] == UINT32_MAX, down ? int64_t(depth[v]) : -int64_t(depth[v]));
    };
    auto sorted = [&](std::vector<int> o, bool down) {
      std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return key(a, down) < key(b, down); });
      return o;
    };
    std::vector<std::vector<int>> orders;
    if (side) {
      std::vector<int> a, b, tail;
      for (int v : sorted(dfs, true)) {
        if (depth[v] == UINT32_MAX) tail.push_back(v);
        else (side(v) ? a : b).push_back(v);
      }
      if (!a.empty() && !b.empty())
        for (int rev = 0; rev < 2; rev++) {
          if (rev) std::reverse(b.begin(), b.end());
          std::vector<int> o;
          for (size_t i = 0; i < std::max(a.size(), b.size()); i++) {
            if (i < a.size()) o.push_back(a[i]);
            if (i < b.size()) o.push_back(b[i]);
          }
          o.insert(o.end(), tail.begin(), tail.end());
          orders.push_back(std::move(o));
        }
    }
    orders.push_back(sorted(dfs, true));
    orders.push_back(dfs);
    orders.push_back(sorted(dfs, false));
    for (auto& o : orders)
      for (int v : rest) if (!seen[v]) o.push_back(v);
    return orders;
  }

  // BDD of the conjunction of constraints ks over exactly the given leaves;
  // with `extra` clauses, also their conjunction, and the order is then
  // chosen for them.
  struct Block {
    std::vector<int> vars;  // variable of each level
    std::unique_ptr<Bdd> bdd;
    Bdd::Ref root = Bdd::False, extra = Bdd::True;
    mpz_class models;
  };
  std::optional<Block> block_bdd(const std::vector<uint32_t>& leaves, const std::vector<uint32_t>& ks,
                                 const std::vector<Clause>& extra = {}, size_t budget = 0) {
    if (!budget) budget = limits.bdd_nodes;
    auto is_leaf = [&](int v) { return c.gate_of[v] < 0; };
    std::vector<uint32_t> sorted = ks;
    std::sort(sorted.begin(), sorted.end(),
              [&](uint32_t a, uint32_t b) { return popcount(cons_sup[a]) < popcount(cons_sup[b]); });
    std::vector<int> rest;
    for (uint32_t i : leaves) rest.push_back(c.leaves[i]);
    std::vector<std::vector<int>> orders;
    if (extra.empty()) {
      orders.resize(1);
      std::vector<char> seen(c.n + 1, 0);
      dfs_order(clause_vars(sorted), is_leaf, orders[0], seen);
      for (int v : rest) if (!seen[v]) orders[0].push_back(v);
    } else {
      std::vector<int> roots;
      for (const auto& cl : extra) for (int l : cl) roots.push_back(var_of(l));
      orders = orders_below(roots, is_leaf, clause_vars(sorted), rest);
    }
    for (auto& ord : orders) {
      Block blk;
      blk.vars = std::move(ord);
      blk.bdd = new_bdd(blk.vars.size(), budget);
      Builder bld{c, *blk.bdd, {}};
      for (uint32_t i = 0; i < blk.vars.size(); i++) bld.memo[blk.vars[i]] = blk.bdd->var(i);
      for (const auto& cl : extra) blk.extra = blk.bdd->land(blk.extra, bld.clause(cl));
      blk.root = Bdd::True;
      for (uint32_t k : sorted) blk.root = blk.bdd->land(blk.root, bld.clause(*cons[k]));
      spend(*blk.bdd);
      if (blk.bdd->over()) continue;
      blk.models = blk.bdd->count(blk.root);
      return blk;
    }
    return std::nullopt;
  }

  std::optional<mpz_class> count_component(const std::vector<uint32_t>& leaves,
                                           const std::vector<uint32_t>& ks) {
    // A direct BDD within a small budget, then cuts, then the full budget.
    for (size_t budget : {limits.bdd_nodes / 16, size_t(0)}) {
      if (auto b = block_bdd(leaves, ks, {}, budget)) {
        if (verb >= 2)
          std::cout << "c o [circuit] component leaves " << leaves.size() << " constraints "
                    << ks.size() << " by BDD, nodes " << b->bdd->size() << std::endl;
        by_bdd++;
        return b->models;
      }
      if (budget == 0) break;
      // Cuts: the constraints with support at least s, for the largest s.
      std::vector<uint32_t> sizes;
      for (uint32_t q : ks) sizes.push_back(popcount(cons_sup[q]));
      std::sort(sizes.rbegin(), sizes.rend());
      std::vector<uint32_t> distinct = sizes;
      distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
      for (int t = 0; t < std::min(limits.cut_sizes, int(distinct.size())); t++) {
        const int k = int(std::count_if(sizes.begin(), sizes.end(), [&](uint32_t z) { return z >= distinct[t]; }));
        if (k >= int(ks.size())) break;
        if (auto r = count_cut(leaves, ks, k)) { by_cut++; return r; }
      }
    }
    if (verb >= 1)
      std::cout << "c o [circuit] no method for component of " << leaves.size()
                << " leaves, " << ks.size() << " constraints" << std::endl;
    return std::nullopt;
  }

  std::optional<mpz_class> count_cut(const std::vector<uint32_t>& leaves,
                                     const std::vector<uint32_t>& ks, int k) {
    std::vector<uint32_t> order = ks;
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
      return popcount(cons_sup[a]) > popcount(cons_sup[b]);
    });
    const std::vector<uint32_t> wide(order.begin(), order.begin() + k);
    const std::vector<uint32_t> narrow(order.begin() + k, order.end());
    // Blocks of leaves connected by narrow constraints.
    std::unordered_map<uint32_t, uint32_t> pos;
    for (uint32_t i = 0; i < leaves.size(); i++) pos[leaves[i]] = i;
    std::vector<uint32_t> uf(leaves.size());
    std::iota(uf.begin(), uf.end(), 0);
    std::function<uint32_t(uint32_t)> find = [&](uint32_t x) { return uf[x] == x ? x : uf[x] = find(uf[x]); };
    for (uint32_t q : narrow) {
      int first = -1;
      for_bits(cons_sup[q], [&](uint32_t i) {
        if (first < 0) first = int(pos[i]);
        else uf[find(pos[i])] = find(uint32_t(first));
      });
    }
    std::map<uint32_t, std::vector<uint32_t>> bl;
    for (uint32_t i = 0; i < leaves.size(); i++) bl[find(i)].push_back(leaves[i]);
    if (bl.size() < 2) return fail(k, "one block");
    // Count each block; Y is the block with most models.
    struct B { std::vector<uint32_t> leaves, cons; mpz_class models; Bits mask; };
    std::vector<B> blocks;
    for (auto& [r, ls] : bl) {
      B b;
      b.leaves = ls;
      b.mask.assign(W, 0);
      for (uint32_t i : ls) b.mask[i / 64] |= 1ULL << (i % 64);
      blocks.push_back(std::move(b));
    }
    for (uint32_t q : narrow)
      for (auto& b : blocks)
        if (subset(cons_sup[q], b.mask)) { b.cons.push_back(q); break; }
    size_t y = 0;
    for (size_t i = 0; i < blocks.size(); i++) {
      auto bb = block_bdd(blocks[i].leaves, blocks[i].cons);
      if (!bb) return fail(k, "block BDD over budget");
      blocks[i].models = bb->models;
      if (blocks[i].models > blocks[y].models) y = i;
    }
    Bits xmask(W, 0);
    std::vector<uint32_t> xleaves, xcons;
    for (size_t i = 0; i < blocks.size(); i++) {
      if (i == y) continue;
      for (uint32_t w = 0; w < W; w++) xmask[w] |= blocks[i].mask[w];
      xleaves.insert(xleaves.end(), blocks[i].leaves.begin(), blocks[i].leaves.end());
      xcons.insert(xcons.end(), blocks[i].cons.begin(), blocks[i].cons.end());
    }
    const B& Y = blocks[y];
    // Frontier: maximal signals over X only below the coupling constraints.
    std::vector<int> frontier;
    {
      std::vector<char> seen(c.n + 1, 0);
      std::vector<int> st;
      for (uint32_t q : wide) for (int l : *cons[q]) st.push_back(var_of(l));
      while (!st.empty()) {
        int v = st.back();
        st.pop_back();
        if (seen[v]) continue;
        seen[v] = 1;
        if (subset(sup[v], xmask)) frontier.push_back(v);
        else if (!disjoint(sup[v], xmask))
          for (int x : c.gates[c.gate_of[v]].inputs()) st.push_back(x);
      }
    }
    // X models. Those that satisfy every coupling clause through literals
    // over X alone are counted in bulk; only the others are enumerated.
    auto xb = block_bdd(xleaves, xcons);
    if (!xb) return fail(k, "X BDD over budget");
    Bdd::Ref enum_root = xb->root;
    mpz_class bulk = 0;
    if (xb->models > limits.enum_models) {
      std::vector<Clause> xonly;
      for (uint32_t q : wide) {
        Clause a;
        for (int l : *cons[q]) if (subset(sup[var_of(l)], xmask)) a.push_back(l);
        if (a.empty()) return fail(k, "too many X models");
        xonly.push_back(std::move(a));
      }
      xb = block_bdd(xleaves, xcons, xonly);
      if (!xb) return fail(k, "X BDD over budget");
      Bdd& xd = *xb->bdd;
      const Bdd::Ref sat = xd.land(xb->root, xb->extra);
      enum_root = xd.land(xb->root, xd.lnot(xb->extra));
      if (xd.over()) return fail(k, "X BDD over budget");
      if (xd.count(enum_root) > limits.enum_models) return fail(k, "too many X models");
      bulk = xd.count(sat) * Y.models;
      bulk_cuts++;
    }
    // BDD over frontier signals and Y leaves: coupling and Y constraints.
    std::vector<char> is_front(c.n + 1, 0);
    for (int v : frontier) is_front[v] = 1;
    auto stop = [&](int v) { return is_front[v] || c.gate_of[v] < 0; };
    std::vector<int> yleaves;
    for (uint32_t i : Y.leaves) yleaves.push_back(c.leaves[i]);
    const auto orders = orders_below(clause_vars(wide), stop, clause_vars(Y.cons), yleaves,
                                     [&](int v) { return bool(is_front[v]); });
    std::unique_ptr<Bdd> Fp;
    std::vector<int> fvars;
    Bdd::Ref f = Bdd::False;
    for (const auto& ord : orders) {
      Fp = new_bdd(ord.size(), limits.bdd_nodes);
      Builder fb{c, *Fp, {}};
      for (uint32_t i = 0; i < ord.size(); i++) fb.memo[ord[i]] = Fp->var(i);
      f = Bdd::True;
      for (uint32_t q : wide) f = Fp->land(f, fb.clause(*cons[q]));
      for (uint32_t q : Y.cons) f = Fp->land(f, fb.clause(*cons[q]));
      spend(*Fp);
      if (!Fp->over()) { fvars = ord; break; }
    }
    if (fvars.empty()) return fail(k, "coupling BDD over budget");
    const Bdd& F = *Fp;
    std::vector<int> front_level(c.n + 1, -1);
    for (uint32_t i = 0; i < fvars.size(); i++)
      if (is_front[fvars[i]]) front_level[fvars[i]] = int(i);
    // Enumerate the X models, 64 at a time, evaluating the gates below the
    // frontier bit-parallel; group the models by frontier values.
    std::vector<int> cone;  // gates below the frontier, in topological order
    {
      std::vector<char> in_cone(c.gates.size(), 0);
      std::vector<int> st(frontier.begin(), frontier.end());
      while (!st.empty()) {
        int v = st.back();
        st.pop_back();
        if (c.gate_of[v] < 0 || in_cone[c.gate_of[v]]) continue;
        in_cone[c.gate_of[v]] = 1;
        for (int x : c.gates[c.gate_of[v]].inputs()) st.push_back(x);
      }
      for (uint32_t g = 0; g < c.gates.size(); g++) if (in_cone[g]) cone.push_back(int(g));
    }
    std::unordered_map<std::string, uint64_t> groups;
    std::vector<uint64_t> val(c.n + 1, 0);
    uint32_t batch = 0;
    std::string key((frontier.size() + 7) / 8, '\0');  // frontier values, one bit each
    const uint64_t max_groups = limits.group_bytes / (key.size() + 64);  // + hash map overhead
    auto flush = [&]() {
      for (int g : cone) val[c.gates[g].out] = eval64(c.gates[g], val);
      for (uint32_t b = 0; b < batch; b++) {
        std::fill(key.begin(), key.end(), '\0');
        for (size_t i = 0; i < frontier.size(); i++)
          key[i / 8] = char(key[i / 8] | (val[frontier[i]] >> b & 1) << (i % 8));
        groups[key]++;
      }
      for (int v : xb->vars) val[v] = 0;
      batch = 0;
      return groups.size() <= max_groups;
    };
    bool ok = xb->bdd->for_each_model(enum_root, [&](const std::vector<int8_t>& m) {
      for (uint32_t i = 0; i < m.size(); i++) val[xb->vars[i]] |= uint64_t(m[i]) << batch;
      return ++batch < 64 || flush();
    }, limits.enum_models);
    if (!ok || (batch && !flush())) return fail(k, "too many X model groups");
    if (double(groups.size()) * double(F.size()) > double(limits.sum_work))
      return fail(k, "too much summation work");
    // Sum over all frontier values and Y of F times the multiplicity.
    uint32_t ylevels = 0;
    for (int v : fvars) ylevels += !is_front[v];
    const mpz_class total = bulk + (ylevels < 63
        ? sum_groups<uint64_t>(F, f, groups, frontier, front_level)
        : sum_groups<mpz_class>(F, f, groups, frontier, front_level));
    if (verb >= 2)
      std::cout << "c o [circuit] component leaves " << leaves.size() << " by cut " << k
                << ": X models " << xb->models << " (bulk " << (bulk != 0) << ") frontier " << frontier.size()
                << " groups " << groups.size() << " F nodes " << F.size()
                << " Y leaves " << Y.leaves.size() << std::endl;
    return total;
  }

  // Sum over the groups of multiplicity times the number of assignments of
  // the other levels of F with the frontier levels fixed to the group's
  // values. T must hold the total.
  template <typename T>
  static mpz_class sum_groups(const Bdd& F, Bdd::Ref f,
                              const std::unordered_map<std::string, uint64_t>& groups,
                              const std::vector<int>& frontier, const std::vector<int>& front_level) {
    const uint32_t nl = F.num_levels();
    std::vector<int8_t> fixed(nl, -1);
    for (int v : frontier) fixed[front_level[v]] = 0;
    std::vector<uint32_t> free_below(nl + 1, 0);  // free levels in [lv, nl)
    for (uint32_t lv = nl; lv-- > 0;) free_below[lv] = free_below[lv + 1] + (fixed[lv] < 0);
    std::vector<uint32_t> stamp(F.size(), 0);
    std::vector<T> val(F.size());
    uint32_t round = 0;
    // Models of the free levels in [level(r), nl).
    auto rec = [&](auto& self, Bdd::Ref r) -> T {
      if (r <= Bdd::True) return T(r);
      if (stamp[r] == round) return val[r];
      const uint32_t lv = F.level(r);
      auto child = [&](Bdd::Ref ch) -> T {
        return T(self(self, ch) << (free_below[lv + 1] - free_below[F.level(ch)]));
      };
      T res = fixed[lv] >= 0 ? child(fixed[lv] ? F.hi(r) : F.lo(r)) : T(child(F.lo(r)) + child(F.hi(r)));
      stamp[r] = round;
      val[r] = res;
      return res;
    };
    mpz_class total = 0, cnt;
    for (const auto& [k, mult] : groups) {
      for (size_t i = 0; i < frontier.size(); i++) fixed[front_level[frontier[i]]] = int8_t(k[i / 8] >> (i % 8) & 1);
      round++;
      cnt = T(rec(rec, f) << (free_below[0] - free_below[F.level(f)]));
      mpz_addmul_ui(total.get_mpz_t(), cnt.get_mpz_t(), static_cast<unsigned long>(mult));
    }
    return total;
  }

  std::nullopt_t fail(int k, const char* why) const {
    if (verb >= 2) std::cout << "c o [circuit] cut " << k << ": " << why << std::endl;
    return std::nullopt;
  }

  // Gate output for 64 input assignments at once.
  static uint64_t eval64(const Gate& g, const std::vector<uint64_t>& val) {
    if (g.is_and) {
      uint64_t r = ~0ULL;
      for (int l : g.lits) r &= l > 0 ? val[l] : ~val[-l];
      return r;
    }
    if (detail::is_parity(g)) {
      uint64_t r = table_bit(g.table, 0) ? ~0ULL : 0;
      for (int x : g.in) r ^= val[x];
      return r;
    }
    uint64_t r = 0;
    for (uint64_t row = 0; row < (1ULL << g.in.size()); row++) {
      if (!table_bit(g.table, row)) continue;
      uint64_t m = ~0ULL;
      for (size_t j = 0; j < g.in.size(); j++) m &= (row >> j & 1) ? val[g.in[j]] : ~val[g.in[j]];
      r |= m;
    }
    return r;
  }
};

struct Stats {
  uint32_t vars = 0;  // after simplification
  uint32_t gates = 0, leaves = 0, constraints = 0;
  uint32_t by_bdd = 0, by_cut = 0;  // components counted by each method
  uint32_t bulk = 0;                // cuts that counted X models in bulk
  uint64_t nodes = 0;               // BDD nodes, all attempts
  bool recognized = false;
};

// Recognition: there are gates, at least 90% of the clauses are gate
// definitions and few leaves are left. Larger inputs are not even simplified.
constexpr size_t max_clauses = 1'000'000;
constexpr size_t max_leaves = 1024;

// The model count of a CNF over variables 1..n (DIMACS literals) if it
// encodes a circuit with constraints that the methods above can count;
// nullopt otherwise. Fast to decline on CNFs that are not circuits.
inline std::optional<mpz_class> count(uint32_t n, const std::vector<Clause>& clauses, Stats& st,
                                      int verb = 0, const CountLimits& lim = {}) {
  if (clauses.size() > max_clauses) return std::nullopt;
  Circuit c = simplify(n, clauses);
  if (c.unsat) return std::nullopt;  // left to the normal path
  recover_gates(c);
  st.vars = c.n;
  st.gates = uint32_t(c.gates.size());
  st.leaves = uint32_t(c.leaves.size());
  st.constraints = uint32_t(c.constraints.size());
  if (c.gates.empty() || c.constraints.size() * 10 > c.clauses.size() ||
      c.leaves.size() > max_leaves)
    return std::nullopt;
  st.recognized = true;
  reorient_parities(c);
  CircuitCounter cc(c, lim, verb);
  auto r = cc.count();
  st.by_bdd = cc.by_bdd;
  st.by_cut = cc.by_cut;
  st.bulk = cc.bulk_cuts;
  st.nodes = cc.nodes_used;
  return r;
}

}  // namespace GanakInt::circuit
