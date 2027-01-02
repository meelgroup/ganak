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

#pragma once

#include <algorithm>
#include <cstdint>
#include <random>
#include <vector>

// Tree decomposition from a greedy min-fill elimination order.
//
// The TD library's greedy orders are min-degree, and a min-fill that only
// refreshes the neighbours of the eliminated node, on graphs under 1000 nodes.
// Here the fill-in of every node is kept exact, and ties are broken at random,
// so that several runs give different orders.
namespace GanakInt::minfill {

struct TD {
  std::vector<std::vector<int>> bags; // sorted, none is a subset of its tree neighbour
  std::vector<std::pair<int, int>> edges; // a tree over the bags
  int max_bag = 0;
};

// One run. Gives up (returns false) once a bag would have max_bag_bound nodes
// or more, or once `work` (in 64-bit word operations) goes over work_limit.
// adj: symmetric adjacency lists without loops, nodes 0..adj.size()-1
inline bool run(const std::vector<std::vector<int>>& adj, const uint64_t seed,
    const int max_bag_bound, const int64_t work_limit, int64_t& work, TD& out) {
  const int n = adj.size();
  const int words = (n+63)/64;
  std::vector<uint64_t> rows((size_t)n*words, 0);
  auto row = [&](int v) { return rows.data() + (size_t)v*words; };
  auto has = [&](int v, int x) { return (row(v)[x>>6] >> (x&63)) & 1; };
  for (int v = 0; v < n; v++) for (int x: adj[v]) if (x != v) row(v)[x>>6] |= 1ULL << (x&63);

  std::vector<int> deg(n);
  std::vector<int64_t> fill(n);
  std::vector<uint32_t> prio(n);
  std::vector<int> pos(n, -1);
  std::vector<int> nb, nb2;
  auto neighbours = [&](int v, std::vector<int>& to) {
    to.clear();
    const uint64_t* r = row(v);
    for (int w = 0; w < words; w++) for (uint64_t x = r[w]; x; x &= x-1)
      to.push_back(w*64 + __builtin_ctzll(x));
  };
  // missing edges among the neighbours of v
  auto calc_fill = [&](int v) {
    neighbours(v, nb2);
    const uint64_t* rv = row(v);
    int64_t missing = 0;
    for (int a: nb2) {
      const uint64_t* ra = row(a);
      int common = 0;
      for (int w = 0; w < words; w++) common += __builtin_popcountll(ra[w] & rv[w]);
      missing += (int64_t)nb2.size() - 1 - common;
    }
    work += (int64_t)nb2.size()*words + words;
    deg[v] = nb2.size();
    fill[v] = missing/2;
  };
  std::mt19937 rng(seed);
  for (int v = 0; v < n; v++) { prio[v] = rng(); calc_fill(v); }

  std::vector<std::vector<int>> bag(n);
  for (int step = 0; step < n; step++) {
    if (work > work_limit) return false;
    int v = -1;
    for (int x = 0; x < n; x++) {
      if (pos[x] != -1) continue;
      if (v == -1 || fill[x] < fill[v] || (fill[x] == fill[v] &&
            (deg[x] < deg[v] || (deg[x] == deg[v] && prio[x] < prio[v])))) v = x;
    }
    work += n/8 + 1;
    neighbours(v, nb);
    if ((int)nb.size() + 1 >= max_bag_bound) return false;
    pos[v] = step;
    bag[v] = nb;
    bag[v].push_back(v);

    // Make the neighbours a clique. A new edge a-b is one missing edge less for
    // every common neighbour of a and b outside the clique: its own neighbours
    // do not change. Those inside are recomputed below
    uint64_t* rv = row(v);
    for (int a: nb) row(a)[v>>6] &= ~(1ULL << (v&63));
    for (size_t i = 0; i < nb.size(); i++) for (size_t j = i+1; j < nb.size(); j++) {
      const int a = nb[i], b = nb[j];
      if (has(a, b)) continue;
      const uint64_t* ra = row(a);
      const uint64_t* rb = row(b);
      for (int w = 0; w < words; w++) for (uint64_t x = ra[w] & rb[w] & ~rv[w]; x; x &= x-1)
        fill[w*64 + __builtin_ctzll(x)]--;
      work += words;
      row(a)[b>>6] |= 1ULL << (b&63);
      row(b)[a>>6] |= 1ULL << (a&63);
    }
    for (int w = 0; w < words; w++) rv[w] = 0;
    for (int a: nb) calc_fill(a);
  }

  // The bag of v hangs under the bag of its first eliminated neighbour p. All
  // of v's bag but v is in p's bag, so if p's bag is no larger than that, it is
  // a subset: merge it into v's
  std::vector<int> parent(n, -1), rep(n);
  for (int v = 0; v < n; v++) {
    rep[v] = v;
    for (int x: bag[v]) if (x != v && (parent[v] == -1 || pos[x] < pos[parent[v]])) parent[v] = x;
  }
  auto find = [&](int x) { while (rep[x] != x) x = rep[x] = rep[rep[x]]; return x; };
  std::vector<int> order(n);
  for (int v = 0; v < n; v++) order[pos[v]] = v;
  for (int v: order) {
    const int p = parent[v];
    if (p != -1 && rep[p] == p && bag[p].size() + 1 == bag[v].size()) rep[p] = find(v);
  }

  out = TD();
  std::vector<int> id(n, -1);
  for (int v: order) if (rep[v] == v) {
    id[v] = out.bags.size();
    out.bags.push_back(std::move(bag[v]));
    std::sort(out.bags.back().begin(), out.bags.back().end());
    out.max_bag = std::max<int>(out.max_bag, out.bags.back().size());
  }
  int last_root = -1;
  for (int v: order) {
    const int a = find(v);
    if (parent[v] == -1) {
      // one tree per connected component: chain them
      if (last_root != -1 && id[a] != last_root) out.edges.emplace_back(last_root, id[a]);
      last_root = id[a];
      continue;
    }
    const int b = find(parent[v]);
    if (a != b) out.edges.emplace_back(id[a], id[b]);
  }
  return true;
}

}
