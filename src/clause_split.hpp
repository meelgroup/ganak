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
// Count a connected residual by removing a clause articulation vertex.
//
// Suppose removing clause C splits the residual into variable-disjoint blocks.
// For block i let A_i count its satisfying assignments and U_i those that also
// falsify every literal of C inside the block. Exactly the assignments in the
// second product violate C, so the count is prod(A_i) - prod(U_i). Example:
// (a|b)(b|c)(c|d) split at (b|c) gives 3*3 - 1*1 = 8.
//
// With hidden (projected-away) variables, a counted assignment can have
// extensions that both satisfy and falsify the local part of C. We therefore
// count H_i with the local part of C added as a clause and use U_i = A_i - H_i,
// the assignments for which no extension satisfies it. Hidden variables are
// eliminated by resolution separately for A_i and H_i.
//
// Attempts are bounded per call (max_vars, max_clauses, max_states, max_work)
// and cumulatively by an allowance that grows with the number of decisions;
// on any failure the caller resumes ordinary branching.
#pragma once
#include "frontier.hpp"
#include <gmpxx.h>

namespace GanakInt::clause_split {
using frontier::Clause;
using frontier::Mask;

constexpr unsigned max_vars = 256, max_clauses = 1024;
constexpr unsigned max_states = 2048;
constexpr uint64_t max_work = 262144;

struct Block {
  unsigned vars = 0, counted = 0;
  std::vector<Clause> clauses;
  Clause boundary, second;
};

// Eliminate the existential suffix by resolution before counting the prefix.
// Count once with the local part of the shared clause, once without it.
// Forcing its literals false instead would double count projected assignments
// that have extensions both satisfying and falsifying the shared clause.
inline std::optional<uint64_t> count_block(const Block& block, bool require_hit,
                                           frontier::IntRing& work, unsigned limit) {
  constexpr unsigned cap = frontier::max_sweep_clauses;
  if (block.clauses.size() + require_hit > cap) return {};
  auto clauses = block.clauses;
  if (require_hit) clauses.push_back(block.boundary);
  std::vector<Clause> pos, neg;
  for (unsigned v = block.vars; v > block.counted; --v) {
    const Mask bit = frontier::bit(v-1);
    pos.clear();
    neg.clear();
    unsigned kept = 0;
    for (auto c : clauses) {
      if (c.pos & bit) pos.push_back(c);
      else if (c.neg & bit) neg.push_back(c);
      else clauses[kept++] = c;
    }
    work.work(clauses.size() + pos.size()*neg.size());
    if (work.units > max_work) return {};
    clauses.resize(kept);
    for (auto a : pos) for (auto b : neg) {
      Clause c{(a.pos | b.pos) & ~bit, (a.neg | b.neg) & ~bit};
      if (c.pos & c.neg) continue;
      if (!c.vars()) return 0;
      if (clauses.size() == cap) return {};
      clauses.push_back(c);
    }
  }
  uint64_t peak = 0;
  auto result = frontier::sweep(block.counted, clauses, limit, peak, true, work);
  if (work.units > max_work) return {};
  return result;
}

// Visible assignments per block. A pair of existential witnesses need not
// have a common extension. Keep that case distinct until blocks are joined.
struct PairCounts {
  uint64_t all, first, second, either, both;
};

inline std::optional<PairCounts> query_pair(const Block& block, frontier::IntRing& work,
                                            unsigned limit) {
  Block local = block;
  auto query = [&](Clause fragment) -> std::optional<uint64_t> {
    if (!fragment.vars()) return 0;
    local.boundary = fragment;
    return count_block(local, true, work, limit);
  };
  auto all = count_block(local, false, work, limit);
  if (!all) return {};
  if (!*all) return PairCounts{};
  const auto x = block.boundary, y = block.second;
  auto first = query(x);
  if (!first) return {};
  auto second = query(y);
  if (!second || *first > *all || *second > *all) return {};
  if (!*first || !*second) return PairCounts{*all, *first, *second, *first + *second, 0};

  local.clauses.push_back(x);
  auto both = query(y);
  local.clauses.pop_back();
  if (!both || *both > std::min(*first, *second)) return {};

  // If one hit is determined by the visible prefix, separate hits imply
  // a joint hit. Otherwise query the disjunction of the two fragments.
  uint64_t either = *first + *second - *both;
  const Mask hidden = ~(frontier::bit(block.counted) - 1);
  if ((x.vars() & hidden) && (y.vars() & hidden)) {
    Clause joined{x.pos | y.pos, x.neg | y.neg};
    if (joined.pos & joined.neg) either = *all;
    else {
      auto hit = query(joined);
      if (!hit) return {};
      either = *hit;
    }
  }
  if (either > *all || either < std::max(*first, *second) ||
      either + *both > *first + *second) return {};
  return PairCounts{*all, *first, *second, either, *both};
}

inline mpz_class as_integer(uint64_t x) {
  mpz_class result;
  mpz_import(result.get_mpz_t(), 1, 1, sizeof(x), 0, 0, &x);
  return result;
}

inline std::optional<mpz_class> count_pair(const std::vector<Block>& blocks,
                                          frontier::IntRing& work, unsigned limit) {
  mpz_class total = 1, miss_x = 1, miss_y = 1, neither = 1, conflict = 0;
  for (const auto& block : blocks) {
    auto q = query_pair(block, work, limit);
    if (!q) return {};
    if (!q->all) return 0;
    const auto empty = as_integer(q->all - q->either);
    const auto flexible = as_integer(q->first + q->second - q->either - q->both);
    total *= as_integer(q->all);
    miss_x *= as_integer(q->all - q->first);
    miss_y *= as_integer(q->all - q->second);
    // Exactly one flexible block, with no possible hit in any other block.
    conflict = conflict * empty + neither * flexible;
    neither *= empty;
  }
  return total - miss_x - miss_y + neither - conflict;
}

class Graph {
  // Vertices [0,n) are variables. The remaining vertices are clauses.
  struct Edge { unsigned to; int next; bool positive; };
  unsigned n;
  std::vector<int> head;
  std::vector<Edge> edges;

  void link(unsigned u, unsigned v, bool positive) {
    edges.push_back({v, head[u], positive});
    head[u] = int(edges.size())-1;
  }

  // Low-link DFS rooted at a variable, so every clause has a parent.
  // A child that cannot reach a strict ancestor forms its own block.
  // Minimize the largest block, including the remainder above the cut.
  std::optional<unsigned> separator(std::optional<unsigned> skip = {}) const {
    std::vector<unsigned> seen(head.size()), low(head.size());
    unsigned clock = 0, best_size = n;
    std::optional<unsigned> best;
    auto visit = [&](auto&& self, unsigned u, unsigned parent) -> unsigned {
      seen[u] = low[u] = ++clock;
      unsigned size = u < n, separated = 0, largest = 0;
      for (int i = head[u]; i >= 0; i = edges[i].next) {
        const unsigned v = edges[i].to;
        if (v == parent || v == skip) continue;
        if (seen[v]) {
          low[u] = std::min(low[u], seen[v]);
          continue;
        }
        const unsigned child = self(self, v, u);
        size += child;
        low[u] = std::min(low[u], low[v]);
        if (low[v] >= seen[u]) {
          separated += child;
          largest = std::max(largest, child);
        }
      }
      largest = std::max(largest, n-separated);
      if (u >= n && largest < best_size && largest <= 62 && n-largest >= 3) {
        best = u;
        best_size = largest;
      }
      return size;
    };
    visit(visit, 0, 0);
    if (clock + skip.has_value() != head.size()) return {}; // disconnected or empty clause
    return best;
  }

public:
  Graph(unsigned vars, unsigned clauses) : n(vars), head(n+clauses, -1) {
    edges.reserve(6*clauses);
  }

  bool add(unsigned clause, unsigned var, bool positive) {
    if (edges.size() >= 2*8192 || var >= n || clause >= head.size()-n) return false;
    link(n+clause, var, positive);
    link(var, n+clause, positive);
    return true;
  }

  std::optional<mpz_class> count(unsigned counted, bool& found, frontier::IntRing& work,
                                 unsigned limit = max_states, bool try_pairs = false) const {
    found = false;
    if (!n || n > max_vars || head.size()-n > max_clauses || counted > n || !limit) return {};
    auto cut = separator();
    std::optional<unsigned> other;
    if (!cut && try_pairs) {
      // Removing one candidate makes the other a clause articulation.
      // Limit the extra DFS scans and debit them before counting.
      for (unsigned c = n; c < head.size() && c - n < 16; ++c) {
        work.work(head.size() + edges.size());
        if (work.units > max_work) return {};
        if ((cut = separator(c))) {
          other = c;
          break;
        }
      }
    }
    if (!cut) return {};
    found = true;

    // Label the components without the shared clause, retaining singleton
    // variables. Number local counted variables first, as in the parent.
    std::vector<int> id(head.size(), -1);
    std::vector<unsigned> queue, local(n);
    std::vector<Block> blocks;
    for (unsigned v = 0; v < n; ++v) {
      if (id[v] < 0) {
        id[v] = int(blocks.size());
        blocks.emplace_back();
        queue.assign(1, v);
        for (size_t j = 0; j < queue.size(); ++j) {
          for (int i = head[queue[j]]; i >= 0; i = edges[i].next) {
            unsigned w = edges[i].to;
            if (w == *cut || w == other || id[w] >= 0) continue;
            id[w] = id[v];
            queue.push_back(w);
          }
        }
      }
      auto& b = blocks[id[v]];
      if (b.vars >= 62) return {};
      local[v] = b.vars++;
      b.counted += v < counted;
    }
    for (unsigned c = n; c < head.size(); ++c) {
      Clause clause;
      for (int i = head[c]; i >= 0; i = edges[i].next) {
        const auto& e = edges[i];
        auto& block = blocks[id[e.to]];
        auto& dst = c == *cut ? block.boundary : c == other ? block.second : clause;
        (e.positive ? dst.pos : dst.neg) |= frontier::bit(local[e.to]);
        if (dst.pos & dst.neg) return {};
      }
      if (c == *cut || c == other) continue;
      if (id[c] < 0) return {};
      blocks[id[c]].clauses.push_back(clause);
    }

    if (other) return count_pair(blocks, work, limit);

    mpz_class total = 1, missed = 1, value;
    for (const auto& b : blocks) {
      auto all = count_block(b, false, work, limit);
      if (!all) return {};
      if (!*all) return 0;
      mpz_import(value.get_mpz_t(), 1, 1, sizeof(*all), 0, 0, &*all);
      total *= value;
      if (missed == 0) continue;
      auto hit = count_block(b, true, work, limit);
      if (!hit || *hit > *all) return {};
      const uint64_t miss = *all - *hit;
      mpz_import(value.get_mpz_t(), 1, 1, sizeof(miss), 0, 0, &miss);
      missed *= value;
    }
    return total - missed;
  }
};
}
