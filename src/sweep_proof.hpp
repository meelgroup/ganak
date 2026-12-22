// Finds a variable order for the sweep rule of counting proofs (lean/Certify/Sweep.lean)
// and runs the sweep with the checker's own states, to know what it will cost there.
#pragma once
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <optional>
#include <ostream>
#include <tuple>
#include <utility>
#include <vector>
#include "grouped_sweep.hpp"

namespace GanakInt::sweep_proof {

struct Limits {
  uint64_t peak = 1u << 20;  // states after one variable
  uint64_t work = 1u << 25;  // states after each variable, summed up
};

struct Result {
  std::vector<int> order;  // variables in no clause are left out
  uint64_t peak = 0;
  uint64_t work = 0;
  unsigned open = 0;       // most clauses open at once
  uint64_t count_low = 0;  // number of models, modulo 2^64
};

class Search {
  int n;
  Limits lim;
  enum Sign { neg, pos, both };
  std::vector<std::vector<int>> cls;                  // variables only
  std::vector<std::vector<std::pair<int, Sign>>> occ; // per variable: clause, sign
  bool empty_clause = false;

  // Two bounds on the states: open clauses, or set variables that share a clause with an unset one.
  template <class Pick> std::vector<int> greedy(Pick&& score) const {
    std::vector<int> todo, order, left(cls.size()), waits(n + 1, 0);
    std::vector<char> set(n + 1, 0);
    for (unsigned c = 0; c < cls.size(); ++c) left[c] = cls[c].size();
    for (int v = 1; v <= n; ++v) if (!occ[v].empty()) todo.push_back(v);
    while (!todo.empty()) {
      auto best = todo.begin();
      std::tuple<int, int, int> best_score;
      for (auto it = todo.begin(); it != todo.end(); ++it) {
        int opens = 0, closes = 0, frees = 0;
        bool stays = false;
        for (auto [c, s] : occ[*it]) {
          const int size = cls[c].size();
          opens += left[c] == size && size > 1;
          if (left[c] == 1) {
            closes += size > 1;
            for (int l : cls[c]) frees += set[l] && waits[l] == 1;
          } else stays = true;
        }
        const auto sc = score(opens, closes, int(stays) - frees);
        if (it == todo.begin() || sc < best_score) { best_score = sc; best = it; }
      }
      const int v = *best;
      todo.erase(best);
      order.push_back(v);
      set[v] = 1;
      for (auto [c, s] : occ[v]) if (--left[c]) ++waits[v];
      for (auto [c, s] : occ[v]) if (!left[c])
        for (int l : cls[c]) if (l != v) --waits[l];
    }
    return order;
  }

  // The order in which --groupedsweep joins its groups of clauses.
  std::vector<int> grouped_order(const std::vector<std::vector<int>>& clauses) const {
    grouped::Factors groups;
    for (const auto& c : clauses) if (!groups.add(c)) return {};
    const auto plan = grouped::plan(groups.factors, n);
    if (!plan) return {};
    std::vector<int> order;
    std::vector<char> seen(n + 1, 0);
    auto add = [&](int v) { if (!seen[v] && !occ[v].empty()) order.push_back(v); seen[v] = 1; };
    for (auto f : plan->order) for (auto v : groups.factors[f].vars) add(v);
    for (int v = 1; v <= n; ++v) add(v);
    return order;
  }

  // An upper bound on the work of an order.
  double bound(const std::vector<int>& order) const {
    std::vector<int> left(cls.size()), waits(n + 1, 0);
    for (unsigned c = 0; c < cls.size(); ++c) left[c] = cls[c].size();
    int open = 0, border = 0;
    double total = 0;
    for (int v : order) {
      for (auto [c, s] : occ[v]) {
        const int size = cls[c].size();
        open += left[c] == size;
        if (--left[c]) { if (!waits[v]++) ++border; }
        else {
          --open;
          for (int l : cls[c]) if (l != v && !--waits[l]) --border;
        }
      }
      total += std::exp2(std::min(open, border));
    }
    return total;
  }

  struct Table {
    unsigned words;
    std::vector<uint64_t> keys, counts;
    std::vector<uint32_t> slots;
    explicit Table(unsigned w) : words(w), slots(64) {}
    size_t size() const { return counts.size(); }
    static uint64_t hash(const uint64_t* k, unsigned words) {
      uint64_t h = 0;
      for (unsigned i = 0; i < words; ++i) {
        h = (h ^ k[i]) * 0x9e3779b97f4a7c15ULL;
        h ^= h >> 32;
      }
      return h;
    }
    size_t find(const uint64_t* k) const {
      size_t s = hash(k, words) & (slots.size() - 1);
      while (slots[s] && !std::equal(k, k + words, &keys[size_t(slots[s] - 1) * words])) s = (s + 1) & (slots.size() - 1);
      return s;
    }
    void add(const uint64_t* k, uint64_t count) {
      size_t s = find(k);
      if (slots[s]) { counts[slots[s] - 1] += count; return; }
      if (size() * 2 >= slots.size()) {
        slots.assign(slots.size() * 2, 0);
        for (size_t i = 0; i < size(); ++i) slots[find(&keys[i * words])] = i + 1;
        s = find(k);
      }
      keys.insert(keys.end(), k, k + words);
      counts.push_back(count);
      slots[s] = size();
    }
    void clear() {
      keys.clear();
      counts.clear();
      std::fill(slots.begin(), slots.end(), 0);
    }
  };

  // A state is the set of open clauses that are satisfied. A clause uses a bit only while open.
  std::optional<Result> sweep(std::vector<int> order, uint64_t max_work) const {
    std::vector<int> left(cls.size()), bit_of(cls.size(), -1), unused;
    for (unsigned c = 0; c < cls.size(); ++c) left[c] = cls[c].size();
    unsigned bits = 0, open = 0;
    Result res;
    struct Touch { int bit; Sign sign; bool last; };
    std::vector<std::vector<Touch>> touched(order.size());
    for (unsigned i = 0; i < order.size(); ++i) {
      std::vector<int> closed;
      for (auto [c, s] : occ[order[i]]) {
        if (bit_of[c] < 0) {
          if (unused.empty()) unused.push_back(bits++);
          bit_of[c] = unused.back();
          unused.pop_back();
          res.open = std::max(res.open, ++open);
        }
        const bool last = !--left[c];
        touched[i].push_back({bit_of[c], s, last});
        if (last) closed.push_back(bit_of[c]);
      }
      open -= closed.size();
      unused.insert(unused.end(), closed.begin(), closed.end());
    }
    const unsigned words = std::max(1u, (bits + 63) / 64);
    Table now(words), next(words);
    std::vector<uint64_t> key(words), sat[2], close(words);
    now.add(key.data(), 1);
    for (unsigned i = 0; i < order.size(); ++i) {
      for (auto& m : sat) m.assign(words, 0);
      close.assign(words, 0);
      for (auto t : touched[i]) {
        const uint64_t mask = uint64_t{1} << (t.bit % 64);
        if (t.sign != pos) sat[0][t.bit / 64] |= mask;
        if (t.sign != neg) sat[1][t.bit / 64] |= mask;
        if (t.last) close[t.bit / 64] |= mask;
      }
      next.clear();
      for (size_t st = 0; st < now.size(); ++st)
        for (const auto& m : sat) {
          bool ok = true;
          for (unsigned w = 0; w < words; ++w) {
            key[w] = now.keys[st * words + w] | m[w];
            ok &= !(close[w] & ~key[w]);
            key[w] &= ~close[w];
          }
          if (ok) next.add(key.data(), now.counts[st]);
        }
      std::swap(now, next);
      res.work += now.size();
      res.peak = std::max<uint64_t>(res.peak, now.size());
      if (now.size() > lim.peak || res.work > max_work) return {};
    }
    for (uint64_t c : now.counts) res.count_low += c;
    const unsigned free = n - order.size();
    res.count_low = free < 64 ? res.count_low << free : 0;
    res.order = std::move(order);
    return res;
  }

public:
  Search(int nvars, const std::vector<std::vector<int>>& clauses, Limits limits = {})
      : n(nvars), lim(limits), occ(nvars + 1) {
    for (const auto& c : clauses) {
      auto& vars = cls.emplace_back();
      for (int l : c) vars.push_back(std::abs(l));
      std::sort(vars.begin(), vars.end());
      vars.erase(std::unique(vars.begin(), vars.end()), vars.end());
      empty_clause |= c.empty();
      for (int v : vars) {
        const bool p = std::find(c.begin(), c.end(), v) != c.end();
        const bool m = std::find(c.begin(), c.end(), -v) != c.end();
        occ[v].push_back({int(cls.size()) - 1, p && m ? both : p ? pos : neg});
      }
    }
  }

  std::optional<Result> find(const std::vector<std::vector<int>>& clauses) const {
    if (empty_clause) return {};
    using Score = std::tuple<int, int, int>;
    std::vector<std::pair<double, std::vector<int>>> tries;
    auto add = [&](std::vector<int> o) {
      const double b = bound(o);
      tries.push_back({b, std::move(o)});
    };
    add(greedy([](int opens, int closes, int border) { return Score{2 * (opens - closes) - closes, border, 0}; }));
    add(greedy([](int opens, int closes, int border) { return Score{border, opens - closes, 0}; }));
    add(greedy([](int opens, int closes, int border) { return Score{opens - 2 * closes, border, 0}; }));
    if (auto o = grouped_order(clauses); !o.empty()) add(std::move(o));
    std::stable_sort(tries.begin(), tries.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    std::optional<Result> best;
    for (auto& [b, order] : tries)
      if (auto r = sweep(std::move(order), best ? best->work - 1 : lim.work)) best = std::move(r);
    return best;
  }
};

inline std::optional<Result> find(int nvars, const std::vector<std::vector<int>>& clauses, Limits lim = {}) {
  return Search(nvars, clauses, lim).find(clauses);
}

inline void write(std::ostream& out, const Result& r) {
  out << 'y';
  for (int v : r.order) out << ' ' << v;
  out << " 0\n";
}

}
