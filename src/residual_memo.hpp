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
#include <array>
#include <bit>
#include "frontier.hpp"
#include <cstdio>
#include <algorithm>
#include <vector>
namespace GanakInt::frontier {
// Only used for unweighted, fully counted residuals of at most 62 variables.
// Every key is a full CNF under a signed permutation. Ties in the ordering
// can cause misses but cannot identify nonisomorphic formulas.
struct ResidualMemo {
  using Key = std::vector<std::pair<uint64_t, uint64_t>>;
  struct Entry {
    Key key;
    uint64_t value = 0;
  };
  static constexpr unsigned index_bits = 13;
  std::array<Entry, 1U << index_bits> table;
  uint64_t probes = 0, hits = 0, skipped = 0, recent = 0;
  unsigned pause = 0;
  // Back off after a block with fewer than 32 hits per 1024 probes.
  bool sample() {
    if (pause) {
      --pause;
      ++skipped;
      return false;
    }
    ++probes;
    return true;
  }
  bool lookup(const Entry &entry, const Key &key) {
    const bool match = entry.key == key;
    if (match) {
      ++hits;
      ++recent;
    }
    if (probes % 1024 == 0) {
      if (recent < 32)
        pause = 16384;
      recent = 0;
    }
    if (probes >= 1024 && std::has_single_bit(probes))
      report();
    return match;
  }
  static Key encode(unsigned n, const std::vector<Clause> &clauses) {
    uint64_t pos[62] = {}, neg[62] = {}, flip = 0, label[62] = {};
    unsigned order[62] = {};
    // Refine signed incidence colors. Mixing only chooses the bijection.
    // The full relabeled formula below is the actual equality test.
    auto mix = [](uint64_t x) {
      x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
      x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
      return x ^ (x >> 31);
    };
    for (unsigned round = 0; round < 4; ++round) {
      uint64_t plus[62] = {}, minus[62] = {};
      for (auto c : clauses) {
        uint64_t color = 1;
        for (auto x = c.pos; x; x &= x - 1)
          color += pos[std::countr_zero(x)];
        for (auto x = c.neg; x; x &= x - 1)
          color += neg[std::countr_zero(x)];
        color = mix(color);
        for (auto x = c.pos; x; x &= x - 1)
          plus[std::countr_zero(x)] += color;
        for (auto x = c.neg; x; x &= x - 1)
          minus[std::countr_zero(x)] += color;
      }
      for (unsigned i = 0; i < n; ++i) {
        pos[i] = mix(plus[i] + std::rotl(minus[i], 23) + 1);
        neg[i] = mix(minus[i] + std::rotl(plus[i], 23) + 1);
      }
    }
    for (unsigned i = 0; i < n; ++i) {
      order[i] = i;
      if (neg[i] > pos[i]) {
        std::swap(pos[i], neg[i]);
        flip |= uint64_t(1) << i;
      }
    }
    std::sort(order, order + n, [&](unsigned a, unsigned b) {
      if (pos[a] != pos[b])
        return pos[a] > pos[b];
      if (neg[a] != neg[b])
        return neg[a] > neg[b];
      return a < b;
    });
    for (unsigned i = 0; i < n; ++i)
      label[order[i]] = uint64_t(1) << i;
    auto rename = [&](uint64_t x) {
      uint64_t v = 0;
      for (; x; x &= x - 1)
        v |= label[std::countr_zero(x)];
      return v;
    };
    Key key;
    key.reserve(clauses.size() + 1);
    key.emplace_back(n, 0);
    for (auto c : clauses)
      key.emplace_back(rename((c.pos & ~flip) | (c.neg & flip)),
                       rename((c.neg & ~flip) | (c.pos & flip)));
    std::sort(key.begin() + 1, key.end());
    return key;
  }
  Entry &slot(const Key &key) {
    uint64_t h = 0;
    for (auto [p, q] : key) {
      h = (h ^ p) * 0x9e3779b97f4a7c15ULL;
      h = std::rotl(h, 27) ^ q;
    }
    return table[(h * 0xd6e8feb86659fd93ULL) >> (64 - index_bits)];
  }
  void report() const {
    std::fprintf(stderr, "c [residual-memo] probes %llu hits %llu skipped %llu\n",
                 (unsigned long long)probes, (unsigned long long)hits, (unsigned long long)skipped);
  }
  ~ResidualMemo() {
    if (probes)
      report();
  }
};
} // namespace GanakInt::frontier
