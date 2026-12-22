/******************************************
Copyright (C) 2023 Authors of GANAK, see AUTHORS file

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

// Random BDNNF circuits for the bdnnf fuzzers: decomposable, deterministic on
// the projection, with dead nodes, (nested) duplicates, unsmooth arcs and
// definitions.

#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "../bdnnf/bdnnf.hpp"

namespace bdnnf_gen {

__extension__ typedef unsigned __int128 u128;

inline u128 vbit(int l) { return (u128)1 << (std::abs(l) - 1); }
inline u128 low_mask(uint32_t n) { return n >= 128 ? ~(u128)0 : ((u128)1 << n) - 1; }

struct Gen {
  uint32_t nvars = 0;
  std::vector<bdnnf::Node> nodes;  // node id i + 2
  std::vector<u128> scope;         // var mask per node id (0, 1 included)
  std::vector<uint64_t> cls;       // first node built with the same structure
  std::map<uint64_t, std::vector<uint64_t>> members;
  uint64_t root = 0, props = 0;
  bool projected = false;  // has a projection header
  u128 proj = 0;           // the projection vars (all vars when not projected)
  bdnnf::KV hkv, fkv;
  std::vector<std::string> extra_props;  // names no reader knows: ignored, but verify rejects them
  bdnnf::Defs defs;
};

inline Gen generate(std::mt19937_64& rng) {
  auto rnd = [&](uint64_t n) { return n ? rng() % n : 0; };
  Gen g;
  g.nvars = rnd(6) == 0 ? 1 + (uint32_t)rnd(128) : 1 + (uint32_t)rnd(60);
  const uint32_t ndef = rnd(4) == 0 ? (uint32_t)rnd(std::min<uint32_t>(4, g.nvars)) : 0;
  const uint32_t cv = g.nvars - ndef;  // circuit vars 1..cv
  const uint64_t pmode = rnd(3);       // no header, all circuit vars, or a subset of them
  g.projected = pmode != 0;
  if (pmode == 0) g.proj = low_mask(g.nvars);
  else if (pmode == 1) g.proj = low_mask(cv);
  else {
    const uint64_t dens = 1 + rnd(3);
    for (uint32_t v = 1; v <= cv; v++) if (rnd(4) < dens) g.proj |= vbit((int)v);
  }
  g.scope = {0, 0};
  g.cls = {0, 1};
  const uint64_t budget = 1 + rnd(rnd(4) == 0 ? 600 : 80);
  std::map<u128, std::vector<uint64_t>> by_scope;
  auto vars_of = [](u128 m) {
    std::vector<int> vs;
    for (int v = 1; m; v++, m >>= 1) if (m & 1) vs.push_back(v);
    return vs;
  };
  auto sortl = [](std::vector<int32_t>& ls) {
    std::sort(ls.begin(), ls.end(), [](int a, int b) { return bdnnf::lit_code(a) < bdnnf::lit_code(b); });
  };
  auto emit = [&](const bdnnf::Node& nd, u128 sc, uint64_t c) {
    const uint64_t id = g.nodes.size() + 2;
    g.nodes.push_back(nd);
    g.scope.push_back(sc);
    g.cls.push_back(c == 0 ? id : c);
    g.members[g.cls.back()].push_back(id);
    by_scope[sc].push_back(id);
    return id;
  };
  // a node over (a subset of, if not smooth) the vars of S
  std::function<uint64_t(u128, int)> build = [&](u128 S, int depth) -> uint64_t {
    auto it = by_scope.find(S);
    if (it != by_scope.end() && rnd(3) == 0) {
      const uint64_t src = it->second[rnd(it->second.size())];
      if (rnd(2)) return src;
      // a copy, its children replaced by copies of theirs, order shuffled
      bdnnf::Node nd = g.nodes[src - 2];
      auto swap_kid = [&](uint64_t& k) {
        if (k < 2 || rnd(2)) return;
        const auto& m = g.members[g.cls[k]];
        k = m[rnd(m.size())];
      };
      for (auto& k : nd.kids) swap_kid(k);
      for (auto& a : nd.arcs) swap_kid(a.child);
      std::shuffle(nd.kids.begin(), nd.kids.end(), rng);
      std::shuffle(nd.arcs.begin(), nd.arcs.end(), rng);
      return emit(nd, g.scope[src], g.cls[src]);
    }
    auto vs = vars_of(S);
    std::shuffle(vs.begin(), vs.end(), rng);
    bdnnf::Node nd;
    u128 sc = 0;
    if (S == 0 || depth > 12 || g.nodes.size() >= budget || rnd(6) == 0) {
      if (rnd(10) == 0) return rnd(2);
      nd.kind = bdnnf::K_AND;
      for (int v : vs) {
        if (rnd(8) == 0) continue;
        if (rnd(4) == 0) nd.free.push_back((uint32_t)v);
        else nd.units.push_back(rnd(2) ? v : -v);
        sc |= vbit(v);
      }
    } else if (rnd(2) || (S & g.proj) == 0) {
      nd.kind = bdnnf::K_AND;
      const uint64_t parts = 1 + rnd(4);
      std::vector<u128> P(parts, 0);
      for (int v : vs) {
        const uint64_t r = rnd(parts + 1);
        if (r == parts) {
          if (rnd(3) == 0) nd.free.push_back((uint32_t)v);
          else nd.units.push_back(rnd(2) ? v : -v);
          sc |= vbit(v);
        } else P[r] |= vbit(v);
      }
      for (u128 part : P) {
        if (part == 0 && rnd(2)) continue;
        const uint64_t k = build(part, depth + 1);
        nd.kids.push_back(k);
        sc |= g.scope[k];
      }
    } else {
      // decided on projection vars: the arcs differ on the projection
      nd.kind = bdnnf::K_OR;
      std::vector<int> D, rest;
      const size_t nd_vars = 1 + rnd(2);
      for (int v : vs) {
        if (D.size() < nd_vars && (g.proj & vbit(v))) D.push_back(v);
        else rest.push_back(v);
      }
      u128 Dm = 0;
      for (int v : D) Dm |= vbit(v);
      std::vector<uint32_t> asg(1U << D.size());
      for (uint32_t i = 0; i < asg.size(); i++) asg[i] = i;
      std::shuffle(asg.begin(), asg.end(), rng);
      asg.resize(1 + rnd(asg.size()));
      const bool smooth_arcs = rnd(2);
      for (uint32_t a : asg) {
        bdnnf::Arc arc;
        for (size_t j = 0; j < D.size(); j++) arc.lits.push_back((a >> j & 1) ? D[j] : -D[j]);
        u128 cs = S & ~Dm;
        for (int v : rest) {
          if (rnd(6) == 0) {
            arc.lits.push_back(rnd(2) ? v : -v);
            cs &= ~vbit(v);
          } else if (!smooth_arcs && rnd(6) == 0) cs &= ~vbit(v);
        }
        sortl(arc.lits);
        arc.child = build(cs, depth + 1);
        u128 s = g.scope[arc.child];
        for (int l : arc.lits) s |= vbit(l);
        sc |= s;
        nd.arcs.push_back(arc);
      }
    }
    sortl(nd.units);
    std::sort(nd.free.begin(), nd.free.end());
    return emit(nd, sc, 0);
  };
  const u128 all = low_mask(cv);
  auto random_scope = [&]() {
    u128 m = 0;
    for (uint32_t v = 1; v <= cv; v++) if (rnd(2)) m |= vbit((int)v);
    return m;
  };
  for (uint64_t i = 0, nd0 = rnd(3); i < nd0; i++) build(random_scope(), 6);
  g.root = build(rnd(2) ? all : random_scope(), 0);
  for (uint64_t i = 0, nd1 = rnd(3) == 0 ? rnd(3) : 0; i < nd1; i++) build(random_scope(), 6);
  if (rnd(10) == 0) g.root = rnd(2);
  const uint64_t last = g.nodes.size() + 1;

  // the claims: DECOMPOSABLE and DETERMINISTIC by construction; SMOOTH and
  // CLEAN when they happen to hold (bdnnf verify checks SMOOTH on dead nodes too)
  g.props = bdnnf::P_DECOMPOSABLE | bdnnf::P_DETERMINISTIC;
  std::vector<char> reach(g.nodes.size() + 2, 0);
  if (g.root >= 2) reach[g.root] = 1;
  bool smooth = ndef == 0 && g.scope[g.root] == low_mask(g.nvars);
  for (uint64_t id = last; id >= 2; id--) {
    const auto& nd = g.nodes[id - 2];
    if (reach[id]) {
      for (uint64_t k : nd.kids) reach[k] = 1;
      for (const auto& a : nd.arcs) reach[a.child] = 1;
    }
    u128 first = 0;
    bool have = false;
    for (const auto& a : nd.arcs) {
      u128 s = g.scope[a.child];
      for (int l : a.lits) s |= vbit(l);
      if (have && s != first) smooth = false;
      first = s;
      have = true;
    }
  }
  if (smooth && rnd(2)) g.props |= bdnnf::P_SMOOTH;
  bool clean = g.root == last;
  for (uint64_t id = 2; id <= last; id++) clean &= reach[id] != 0;
  if (clean && rnd(2)) g.props |= bdnnf::P_CLEAN;

  if (rnd(2)) g.hkv.emplace_back("producer", "bdnnf-fuzz");
  if (g.projected) g.hkv.emplace_back("projection", bdnnf::var_list_str([&] {
    std::vector<uint32_t> pv;
    for (uint32_t v = 1; v <= cv; v++) if (g.proj & vbit((int)v)) pv.push_back(v);
    return pv;
  }()));
  if (rnd(2)) g.fkv.emplace_back("note", std::to_string(rng()));
  if (rnd(8) == 0) g.extra_props.push_back("FUTURE" + std::to_string(rnd(3)));
  if (ndef) {
    auto aref = [&]() -> uint64_t {
      const uint64_t k = rnd(4) == 0 || g.defs.nodes.empty()
          ? (rnd(8) == 0 ? 0 : 1 + rnd(cv))
          : g.nvars + 1 + rnd(g.defs.nodes.size());
      return (k << 1) | rnd(2);
    };
    for (uint64_t i = 0, nn = rnd(6); i < nn; i++) g.defs.nodes.emplace_back(aref(), aref());
    for (uint32_t v = cv + 1; v <= g.nvars; v++) g.defs.defs.emplace_back(v, aref());
  }
  return g;
}

inline void write(const Gen& g, const std::string& path, std::mt19937_64& rng) {
  bdnnf::Writer w;
  w.zstd_level = (int)(rng() % 2);
  w.frame_target = 16 + rng() % 2048;
  w.open(path, g.nvars, g.hkv);
  for (const auto& nd : g.nodes) {
    if (nd.kind == bdnnf::K_AND) w.add_and(nd.kids, nd.units, nd.free);
    else {
      w.begin_or();
      for (const auto& a : nd.arcs) w.or_arc(a.lits, a.child);
      w.end_or();
    }
  }
  w.finish(g.root, g.props, g.fkv, &g.defs, g.extra_props);
}

}  // namespace bdnnf_gen
