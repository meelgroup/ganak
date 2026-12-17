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

// Recognizes a WHOLE input CNF that encodes the proper k-colorings of a graph
// (by Christian Reitwiessner, PR #129). The decoders only accept a CNF whose
// models are in bijection with the proper colorings; anything else declines.
// src/finite_domain/ counts the decoded graph.
#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <optional>
#include <vector>

namespace GanakInt::color {

using Graph = std::vector<std::vector<uint32_t>>;
struct Coloring { Graph edges; uint32_t colors; std::vector<uint32_t> fixed_triangle{}; };
constexpr uint32_t max_vertices = 200;

// Binary encoding: bits are grouped by plane or consecutively by vertex.
// Clauses of size `bits` on one vertex forbid a code (must be the same set
// for every vertex); clauses of size 2*bits forbid equal codes on an edge.
template<class Clauses>
std::optional<Coloring> decode_bits(uint32_t n, const Clauses& clauses, uint32_t bits, bool precolored = false,
                                     bool vertex_major = false) {
  if (n % bits || n / bits > max_vertices || n / bits < 2) return {};
  const uint32_t m = n / bits, colors = 1u << bits;
  const auto vertex_of = [&](uint32_t var) { return vertex_major ? var/bits : var%m; };
  const auto plane_of = [&](uint32_t var) { return vertex_major ? var%bits : var/m; };
  std::vector<uint32_t> forbidden(m*m), unavailable(m);
  std::vector<uint32_t> fixed_bits(precolored ? m : 0), fixed_code(precolored ? m : 0);
  for (const auto& cl : clauses) {
    if (precolored && cl.size() == 1) {
      const auto lit = cl.front();
      const uint32_t v = vertex_of(lit.var()), bit = 1u << (plane_of(lit.var()));
      const bool value = !lit.sign();
      if ((fixed_bits[v]&bit) && bool(fixed_code[v]&bit) != value) return {};
      fixed_bits[v] |= bit;
      if (value) fixed_code[v] |= bit;
      continue;
    }
    if (cl.size() == bits) {
      uint32_t vertex = vertex_of(cl[0].var()), planes = 0, code = 0;
      for (const auto& l : cl) {
        uint32_t plane = plane_of(l.var());
        if (vertex_of(l.var()) != vertex || (planes & (1u<<plane))) return {};
        planes |= 1u<<plane;
        if (l.sign()) code |= 1u<<plane;
      }
      unavailable[vertex] |= 1u<<code;
      continue;
    }
    if (cl.size() != 2*bits) return {};
    uint32_t u = vertex_of(cl[0].var()), v = m;
    uint32_t seen[2]{}, code[2]{};
    for (const auto& l : cl) {
      uint32_t vertex = vertex_of(l.var()), plane = plane_of(l.var());
      if (vertex != u && v == m) v = vertex;
      if (vertex != u && vertex != v) return {};
      uint32_t side = vertex != u;
      if (seen[side] & (1u << plane)) return {};
      seen[side] |= 1u << plane;
      if (l.sign()) code[side] |= 1u << plane;
    }
    if (v == m || code[0] != code[1]) return {};
    forbidden[std::min(u,v)*m + std::max(u,v)] |= 1u << code[0];
  }
  // A per-vertex palette would break the color symmetry the counters rely on
  if (!std::all_of(unavailable.begin(), unavailable.end(),
        [&](uint32_t mask){ return mask == unavailable.front(); })) return {};
  const uint32_t palette = ((1u<<colors)-1) & ~unavailable.front();
  Graph edges(m);
  for (uint32_t u = 0; u < m; u++) for (uint32_t v = u+1; v < m; v++) {
    uint32_t mask = forbidden[u*m+v] & palette;
    if (!mask) continue;
    if (mask != palette) return {};
    edges[u].push_back(v);
    edges[v].push_back(u);
  }
  std::vector<uint32_t> triangle;
  uint32_t used = 0;
  for (uint32_t v = 0; v < fixed_bits.size(); ++v) if (fixed_bits[v]) {
    const uint32_t code = 1u << fixed_code[v];
    if (fixed_bits[v] != colors-1 || !(palette&code) || (used&code)) return {};
    for (auto u : triangle)
      if (!std::binary_search(edges[v].begin(), edges[v].end(), u)) return {};
    triangle.push_back(v);
    used |= code;
  }
  const uint32_t k = std::popcount(palette);
  if (!triangle.empty() && (triangle.size() != 3 || (k != 4 && k != 5))) return {};
  return Coloring{std::move(edges), k, std::move(triangle)};
}

// One-hot encoding: the positive clauses (all of size k) partition the vars
// into vertices, every pair inside a vertex is excluded, and an edge excludes
// every color at the same clause position on both endpoints.
template<class Clauses>
std::optional<Coloring> decode_onehot(uint32_t n, const Clauses& clauses) {
  std::vector<int> block(n, -1);
  std::vector<uint32_t> color(n);
  uint32_t k = 0, m = 0;
  for (const auto& cl : clauses) {
    if (cl.size() == 2 && cl[0].sign() && cl[1].sign()) continue;
    if (cl.size() < 3 || cl.size() > 8 || (k && k != cl.size()) || m >= max_vertices) return {};
    k = cl.size();
    for (uint32_t j = 0; j < k; j++) {
      const auto l = cl[j];
      if (l.sign() || block[l.var()] != -1) return {};
      block[l.var()] = m;
      color[l.var()] = j;
    }
    m++;
  }
  if (!k || m*k != n) return {};
  std::vector<uint64_t> within(m);
  std::vector<uint32_t> cross(m*m);
  uint64_t required = 0;
  for (uint32_t j = 0; j < k; j++) for (uint32_t i = 0; i < j; i++)
    required |= uint64_t{1}<<(j*8+i);
  for (const auto& cl : clauses) {
    if (cl.size() != 2) continue;
    uint32_t a = cl[0].var(), b = cl[1].var();
    uint32_t u = block[a], v = block[b], i = color[a], j = color[b];
    if (u == v) {
      if (i == j) return {};
      within[u] |= uint64_t{1}<<(8*std::max(i,j)+std::min(i,j));
    } else {
      if (i != j) return {};
      cross[std::min(u,v)*m+std::max(u,v)] |= 1u<<i;
    }
  }
  Graph edges(m);
  for (uint32_t u = 0; u < m; u++) {
    if (within[u] != required) return {};
    for (uint32_t v = u+1; v < m; v++) {
      if (!cross[u*m+v]) continue;
      if (cross[u*m+v] != (1u<<k)-1) return {};
      edges[u].push_back(v);
      edges[v].push_back(u);
    }
  }
  return Coloring{std::move(edges), k};
}

template<class Clauses>
std::optional<Coloring> decode(uint32_t n, const Clauses& clauses, bool precolored = false) {
  if (n < 3 || n > 1600 || clauses.empty() || clauses.size() > 64000) return {};
  std::optional<Coloring> g;
  auto first = clauses.begin();
  if (precolored) while (first != clauses.end() && first->size() == 1) ++first;
  if (first == clauses.end()) return {};
  const uint32_t width = first->size();
  if (width == 2 || width == 3 || width == 4 || width == 6) {
    const uint32_t bits = width <= 3 ? width : width/2;
    g = decode_bits(n, clauses, bits, precolored);
    if (!g) g = decode_bits(n, clauses, bits, precolored, true);
  }
  if (!g) g = decode_onehot(n, clauses);
  return g;
}

} // namespace GanakInt::color
