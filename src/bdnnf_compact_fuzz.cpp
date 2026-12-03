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

// Fuzzer of bdnnf compact: random d-DNNFs with dead nodes and (nested)
// duplicates, compacted, then checked: every reachable node keeps its value
// under random literal weights and its var scope, the output has no dead or
// identical nodes, compacting again changes no byte, and `bdnnf verify`
// accepts the input and the output.
// Usage: bdnnf-compact-fuzz [--num N] [--seed S] [--bdnnf PATH]   (no --num: forever)

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <unistd.h>
#include <vector>

#include "bdnnf_compact.hpp"
#include "bdnnf_gen.hpp"

namespace {

using bdnnf_gen::u128;
using bdnnf_gen::vbit;

constexpr uint64_t MOD = (1ULL << 61) - 1;
uint64_t mulm(uint64_t a, uint64_t b) {
  const u128 x = (u128)a * b;
  uint64_t r = (uint64_t)(x & MOD) + (uint64_t)(x >> 61);
  return r >= MOD ? r - MOD : r;
}
uint64_t addm(uint64_t a, uint64_t b) { return (a + b) % MOD; }

std::vector<bdnnf::Node> load(bdnnf::Reader& r) {
  std::vector<bdnnf::Node> v;
  r.scan([&](uint64_t, const bdnnf::Node& n) { v.push_back(n); });
  return v;
}

// per node: the arithmetic value under weights wt (literal code -> weight)
std::vector<uint64_t> values(const std::vector<bdnnf::Node>& ns, const std::vector<uint64_t>& wt) {
  std::vector<uint64_t> val{0, 1};
  for (const auto& nd : ns) {
    uint64_t x;
    if (nd.kind == bdnnf::K_AND) {
      x = 1;
      for (uint64_t k : nd.kids) x = mulm(x, val[k]);
      for (int l : nd.units) x = mulm(x, wt[bdnnf::lit_code(l)]);
      for (uint32_t v : nd.free) x = mulm(x, addm(wt[2 * v], wt[2 * v + 1]));
    } else {
      x = 0;
      for (const auto& a : nd.arcs) {
        uint64_t y = val[a.child];
        for (int l : a.lits) y = mulm(y, wt[bdnnf::lit_code(l)]);
        x = addm(x, y);
      }
    }
    val.push_back(x);
  }
  return val;
}

std::vector<u128> scopes(const std::vector<bdnnf::Node>& ns) {
  std::vector<u128> s{0, 0};
  for (const auto& nd : ns) {
    u128 m = 0;
    for (uint64_t k : nd.kids) m |= s[k];
    for (int l : nd.units) m |= vbit(l);
    for (uint32_t v : nd.free) m |= vbit((int)v);
    for (const auto& a : nd.arcs) {
      m |= s[a.child];
      for (int l : a.lits) m |= vbit(l);
    }
    s.push_back(m);
  }
  return s;
}

using Canon = std::tuple<uint8_t, std::vector<uint64_t>, std::vector<int32_t>, std::vector<uint32_t>,
                         std::vector<std::pair<std::vector<int32_t>, uint64_t>>>;
Canon canon(const bdnnf::Node& nd) {
  Canon c{nd.kind, nd.kids, nd.units, nd.free, {}};
  std::sort(std::get<1>(c).begin(), std::get<1>(c).end());
  for (const auto& a : nd.arcs) std::get<4>(c).emplace_back(a.lits, a.child);
  std::sort(std::get<4>(c).begin(), std::get<4>(c).end());
  return c;
}

std::string slurp(const std::string& p) {
  std::ifstream f(p, std::ios::binary);
  return {std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>()};
}

}  // namespace

int main(int argc, char** argv) {
  uint64_t num = UINT64_MAX, seed = std::random_device{}();
  std::string exe = argv[0];
  std::string bdnnf_bin = exe.substr(0, exe.find_last_of('/') + 1) + "bdnnf";
  for (int i = 1; i < argc; i++) {
    const std::string a = argv[i];
    if (a == "--num" && i + 1 < argc) num = std::stoull(argv[++i]);
    else if (a == "--seed" && i + 1 < argc) seed = std::stoull(argv[++i]);
    else if (a == "--bdnnf" && i + 1 < argc) bdnnf_bin = argv[++i];
    else {
      std::cerr << "Usage: bdnnf-compact-fuzz [--num N] [--seed S] [--bdnnf PATH]\n";
      return EXIT_FAILURE;
    }
  }
  const char* td = getenv("TMPDIR");
  const std::string dir = td && *td ? td : "/tmp";
  const std::string tag = dir + "/compact_fuzz_" + std::to_string(getpid());
  const std::string fin = tag + "_in.bdnnf", fout = tag + "_out.bdnnf", fout2 = tag + "_out2.bdnnf";
  std::cout << "bdnnf-compact-fuzz: seed " << seed << std::endl;
  uint64_t in_nodes = 0, reached = 0, out_nodes = 0;
  for (uint64_t t = 0; t < num; t++) {
    const uint64_t s = seed + t;
    std::mt19937_64 rng(s);
    auto fail = [&](const std::string& msg) {
      std::cout << "FAIL (case seed " << s << "): " << msg << "\n  input kept in " << fin
                << "\n  rerun: " << argv[0] << " --num 1 --seed " << s << std::endl;
      exit(EXIT_FAILURE);
    };
    const bdnnf_gen::Gen g = bdnnf_gen::generate(rng);
    bdnnf_gen::write(g, fin, rng);
    if (g.extra_props.empty()) {
      if (std::system((bdnnf_bin + " verify -q " + fin + " > /dev/null 2>&1").c_str()) != 0)
        fail("generator bug: bdnnf verify rejects the input");
    } else {
      if (std::system((bdnnf_bin + " verify -q " + fin + " > /dev/null 2>&1").c_str()) == 0)
        fail("bdnnf verify accepts a property it cannot check");
      if (std::system((bdnnf_bin + " verify " + fin + " > /dev/null 2>&1").c_str()) != 0)
        fail("the structural count does not ignore an unknown property");
      bdnnf::Reader r;
      r.open(fin);
      if (r.props != g.props || r.unknown_props != g.extra_props) fail("properties read back differ");
    }

    std::vector<uint64_t> map;
    bdnnf::CompactStats st;
    try {
      bdnnf::Reader r;
      r.open(fin);
      bdnnf::Writer w;
      w.open(fout, r.nvars, r.header_kv);
      st = bdnnf::compact(r, w, &map);
    } catch (const bdnnf::Error& e) {
      fail(std::string("compact threw: ") + e.what());
    }
    if (std::system((bdnnf_bin + " verify -q " + fout + " > /dev/null 2>&1").c_str()) != 0)
      fail("bdnnf verify rejects the output " + fout);

    bdnnf::Reader ri, ro;
    ri.open(fin);
    ro.open(fout);
    const auto ni = load(ri), no = load(ro);
    if (ro.nvars != ri.nvars || ro.header_kv != ri.header_kv || ro.footer_kv != ri.footer_kv)
      fail("header or footer changed");
    if (ro.props != (ri.props | bdnnf::P_CLEAN)) fail("props not the input's plus CLEAN");
    if (!ro.unknown_props.empty()) fail("compact kept a property it does not know");
    if (ro.defs.nodes != ri.defs.nodes || ro.defs.defs != ri.defs.defs) fail("definitions changed");
    if (no.size() != st.out_nodes) fail("written node count differs from the stats");

    std::vector<char> reach(ni.size() + 2, 0);
    if (ri.root >= 2) reach[ri.root] = 1;
    for (uint64_t id = ni.size() + 1; id >= 2; id--) {
      if (!reach[id]) continue;
      for (uint64_t k : ni[id - 2].kids) reach[k] = 1;
      for (const auto& a : ni[id - 2].arcs) reach[a.child] = 1;
    }
    if (map[ri.root] != ro.root) fail("root not mapped to the output root");
    const auto si = scopes(ni), so = scopes(no);
    for (int round = 0; round < 2; round++) {
      std::vector<uint64_t> wt(2 * (size_t)ri.nvars + 2);
      for (auto& x : wt) x = rng() % MOD;
      const auto vi = values(ni, wt), vo = values(no, wt);
      for (uint64_t id = 0; id < ni.size() + 2; id++) {
        if (id >= 2 && !reach[id]) continue;
        const uint64_t m = id < 2 ? id : map[id];
        if (m >= no.size() + 2) fail("node " + std::to_string(id) + " mapped out of range");
        if (vi[id] != vo[m]) fail("node " + std::to_string(id) + " -> " + std::to_string(m) + " changes value");
        if (si[id] != so[m]) fail("node " + std::to_string(id) + " -> " + std::to_string(m) + " changes scope");
      }
    }
    std::set<Canon> seen;
    for (size_t i = 0; i < no.size(); i++)
      if (!seen.insert(canon(no[i])).second) fail("output node " + std::to_string(i + 2) + " is a duplicate");

    try {
      bdnnf::Reader r;
      r.open(fout);
      bdnnf::Writer w;
      w.open(fout2, r.nvars, r.header_kv);
      bdnnf::compact(r, w);
    } catch (const bdnnf::Error& e) {
      fail(std::string("second compact threw: ") + e.what());
    }
    if (slurp(fout) != slurp(fout2)) fail("compacting the output again changes it");

    in_nodes += st.in_nodes;
    reached += st.reachable;
    out_nodes += st.out_nodes;
    if ((t + 1) % 1000 == 0)
      std::cout << (t + 1) << " cases OK, nodes: " << in_nodes << " in, " << reached << " reachable, "
                << out_nodes << " out" << std::endl;
  }
  std::cout << "bdnnf-compact-fuzz: " << num << " cases OK, nodes: " << in_nodes << " in, " << reached
            << " reachable, " << out_nodes << " out" << std::endl;
  for (const auto& p : {fin, fout, fout2}) unlink(p.c_str());
  return EXIT_SUCCESS;
}
