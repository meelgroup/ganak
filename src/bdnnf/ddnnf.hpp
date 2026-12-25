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

#pragma once

#include "proof/merged_arc.hpp"
#include "common.hpp"
#include "bdnnf.hpp"
#include "ddnnf_check.hpp"
#include "GitSHA1.hpp"

#include <algorithm>
#include <memory>
#include <vector>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <string>
#include <iostream>
#include <unordered_map>
#include <unordered_set>

namespace GanakInt {

// Builds a (Decision-)d-DNNF circuit from Ganak's search trace and streams it to
// disk as BDNNF (spec-bdnnf.md), Huang & Darwiche 2005 style:
//   decision          -> OR node (arcs carry decision + implied lits)
//   AND-decomposition -> AND node
//   free var          -> free var of the enclosing AND (factor 2)
//   SAT leaf -> TRUE;  conflict -> FALSE;  cache hit -> shared edge
// Every node is complete at creation and its children already exist, so it is
// written out immediately. The structural count reproduces count().
//
// Free vars are returned by mk_free_var() as the pseudo-id -v and only become
// part of a node in mk_and(); they never reach the cache or an OR arc.
class DDNNFCircuit {
public:
  struct Arc {
    int child;
    std::vector<int> lits; // DIMACS literals true on this arc
  };

  // The circuit is written over the input's vars (see CounterConfiguration).
  DDNNFCircuit(const std::string& fname, uint32_t _nvars, std::vector<std::vector<int>> _lit_map,
               std::vector<int> _root_units, std::vector<int> _root_free, bdnnf::Defs _defs,
               bool projected, std::vector<uint32_t> proj,
               const std::vector<std::pair<std::string, std::string>>& meta, size_t frame_target,
               bool uncompressed)
      : nvars(_nvars), lit_map(std::move(_lit_map)), root_units(std::move(_root_units)),
        root_free(std::move(_root_free)), defs(std::move(_defs)) {
    for (const auto& ls : lit_map)
      for (int l : ls) nvars = std::max<uint32_t>(nvars, (uint32_t)std::abs(l));
    for (int l : root_units) nvars = std::max<uint32_t>(nvars, (uint32_t)std::abs(l));
    for (int v : root_free) nvars = std::max<uint32_t>(nvars, (uint32_t)v);
    guard([&] {
      bdnnf::KV kv{{"producer", std::string("ganak ") +
          GANAK::get_version_tag() + " " + GANAK::get_version_sha1()}};
      // present even when empty: an absent key means all vars
      if (projected) kv.emplace_back("projection", bdnnf::var_list_str(proj));
      for (const auto& m : meta) kv.push_back(m);
      w.frame_target = std::max<size_t>(1, frame_target);
      if (uncompressed) w.zstd_level = 0;
      w.open(fname, nvars, kv);
    });
  }

  static constexpr int false_node = 0;
  static constexpr int true_node = 1;
  int root = -1;
  uint32_t nvars;

  std::unordered_map<uint64_t, MergedArc> merged;  // --certify: by node and arc
  std::vector<char> counted;  // --certify with Arjun: by input var, is it on the projection? Else empty
  // For SLOW_DEBUG: the literals and children of each arc written
  std::function<void(int node, size_t arc, const std::vector<int>& lits, const std::vector<int>& kids)> on_arc;
  static uint64_t arc_key(int node, size_t arc) { return ((uint64_t)node << 1) | arc; }

  // AND of children: drop TRUE; any FALSE -> FALSE; empty -> TRUE;
  // single real child -> that child.
  int mk_and(const std::vector<int>& comps) {
    kids.clear();
    frees.clear();
    for (int c : comps) {
      if (c == true_node) continue;
      if (c == false_node) return false_node;
      if (c < 0) frees.push_back(-c);
      else kids.push_back(c);
    }
    if (kids.empty() && frees.empty()) return true_node;
    if (kids.size() == 1 && frees.empty()) return kids[0];
    const int id = emit_and(kids, no_lits, frees);
    return id;
  }

  // OR of (literal-set -> child) arcs. Drop arcs to FALSE; empty -> FALSE.
  int mk_or(std::vector<Arc>&& arcs) {
    size_t kept = 0;
    for (const auto& a : arcs) {
      assert(a.child >= 0);
      if (a.child != false_node) kept++;
    }
    if (kept == 0) return false_node;
    int id = -1;
    std::vector<Arc> written;
    guard([&] {
      w.begin_or();
      for (const auto& a : arcs) if (a.child != false_node) {
        w.or_arc(mapped(a.lits), (uint64_t)a.child);
        if (chk || on_arc) written.push_back(Arc{a.child, mapped(a.lits)});
      }
      id = check_id(w.end_or());
    });
    if (!counted.empty()) {
      size_t at = 0;
      for (const auto& a : arcs) if (a.child != false_node) {
        note_merged(id, at++, a.lits, a.child == true_node ? no_lits : std::vector<int>{a.child}, {});
      }
    }
    if (chk) chk->on_or((uint64_t)id, written);
    tell_arcs(id, written);
    return id;
  }

  static int mk_free_var(int dimacs_var) { return -dimacs_var; }

  // One value for a free var outside the projection: only needed when it stands
  // for several input vars, which must agree.
  int mk_witness_var(int dimacs_var) {
    if (lit_map.empty() || lit_map[dimacs_var - 1].size() <= 1) return true_node;
    const std::vector<int> lits{dimacs_var};
    return emit_and({}, lits, no_lits);
  }

  // inner AND lits (e.g. level-0 implied lits, or a SAT witness on TRUE).
  int wrap_lits(int inner, const std::vector<int>& lits) {
    if (lits.empty()) return inner;
    if (inner == false_node) return false_node;
    kids.clear();
    if (inner != true_node) kids.push_back(inner);
    const int id = emit_and(kids, lits, no_lits);
    return id;
  }

  // ---- per-search bookkeeping (not part of the emitted DAG) ----
  // children[lev][branch] = component nodes AND-ed into that branch
  // TODO this should be somewhat more persistent for mem alloc efficiency
  std::vector<std::array<std::vector<int>, 2>> children;
  // left_lits[lev] = left-branch literals of level lev
  std::vector<std::vector<int>> left_lits;
  // override_node[lev] >= 0: SAT oracle solved this level; node is a witness leaf
  std::vector<int> override_node;
  // split_lits[lev][branch]: the branch's lits when it was (last) split into
  // comps, i.e. the assignment its count is based on; valid if has_split.
  std::vector<std::array<std::vector<int>, 2>> split_lits;
  std::vector<std::array<char, 2>> has_split;
  // --compilecheck: free vars outside the projection, which get no node
  std::vector<std::array<std::vector<int>, 2>> free_nonproj;


  // TODO this should be insert, for mem perf
  void ensure_level(int lev) {
    if ((int)children.size() <= lev) {
      children.resize(lev + 1);
      left_lits.resize(lev + 1);
      override_node.resize(lev + 1, -1);
      split_lits.resize(lev + 1);
      has_split.resize(lev + 1, {0, 0});
      free_nonproj.resize(lev + 1);
    }
  }
  void on_new_level(int lev) {
    ensure_level(lev);
    children[lev][0].clear();
    children[lev][1].clear();
    left_lits[lev].clear();
    override_node[lev] = -1;
    has_split[lev] = {0, 0};
    free_nonproj[lev][0].clear();
    free_nonproj[lev][1].clear();
  }
  void set_override(int lev, int node) {
    ensure_level(lev);
    override_node[lev] = node;
  }
  int take_override(int lev) {
    if (lev < 0 || (int)override_node.size() <= lev) return -1;
    int n = override_node[lev];
    override_node[lev] = -1;
    return n;
  }
  void add_child(int lev, bool branch, int node) {
    if (node == true_node) return;
    ensure_level(lev);
    children[lev][branch].push_back(node);
  }

  [[nodiscard]] uint64_t num_nodes() const { return w.num_nodes(); }

  // --compilecheck: check every node as it is written (see ddnnf_check.hpp).
  void enable_check(bool expect_smooth) { chk = std::make_unique<DDNNFChecker>(nvars, expect_smooth); }
  [[nodiscard]] DDNNFChecker* checker() const { return chk.get(); }
  [[nodiscard]] uint64_t num_edges() const { return w.num_edges(); }

  // --compilecheck: node `child` with arc lits `lits` (internal numbering) must
  // cover the comp's internal vars `comp_vs`, given the free vars `free_vs`
  // that got no node.
  void check_covers(int child, const std::vector<int>& lits, const std::vector<int>& free_vs,
                    const std::vector<int>& comp_vs, const std::string& what) {
    const std::vector<int> ml = mapped(lits);
    chk->expect_covers((uint64_t)child, ml, mapped_vars(free_vs), mapped_vars(comp_vs), what);
  }
  void add_scope(int id, const std::vector<int>& free_vs) {
    if (id > true_node) chk->add_scope((uint64_t)id, mapped_vars(free_vs));
  }

  // The node with the input vars outside the simplified CNF, if there are any
  bool finish_root() {
    if (root <= false_node || (root_units.empty() && root_free.empty())) return false;
    std::vector<int> root_children;
    if (root != true_node) root_children.push_back(root);
    guard([&] { root = check_id(w.add_and(root_children, root_units, root_free)); });
    if (chk) chk->on_and((uint64_t)root, root_children, root_units, root_free);
    if (on_arc) on_arc(root, 0, root_units, root_children);
    root_units.clear();
    root_free.clear();
    return true;
  }

  void finish() {
    // Input vars outside the simplified CNF: constants and unconstrained ones.
    finish_root();
    const int r = (root < 0) ? false_node : root;
    // Decision ORs split on x / -x. Arcs carry only their own component's lits of
    // their own level, and --compile does no chronological backtracking, so no
    // lit is recorded twice: decomposable (checked by --compilecheck and the fuzzers).
    guard([&] { w.finish((uint64_t)r, bdnnf::P_DETERMINISTIC | bdnnf::P_DECOMPOSABLE, {}, &defs); });
  }

private:
  bdnnf::Writer w;
  std::unique_ptr<DDNNFChecker> chk;
  std::vector<std::vector<int>> lit_map;
  std::vector<int> root_units;
  std::vector<int> root_free;
  bdnnf::Defs defs;
  std::vector<int> scratch_lits;
  std::vector<int> kids;
  std::vector<int> frees;
  const std::vector<int> no_lits;

  template <class F>
  static void guard(F&& f) {
    try {
      f();
    } catch (const bdnnf::Error& e) {
      std::cerr << "ERROR: writing d-DNNF: " << e.what() << std::endl;
      exit(EXIT_FAILURE);
    }
  }

  void tell_arcs(const int id, const std::vector<Arc>& arcs) const {
    if (on_arc) for (size_t i = 0; i < arcs.size(); i++) on_arc(id, i, arcs[i].lits, {arcs[i].child});
  }

  static int check_id(uint64_t id) {
    if (id > (uint64_t)INT32_MAX) {
      std::cerr << "ERROR: d-DNNF has more than 2^31 nodes" << std::endl;
      exit(EXIT_FAILURE);
    }
    return (int)id;
  }

  // Internal DIMACS literals -> the input's numbering.
  // An internal lit stands for all the input lits equivalent to it.
  const std::vector<int>& mapped(const std::vector<int>& lits) {
    if (lit_map.empty()) return lits;
    scratch_lits.clear();
    for (int l : lits)
      for (int m : lit_map[std::abs(l) - 1]) scratch_lits.push_back(l > 0 ? m : -m);
    return scratch_lits;
  }

  std::vector<int> mapped_vars(const std::vector<int>& vs_) const {
    if (lit_map.empty()) return vs_;
    std::vector<int> r;
    for (int v : vs_)
      for (int m : lit_map[v - 1]) r.push_back(std::abs(m));
    return r;
  }

  void note_merged(const int id, const size_t arc, const std::vector<int>& lits, const std::vector<int>& kids_,
                   std::vector<std::pair<int, std::vector<int>>> free_ors) {
    if (counted.empty()) return;
    MergedArc m;
    for (const int l : lits) {
      int first = 0;
      for (const int o : lit_map[std::abs(l) - 1]) {
        if (!counted[std::abs(o)]) continue;
        const int e = l > 0 ? o : -o;
        if (first == 0) m.firsts.push_back(first = e);
        else m.equiv.emplace_back(first, e);
      }
    }
    if (m.equiv.empty() && free_ors.empty()) return;
    m.kids = kids_;
    m.free_ors = std::move(free_ors);
    merged.emplace(arc_key(id, arc), std::move(m));
  }

  int emit_and(const std::vector<int>& k0, const std::vector<int>& units,
               const std::vector<int>& fr) {
    int id = -1;
    std::vector<int> mu = mapped(units);
    // A free internal var equivalent to several input vars is a choice between
    // all of them true and all of them false, not several free vars.
    std::vector<int> k = k0;
    std::vector<int> mf;
    std::vector<std::pair<int, std::vector<int>>> free_ors;
    for (int v : fr) {
      if (lit_map.empty() || lit_map[v - 1].size() == 1) {
        mf.push_back(lit_map.empty() ? v : std::abs(lit_map[v - 1][0]));
        continue;
      }
      std::vector<Arc> arcs(2);
      arcs[0].child = arcs[1].child = true_node;
      for (int l : lit_map[v - 1]) { arcs[0].lits.push_back(l); arcs[1].lits.push_back(-l); }
      int oid = -1;
      guard([&] {
        w.begin_or();
        for (const auto& a : arcs) w.or_arc(a.lits, (uint64_t)true_node);
        oid = check_id(w.end_or());
      });
      if (chk) chk->on_or((uint64_t)oid, arcs);
      tell_arcs(oid, arcs);
      k.push_back(oid);
      if (!counted.empty()) {
        std::erase_if(arcs[0].lits, [&](int l) { return !counted[std::abs(l)]; });
        free_ors.emplace_back(oid, arcs[0].lits);
      }
    }
    guard([&] { id = check_id(w.add_and(k, mu, mf)); });
    note_merged(id, 0, units, k0, std::move(free_ors));
    if (chk) chk->on_and((uint64_t)id, k, mu, mf);
    if (on_arc) on_arc(id, 0, mu, k);
    return id;
  }


};

}
