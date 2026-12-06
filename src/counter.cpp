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

#include "counter.hpp"
#include "frontier_tables.hpp"
#include "grouped_sweep.hpp"
#include "GitSHA1.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <climits>
#include <atomic>
#include <cryptominisat5/cryptominisat.h>
#include <cstdint>
#include <ios>
#include <iomanip>
#include <limits>
#include <numeric>
#include <map>
#include <set>
#include <tuple>
#include <unordered_set>
#include <memory>
#include <mutex>
#include <fstream>
#include <deque>
#include <utility>
#include <arjun/arjun.h>
#include "common.hpp"
#include "comp_types/comp.hpp"
#include "cryptominisat5/solvertypesmini.h"
#include "counter_config.hpp"
#include "stack.hpp"
#include "structures.hpp"
#include "time_mem.hpp"
#include <treedecomp/IFlowCutter.hpp>
#include <treedecomp/graph.hpp>
#ifdef BUDDY_ENABLED
#include "bdd.h"
#endif
#include <approxmc/approxmc.h>
#include <libkahypar.h>
#include "timer.hpp"

using std::set;
using std::setprecision;
using std::setw;
using std::string;
using std::unique_ptr;
using std::unordered_set;

using namespace GanakInt;

vector<uint32_t> Counter::common_indep_code(const set<uint32_t>& indeps) const {
  if (!num_vars_set) {
    cerr << "ERROR: new_vars() MUST be called before setting indep support" << endl;
    exit(EXIT_FAILURE);
  }
  if (indeps.count(0)) {
    cerr << "ERROR: variable 0 does NOT exist!!" << endl;
    exit(EXIT_FAILURE);
  }
  vector<uint32_t> tmp(indeps.begin(), indeps.end());
  for(uint32_t i = 0; i < tmp.size(); i++) {
    if (tmp[i] > nVars()) {
      cerr << "ERROR: sampling set contains a variable larger than nVars()" << endl;
      exit(EXIT_FAILURE);
    }
    if (tmp[i] != i+1) {
      cerr << "ERROR: independent support MUST start from variable 1 and be consecutive, e.g. 1,2,3,4,5. It cannot skip any variables. You skipped variable: " << i+1 << endl;
      exit(EXIT_FAILURE);
    }
  }

  return tmp;
}

void Counter::set_optional_indep_support(const set<uint32_t> &indeps) {
  auto tmp = common_indep_code(indeps);
  if (tmp.size() +1 < indep_support_end) {
    cerr << "ERROR: The optional indeps MUST contain ALL indeps, plus the optional ones" << endl;
    release_assert(false);
  }
  // Vars start at 1, so 1 is empty; 0 would wrap end-1 (--compile counts 0-var CNFs)
  if (tmp.empty()) { opt_indep_support_end = 1; return; }
  opt_indep_support_end = tmp.back()+1;

  verb_print(1, "opt ind size: " << std::max<int>((int)opt_indep_support_end-1, 0) << " ind size: " << std::max<int>((int)indep_support_end-1, 0)
    << " nvars: " << nVars());
}

void Counter::set_indep_support(const set<uint32_t> &indeps) {
  opt_indep_support_end = nVars()+1;
  auto tmp = common_indep_code(indeps);
  if (tmp.empty()) {
    indep_support_end = 1;
    opt_indep_support_end = 1;
    return;
  }
  indep_support_end = tmp.back()+1;
  opt_indep_support_end = tmp.back()+1;

  verb_print(1, "ind size: " << indep_support_end-1 << " nvars: " << nVars());
}

// Returns false if the clause is auto-satisfied
bool Counter::remove_duplicates(vector<Lit>& lits) {
  if (lits.size() <= 1) return true;
  std::sort(lits.begin(), lits.end());
  // After sorting, complementary lits (a and a.neg()) are always adjacent since
  // they differ by exactly 1 in the raw encoding (neg() flips the LSB).
  // If a complementary pair exists, the clause is a tautology.
  if (std::adjacent_find(lits.begin(), lits.end(),
      [](Lit a, Lit b) { return b == a.neg(); }) != lits.end()) return false;
  lits.erase(std::unique(lits.begin(), lits.end()), lits.end());
  return true;
}

// 1...nodes vertices
void Counter::compute_td_score(TWD::TreeDecomposition& tdec, const uint32_t nodes, bool print) {
  const auto& bags = tdec.Bags();
  td_width = tdec.width();
  if (td_width <= 0) {
    if (print) verb_print(1, "[td] TD width is 0, ignoring TD");
    return;
  }
  if (print) verb_print(2, "[td] Calculated TD width: " << td_width-1);
  const auto& adj = tdec.get_adj_list();
  VERBOSE_DEBUG_DO(
    for(uint32_t i = 0; i < bags.size(); i++) {
      const auto& b = bags[i];
      cout << "bag id: " << setw(3) << i << " contains: ";
      for(const auto& bb: b) cout << setw(4) << bb << " ";
      cout << endl;
    }
    for(uint32_t i = 0; i < adj.size(); i++) {
      const auto& a = adj[i];
      cout << "bag " << setw(3) << i << " is adjacent to bags: ";
      for(const auto& nn: a) cout << setw(3) << nn << " ";
      cout << endl;
    });
  if (print) {
    // Cached counting along a rooted TD costs about sum_bags 2^|bag|, not
    // 2^width: a TD with one wide bag beats one with many nearly-as-wide bags.
    // Print that "soft width", and how many bags are near the width
    double soft = 0; // log2 of the sum, accumulated stably
    uint32_t near_width = 0;
    bool first = true;
    for(const auto& b: bags) {
      const double sz = b.size();
      if (first) { soft = sz; first = false; }
      else {
        const double hi = std::max(soft, sz);
        const double lo = std::min(soft, sz);
        soft = hi + std::log2(1.0 + std::exp2(lo-hi));
      }
      near_width += (int)b.size()+2 >= td_width;
    }
    verb_print(1, "[td] soft width (log2 sum 2^bag): " << std::fixed << std::setprecision(2) << soft
        << " max bag: " << td_width << " bags: " << bags.size()
        << " bags within 2 of max: " << near_width);
    verb_print(1, "[td] soft ~ max bag, few near-max: one wide bag, rest cheap -> easier than width says."
        " soft ~ max bag+log2(bags), many near-max: worst case paid over and over -> harder");
  }
  td_split = tdec.splitFrac();
  tdec.centroid(conf.verb);
  std::vector<int> dists = tdec.distanceFromCentroid();
  if (dists.empty()) {
      if (print) verb_print(1, "[td] All projected vars in the same bag, ignoring TD");
      return;
  }
  int const max_dist = *std::max_element(dists.begin(), dists.end());
  verb_print(2, "max_dist: " << max_dist << " td_width: " << td_width);
  if (max_dist == 0) {
    if (print) verb_print(1, "[td] All projected vars are the same distance, ignoring TD");
    return;
  }
  if (conf.td_do_use_adj) compute_td_score_using_adj(nodes, bags, adj, print);
  else compute_td_score_using_raw(nodes, dists, max_dist);

  if (!conf.td_read_file.empty()) read_td_from_file(conf.td_read_file);
  for(uint32_t i = 1; i < nodes; i++)
    verb_print(2, "[td] var: " << i+1 << " tdscore: " << tdscore[i+1]);
}

void Counter::read_td_from_file(const std::string& fname) {
    std::ifstream file(fname);
    if (!file.is_open()) {
      std::cerr << "ERROR: could not open file: " << fname << endl;
      exit(EXIT_FAILURE);
    }

    std::string line;
    uint32_t i = 1; // 0 is not used, we use 1-indexing
    while (std::getline(file, line)) {
        try {
            double const num = std::stod(line);
            if (i >= tdscore.size()) {
              cerr << "ERROR: td score file has more entries than nVars()" << endl;
              exit(EXIT_FAILURE);
            }
            tdscore[i++] = num;
        } catch (const std::invalid_argument& e) {
            // Handle error - line couldn't be converted to float
            file.close();
            throw std::runtime_error("Invalid float in file: " + line);
        } catch (const std::out_of_range& e) {
            // Handle error - number is out of range for float
            file.close();
            throw std::runtime_error("Float out of range in file: " + line);
        }
    }
    verb_print(1, "[td] Read " << i << " td scores from file: '" << fname << "'"
                             << " tdscore.size(): " << tdscore.size() << " nvars: " << nVars());
    assert(i == tdscore.size());
    file.close();
}

void Counter::compute_td_score_using_raw(const uint32_t nodes,
      const std::vector<int>& dists, const int max_dist) {
  assert (max_dist > 0);
  assert (dists.size() == nodes);
  for(uint32_t i = 0; i < nodes; i++)
    tdscore[i+1] = 100 * ((double)(max_dist - dists[i])) / (double)max_dist;
}

void Counter::compute_td_score_using_adj(const uint32_t nodes,
    const std::vector<std::vector<int>>& bags,
    const std::vector<std::vector<int>>& adj, bool print) {
  SLOW_DEBUG_DO(
    vector<int> check(nodes, 0);
    for(const auto& b:  bags) for(const auto&v: b) {
      assert(v < (int)nodes);
      check[v]++;
    }
    for(uint32_t i = 0; i < nodes; i++) {
      if (check[i] == 0) cerr << "ERROR: vertex " << i << " is not in any bag!" << endl;
    }
    assert(std::all_of(check.begin(), check.end(), [](int i) { return i > 0; }));
  );

  sspp::TreeDecomposition dec(bags.size(), nodes);
  for(uint32_t i = 0; i < bags.size();i++) dec.setBag(i, bags[i]);
  for(uint32_t i = 0; i < adj.size(); i++)
    for(const auto& nn: adj[i]) dec.addEdge(i, nn);

  int centroid = -1;
  auto ord = dec.getOrd(centroid);
  verb_print(1, "[td] centroid bag id: " << centroid << " bag size: " << bags[centroid].size());
  if (!conf.td_visualize_dot_file.empty()) {
    dec.visualizeTree(conf.td_visualize_dot_file);
    cout << "c o [td] Wrote tree decomposition to file: " << conf.td_visualize_dot_file << endl;
    cout << "c o [td] You can convert it to pdf using the command: dot -Tpdf " << conf.td_visualize_dot_file << " -o td_tree.pdf" << endl;
  }
  assert(ord.size() == nodes);
  const auto [min_it, max_it] = std::minmax_element(ord.begin(), ord.end());
  const int min_ord = *min_it;
  const int max_ord = *max_it - min_ord;
  assert(max_ord >= 1);

  // The count is over the indep vars, and ganak branches on the opt-indep ones
  // the TD is built over. If most indep vars sit on the best TD level, the TD
  // cannot order the vars the count depends on, however it looks overall
  const uint32_t n_ind = std::min<uint32_t>(indep_support_end > 0 ? indep_support_end-1 : 0, nodes);
  int ind_top_ord = std::numeric_limits<int>::max();
  for (uint32_t i = 0; i < n_ind; i++) ind_top_ord = std::min(ind_top_ord, ord[i]);
  uint32_t ind_top = 0;
  std::set<int> ind_levels;
  for (uint32_t i = 0; i < n_ind; i++) {
    if (ord[i] == ind_top_ord) ind_top++;
    ind_levels.insert(ord[i]);
  }
  const double ind_top_pct = n_ind ? 100.0*ind_top/n_ind : 0;

  // calc td weight
  double rt = 0;
  if (td_width > 0) {
    // Larger the better
    rt = (double)nodes/(double)td_width;
    if (rt*conf.td_exp_mult > 20) td_weight = conf.td_maxweight;
    else td_weight = exp(rt*conf.td_exp_mult)/conf.td_divider;
  } else td_weight = conf.td_maxweight;
  td_weight = std::min(td_weight, conf.td_maxweight);
  td_weight = std::max(td_weight, conf.td_minweight);
  // A TD whose centroid bag barely splits the graph says little about which
  // vars to branch on, one that cuts it into small pieces says a lot: scale
  // how hard the TD steers branching by that. After the clamp above, else it
  // does nothing: on the wide TDs this is about, the weight sits at the floor.
  // 0 = off, the weight then only depends on nodes/width
  if (conf.td_split_weight_pct != 0 && td_split >= 0) {
    td_weight *= 1.0 + (conf.td_split_weight_pct/100.0) * (0.5 - td_split)/0.5;
    td_weight = std::min(td_weight, conf.td_maxweight*(1.0 + conf.td_split_weight_pct/100.0));
    td_weight = std::max(td_weight, 0.1);
  }
  if (td_width > conf.td_limit) td_weight = 0.1;
  // On a dense graph, where the width is a large part of all the nodes, the
  // TD says next to nothing about where the graph comes apart, yet with the
  // min weight it still dictates the order. The dynamic scores do better alone.
  if (conf.td_flat_pct > 0 && (double)td_width*100.0 >= (double)conf.td_flat_pct*(double)nodes) {
    td_weight = 0;
    if (print) verb_print(1, "[td] width " << td_width << " is >= " << conf.td_flat_pct
        << "% of the " << nodes << " nodes, TD will not guide the branching");
  }
  if (print) {
    verb_print(1,
        "[td] weight: " << td_weight
        << " nodes: " << nodes
        << " rt/width(=rt): " << rt
        << " rt*conf.td_exp_mult: " << rt*conf.td_exp_mult
        << " conf.td_exp_mult: " << conf.td_exp_mult
        << " conf.td_divider: " << conf.td_divider
        << " max ord diff: " << max_ord
        << " td split: " << td_split);
    verb_print(1, "[td] indep vars: " << n_ind << " on TD levels: " << ind_levels.size()
        << " top level holds: " << ind_top << " pct: " << std::fixed << setprecision(1)
        << ind_top_pct << " TD weight: " << td_weight);
  }

  // Within one level of the TD, all vars used to tie. Break the tie by how
  // much separating work the var does, in [0, 1)
  const vector<double> sep_frac = compute_td_sep_frac(nodes, bags, adj, centroid, ord, print);

  // Calc td score
  for (uint32_t i = 0; i < nodes; i++) {
    // Normalize
    double val = max_ord - (ord[i]-min_ord);
    val += sep_frac[i] * (conf.td_sep_weight_pct/100.0);
    val /= (double)max_ord;
    assert(val > -0.01);

    assert(i+1 < tdscore.size());
    tdscore[i+1] = val;
  }
}

// The depth-from-centroid order only says WHICH bag level a var belongs to. But
// what cuts the graph are the adhesions (bag intersections along tree edges):
// once all of parent-bag \cap child-bag is set, the child's subtree falls off.
// A var that sits only in its top bag separates nothing, while one that sits in
// a small adhesion in front of a large subtree separates a lot per decision.
// So per var: sum over the tree edges whose adhesion holds it of
//     min(vars below the edge, vars above the edge) / adhesion size
// normalized per TD level into [0, 1).
vector<double> Counter::compute_td_sep_frac(const uint32_t nodes,
    const std::vector<std::vector<int>>& bags,
    const std::vector<std::vector<int>>& adj, const int centroid,
    const std::vector<int>& ord, bool print) const {
  // Root the tree at the centroid: parent = towards it, subtree = away from it
  const uint32_t nbags = bags.size();
  vector<int> parent(nbags, -1);
  vector<int> bfs_order;
  bfs_order.reserve(nbags);
  vector<char> seen_bag(nbags, 0);
  bfs_order.push_back(centroid);
  seen_bag[centroid] = 1;
  for(size_t at = 0; at < bfs_order.size(); at++) {
    const int b = bfs_order[at];
    for(const auto& nb: adj[b]) if (!seen_bag[nb]) {
      seen_bag[nb] = 1;
      parent[nb] = b;
      bfs_order.push_back(nb);
    }
  }

  // Top bag of a var: the first in BFS order holding it -- unique, as the bags
  // holding a var form a connected subtree. below[b]: vars in b's subtree
  vector<int> top_bag(nodes, -1); // var -> bag
  vector<uint32_t> nvars_below(nbags, 0); // bag -> num vars in its subtree
  for(const auto& b: bfs_order) for(const auto& v: bags[b])
    if (top_bag[v] == -1) { top_bag[v] = b; nvars_below[b]++; }
  for(size_t at = bfs_order.size(); at-- > 1;) {
    const int b = bfs_order[at];
    nvars_below[parent[b]] += nvars_below[b];
  }

  // Per tree edge: value of the cut it makes, shared among its adhesion's vars,
  // since the subtree only falls off once all of them are assigned
  vector<double> sep(nodes, 0.0); // var -> separating work done
  vector<char> in_parent(nodes, 0); // var -> is it in the parent bag
  vector<int> adhesion;
  for(const auto& b: bfs_order) {
    if (parent[b] == -1) continue;
    for(const auto& v: bags[parent[b]]) in_parent[v] = 1;
    adhesion.clear();
    for(const auto& v: bags[b]) if (in_parent[v]) adhesion.push_back(v);
    for(const auto& v: bags[parent[b]]) in_parent[v] = 0;
    if (adhesion.empty()) continue;
    const double cut = std::min<double>(nvars_below[b], nodes-nvars_below[b]);
    for(const auto& v: adhesion) sep[v] += cut/(double)adhesion.size();
  }

  // Normalize per TD level, to below 1: this only breaks ties inside a level
  const int max_o = *std::max_element(ord.begin(), ord.end());
  vector<double> level_max(max_o+1, 0.0);
  for(uint32_t i = 0; i < nodes; i++) level_max[ord[i]] = std::max(level_max[ord[i]], sep[i]);
  vector<double> ret(nodes, 0.0);
  for(uint32_t i = 0; i < nodes; i++)
    if (level_max[ord[i]] > 0) ret[i] = 0.999*sep[i]/level_max[ord[i]];

  // Does the tie-break have anything to work with on the level branched first?
  if (print) {
    const int min_o = *std::min_element(ord.begin(), ord.end());
    uint32_t root_vars = 0, root_nosep = 0, root_low = 0;
    for(uint32_t i = 0; i < nodes; i++) if (ord[i] == min_o) {
      root_vars++;
      root_nosep += sep[i] == 0;
      root_low += ret[i] < 0.25;
    }
    verb_print(1, "[td] sep score: top level vars: " << root_vars
        << " of which separate nothing: " << root_nosep
        << " below 25% of best: " << root_low
        << " children of centroid: " << adj[centroid].size()
        << " best sep: " << level_max[min_o]);
  }
  return ret;
}

void Counter::dump_td_cnf(const std::string& base_fname) const {
  // Every component gets its own Counter and TD, possibly on other threads
  static std::atomic<int> dump_num{0};
  const std::string fname = base_fname + "." + std::to_string(dump_num++);
  std::ofstream out(fname);
  if (!out.is_open()) {
    cerr << "ERROR: could not open file for TD CNF dump: " << fname << endl;
    exit(EXIT_FAILURE);
  }
  vector<array<Lit, 2>> bin_cls;
  all_lits(i) {
    Lit const lit(i/2, i%2);
    for(const auto& ws: watches[lit].binaries) {
      if (ws.red() || ws.lit() < lit) continue;
      bin_cls.push_back({lit, ws.lit()});
    }
  }

  out << "p cnf " << nVars() << " "
    << long_irred_cls.size() + unit_cls.size() + bin_cls.size()
    << endl;
  out << "c p show ";
  for(uint32_t i = 1; i < indep_support_end; i++) out << i << " ";
  out << "0" << endl;
  out << "c p optshow ";
  for(uint32_t i = 1; i < opt_indep_support_end; i++) out << i << " ";
  out << "0" << endl;

  for(const auto& t: unit_cls) out << t << " 0" << endl;
  for(const auto& bin: bin_cls) out << bin[0] << " " << bin[1] << " 0" << endl;
  for(const auto& off: long_irred_cls) {
    const Clause& cl = *alloc->ptr(off);
    for(const auto& l: cl) out << l << " ";
    out << "0" << endl;
  }
  cout << "c o [td] Wrote TD-input CNF to file: " << fname << endl;
}

bool Counter::td_decompose() {
  if (!conf.do_td) return false;
  double const my_time = cpu_time();
  if (indep_support_end <= 3 || nVars() <= 20 || nVars() > conf.td_varlim) {
    verb_print(1, "[td] too many/few vars, not running TD");
    return false;
  }
  if (!conf.td_dump_cnf_file.empty()) dump_td_cnf(conf.td_dump_cnf_file);

  auto nodes = opt_indep_support_end-1;
  if (!conf.do_td_use_opt_indep) nodes = indep_support_end-1;

  // Contracting the vars >= nodes never removes an edge between two vars
  // < nodes, so once those alone are over the limit, the TD is skipped below
  // anyway: stop building a graph that can have 100M edges.
  const uint32_t kept = conf.do_td_contract ? nodes : nVars();
  uint64_t kept_edges = 0;
  auto primal = std::make_unique<TWD::Graph>(nVars());
  auto add_edge = [&](const uint32_t a, const uint32_t b) {
    const auto before = primal->numEdges();
    primal->addEdge(a, b);
    if (primal->numEdges() != before && a < kept && b < kept) kept_edges++;
    return kept_edges <= (uint64_t)conf.td_max_edges;
  };
  auto too_many = [&]() {
    verb_print(1, "[td] Too many edges, over " << conf.td_max_edges
        << " among the TD's nodes already while building, skipping TD");
    return false;
  };
  all_lits(i) {
    Lit const l(i/2, i%2 == 0);
    for(const auto& l2: watches[l].binaries) {
      if (!l2.red() && l < l2.lit()) {
        debug_print("bin cl: " << l.var() << " " << l2.lit().var());
        if (!add_edge(l.var()-1, l2.lit().var()-1)) return too_many();
      }
    }
  }

  for(const auto& off: long_irred_cls) {
    Clause& cl = *alloc->ptr(off);
    for(uint32_t i = 0; i < cl.sz; i++) {
      for(uint32_t i2 = i+1; i2 < cl.sz; i2++) {
        debug_print("long cl: " <<  cl[i].var() << " " << cl[i2].var());
        if (!add_edge(cl[i].var()-1, cl[i2].var()-1)) return too_many();
      }
    }
  }
  if (conf.do_td_contract) {
    for(uint32_t i = nodes; i < nVars(); i++) {
      primal->contract(i, conf.td_max_edges*100);
      if (primal->numEdges() > conf.td_max_edges*100 ) break;
    }
  }
  verb_print(1, "[td] nodes: " << nodes << " nvars: " << nVars() << " edges: " << primal->numEdges());

  const uint64_t n = (uint64_t)nVars()*(uint64_t)nVars();
  const double density = (double)primal->numEdges()/(double)n;
  const double edge_var_ratio = (double)primal->numEdges()/(double)nVars();
  verb_print(1, "[td] Primal graph  "
    << " nodes: " << primal->numNodes()
    << " edges: " <<  primal->numEdges()
    << " density: " << std::fixed << setprecision(3) << density
    << " edge/var: " << std::fixed << setprecision(3) << edge_var_ratio);
  if (primal->numEdges() > conf.td_max_edges) {
    verb_print(1, "[td] Too many edges, " << primal->numEdges() << " skipping TD");
    return false;
  }
  if (density > conf.td_max_density) {
    verb_print(1, "[td] Density is too high, " << density << " skipping TD");
    return false;
  }
  if (edge_var_ratio > conf.td_max_edge_var_ratio) {
    verb_print(1, "[td] edge/var ratio is too high (" << edge_var_ratio  << "), not running TD");
    return false;
  }

  std::unique_ptr<TWD::Graph> primal_alt = nullptr;
  if (conf.do_td_contract) {
    primal_alt = std::make_unique<TWD::Graph>(nodes);
    for(uint32_t i = 0 ; i < nodes; i++) {
      const auto& k = primal->get_adj_list()[i];
      for(const auto& i2: k) {
        if (i2 < (int)nodes)
          primal_alt->addEdge(i, i2);
      }
    }
  } else primal_alt = std::move(primal);
  primal.reset();

  if (!primal_alt->isConnected() && !conf.disconnected_allowed) {
    cerr << "ERROR: Primal graph is not connected, this is NOT going to go well!" << endl;
    cerr << "ERROR: Counter should NOT be fed a disconnected CNF" << endl;
    release_assert(false);
  }

  // run FlowCutter
  verb_print(2, "[td] FlowCutter is running...");
  TWD::IFlowCutter fc(primal_alt->numNodes(), primal_alt->numEdges(), conf.verb);
  fc.importGraph(*primal_alt);

  // Notice that this graph returned is VERY different
  auto td = fc.constructTD(conf.td_steps, conf.td_iters, conf.td_band_pct, conf.td_dense_pct);

  compute_td_score(td, conf.do_td_contract ? nodes : nVars(), true);
  verb_print(1, "[td] decompose time: " << cpu_time() - my_time);
  return true;
}

template<typename Fn>
void Counter::deal_with_irred_cls(const Cube& c, Fn fn) {
  vector<Lit> tmp;
  // Long cls
  for(const auto& off: long_irred_cls) {
    const Clause& cl = *alloc->ptr(off);
    tmp.assign(cl.begin(), cl.end());
    fn(tmp);
  }
  // Bin cls
  all_lits(i) {
    Lit const l(i/2, i%2);
    for(const auto& l2: watches[l].binaries) {
      if (l2.irred() && l < l2.lit()) {
        tmp = {l, l2.lit()};
        fn(tmp);
      }
    }
  }
  // Unit cls
  for(const auto& l: unit_cls) {
    tmp = {l};
    fn(tmp);
  }
  // The cube (negated)
  for(const auto& l: c.cnf) {
    tmp = {l.neg()};
    fn(tmp);
  }
}

// Self-check count with CMS only
FF Counter::check_count_cms(const Cube& c) {
  verb_print(1, "Checking cube count with CMS (no verb, no restart)");
  CMSat::SATSolver test_solver;
  test_solver.new_vars(nVars());
  deal_with_irred_cls(c, [&](const vector<Lit>& tmp) {
    test_solver.add_clause(ganak_to_cms_cl(tmp));
  });
  auto cnt = fg->zero();
  vector<CMSat::Lit> ban;
  while(true) {
    auto ret = test_solver.solve();
    if (ret == CMSat::l_False) break;
    auto this_cnt = fg->one();
    if (weighted()) {
      for(uint32_t i = 0; i < opt_indep_support_end-1; i++) {
        Lit const l(i+1, test_solver.get_model()[i] == CMSat::l_True);
        *this_cnt *= *get_weight(l);
      }
    }
    *cnt += *this_cnt;
    ban.clear();
    for(uint32_t i = 0; i < indep_support_end-1; i++) {
      ban.emplace_back(i, test_solver.get_model()[i] == CMSat::l_True);
    }
    test_solver.add_clause(ban);
  }
  return cnt;
}

void Counter::disable_smaller_cube_if_overlap(uint32_t i, uint32_t i2, vector<Cube>& cubes) {
  if (cubes[i].cnf.size() < cubes[i2].cnf.size()) std::swap(i, i2);
  auto c1 = ganak_to_cms_cl(cubes[i].cnf);
  auto c2 = ganak_to_cms_cl(cubes[i2].cnf);
  std::set<CMSat::Lit> assumps;
  bool unsat = false;
  for(const auto& l: c1) {
    if (assumps.count(~l)) continue;
    if (assumps.count(l)) {unsat = true; break;}
    assumps.insert(~l);
  }
  auto sz = assumps.size();
  if (unsat) return;
  for(const auto& l: c2) {
    if (assumps.count(~l)) continue;
    if (assumps.count(l)) {unsat = true; break;}
    assumps.insert(~l);
  }
  if (unsat) return;

  bool overlap = false;
  if (assumps.size() == sz) {
    // We didn't add anything to it, so it's definitely SAT
    overlap = true;
  }
  if (!overlap) {
    vector<CMSat::Lit> const ass(assumps.begin(), assumps.end());
    auto ret = sat_solver->solve(&ass);
    if (ret != CMSat::l_False) overlap = true;
  }

  if (overlap) {
    verb_print(2, "Two cubes overlap.");
    verb_print(2, "c1: " << c1);
    verb_print(2, "c2: " << c2);
    uint32_t const to_disable = weight_larger_than(cubes[i].cnt, cubes[i2].cnt) ? i2 : i;
    cubes[to_disable].enabled = false;
    verb_print(2, "Disabled cube " << cubes[to_disable]);
  }
}

void Counter::print_and_check_cubes(vector<Cube>& cubes) {
  verb_print(2, "cubes     : ");
  for(const auto&c: cubes) verb_print(2, "-> " << c);
  if (conf.do_cube_check_count || must_check_count) {
    check_exact_field(fg);
    for(const auto& c: cubes) {
      FF const check_cnt = check_count_cms(c);
      cout << "checking cube [ " << c << " ] " << endl;
      cout << "----> check_cnt: " << *check_cnt << endl;
      cout << "----> cube cnt : " << *c.cnt << endl;
      assert(fg->exact());
      assert(*check_cnt == *c.cnt);
    }
  }
}

void Counter::disable_cubes_if_overlap(vector<Cube>& cubes) {
  for(uint32_t i = 0; i < cubes.size(); i++) {
    if (!cubes[i].enabled) continue;
    for(uint32_t i2 = i+1; i2 < cubes.size(); i2++) {
      if (!cubes[i2].enabled) continue;
      disable_smaller_cube_if_overlap(i, i2, cubes);
      if (!cubes[i].enabled) break;
    }
  }
}

Counter::ExtendResult Counter::cube_try_extend_by_lit(const Lit torem, const Cube& c) {
  verb_print(3, "[cube-ext] Trying to remove " << torem << " from cube " << c);

  // Prop all but torem
  for(const auto& l: c.cnf) {
    if (l == torem) continue;
    if (v_val(l.neg()) == T_TRI) continue;
    if (v_val(l.neg()) == F_TRI) return ExtendResult::CANNOT_EXTEND; // don't want to deal with this
    v_enqueue(l.neg());
  }
  bool const ret = v_propagate();
  assert(ret);

  if (v_val(torem) == F_TRI) {
    verb_print(2, "[cube-ext] Cube  can have " << torem << " removed, but no count change.");
    return ExtendResult::REMOVE;
  }
  if (v_val(torem) != X_TRI) {
    verb_print(1, "[cube-ext] Weeeeirrrddd --- " << torem << " ?????");
    return ExtendResult::CANNOT_EXTEND;
  }

  // Check if torem doesn't occur anymore
  //
  // TODO: e.g a=b could be true because of the variables set, which could
  //        remove clauses that torem/~torem is inside. So we could do more...
  for(const auto& l: {torem, torem.neg()}) {
    for(const auto& ws: watches[l].binaries) {
      if (ws.red()) continue;
      if (v_val(ws.lit()) == X_TRI) return ExtendResult::CANNOT_EXTEND;
    }
    for(const auto& ws: occ[l.raw()]) {
      Clause& cl = *alloc->ptr(ws.off);
      if (!std::any_of(cl.begin(), cl.end(), [this](Lit cl_lit) { return v_val(cl_lit) == T_TRI; })) {
        verb_print(3, "[cube-ext] Cube can't have " << torem << " removed");
        return ExtendResult::CANNOT_EXTEND;
      }
    }
  }
  verb_print(2, "[cube-ext] Cube  can have " << torem << " removed AND count doubled");
  return ExtendResult::REMOVE_AND_DOUBLE;
}

bool Counter::clash_cubes(const set<Lit>& c1, const set<Lit>& c2) {
  return std::any_of(c1.begin(), c1.end(), [&](Lit l) { return c2.count(l.neg()); });
}

void Counter::symm_cubes(vector<Cube>& cubes) {
  vector<Cube> extra_cubes;
  for(const auto& c: cubes) {
    if (!c.enabled) continue;
    set<Lit> const orig_cube(c.cnf.begin(), c.cnf.end());

    for(const auto& gen: generators) {
      set<Lit> symm_cube;
      vector<Lit> tmp;
      uint32_t mapped = 0;
      for(const auto& l: orig_cube) {
        auto it = gen.find(l);
        if (it != gen.end()) {
          mapped++;
          tmp.push_back(l);
          symm_cube.insert(it->second);
        } else {
          symm_cube.insert(l);
        }
      }
      if (mapped <= 0) continue; // need at least 1 for clash
      if (symm_cube == orig_cube) continue; // same no clash

      if (conf.verb >= 2) {
        cout << "c o [rst-symm-map] generator applied: ";
        for(const auto& l: gen) {
          cout << l.first << " -> " << l.second << " :: ";
        }
        cout << endl;
      }

      /* if (!clash_cubes(symm_cube, orig_cube)) continue; // must clash */
      verb_print(2, "[rst-symm-map] mapped lits: " << tmp);
      verb_print(2, " -->> Old cube:" << orig_cube);
      verb_print(2, " -->> New cube:" << symm_cube);
      extra_cubes.emplace_back(
          vector<Lit>(symm_cube.begin(), symm_cube.end()), c.cnt, true);
      stats.num_cubes_symm++;
    }
  }
  cubes.insert(cubes.end(), extra_cubes.begin(), extra_cubes.end());
}

void Counter::extend_cubes(vector<Cube>& cubes) {
  verb_print(2, "[rst-cube-ext] Extending cubes.");
  assert(occ.empty());
  assert(occ_cls.empty());
  auto my_time = cpu_time();
  const auto before_ext = stats.cube_lit_extend;
  const auto before_rem = stats.cube_lit_rem;

  occ.resize((nVars()+1)*2);
  attach_occ(long_irred_cls, false);

  v_backup();
  vivif_setup();

  for(auto& c: cubes) {
    verb_print(2, "--> Working cube: " << c);
    bool go_again = true;
    while (go_again) {
      go_again = false;
      Cube const c2 = c;
      for(const auto& l: c2.cnf) {
        v_new_lev();
        auto ret = cube_try_extend_by_lit(l, c2);
        v_backtrack();

        if (ret != ExtendResult::CANNOT_EXTEND) {
          if (ret == ExtendResult::REMOVE_AND_DOUBLE) {
            verb_print(2, COLRED "Cube " << c << " can have " << l << " removed, with cnt change" << COLDEF);
            if (weighted()) {
              // l is a BLOCKING literal (negation of model assignment).
              // l.neg() is the MODEL literal whose weight was originally multiplied in.
              // After removing l, both polarities are free:
              //   new_cnt = old_cnt / weight(l.neg()) * (weight(l) + weight(l.neg()))
              FF const orig_w = get_weight(l.neg())->dup();
              FF combined = get_weight(l)->dup();
              *combined += *get_weight(l.neg());
              *c.cnt /= *orig_w;
              *c.cnt *= *combined;
            } else *c.cnt *= *two;
            stats.cube_lit_extend++;
          } else {
            assert(ret == ExtendResult::REMOVE);
            stats.cube_lit_rem++;
          }
          c.cnf.erase(std::find(c.cnf.begin(), c.cnf.end(), l));
          go_again = true;
          break;
        }
      }
    }
    verb_print(2, "--> Final cube:   " << c);
  }
  occ.clear();
  occ_cls.clear();
  v_restore();
  verb_print(2, "[rst-cube-ext] Extended cubes. lit-rem: "
      << setw(4) << stats.cube_lit_rem - before_rem
      << " lit-ext: " << setw(4) << stats.cube_lit_extend - before_ext
      << " T: " << (cpu_time() - my_time));
}

uint32_t Counter::disable_small_cubes(vector<Cube>& cubes) const {
  uint32_t disabled = 0;
  std::sort(cubes.begin(), cubes.end(), [](const Cube& a, const Cube& b) {
      return a.lbd < b.lbd;
  });
  uint32_t enabled_so_far = 0;
  for(auto & c : cubes) {
    if (!c.enabled) continue;
    if (enabled_so_far < conf.max_num_cubes_per_restart
        || c.lbd <= conf.lbd_cutoff_always_keep_cube
        || c.cnf.size() <= conf.lbd_cutoff_always_keep_cube) { // reuses lbd cutoff as size cutoff intentionally
      enabled_so_far++;
      continue;
    }
    c.enabled = false;
    disabled++;
  }
  return disabled;
}

// Resolution-based cube merging: if two cubes differ in exactly one variable
// (same var, opposite blocking-literal signs), they can be resolved into one
// cube without that variable. Counts are summed. Loops until fixpoint.
void Counter::try_resolve_cubes(vector<Cube>& cubes) {
  auto my_time = cpu_time();
  const auto before = stats.num_cubes_resolved;
  bool changed = true;
  while (changed) {
    changed = false;
    for (uint32_t i = 0; i < cubes.size() && !changed; i++) {
      if (!cubes[i].enabled) continue;
      for (uint32_t j = i+1; j < cubes.size() && !changed; j++) {
        if (!cubes[j].enabled) continue;
        const auto& a = cubes[i].cnf;
        const auto& b = cubes[j].cnf;
        if (a.size() != b.size()) continue;

        // Build var->lit map for b
        std::unordered_map<uint32_t, Lit> bmap;
        bmap.reserve(b.size());
        for (const auto& l : b) bmap[l.var()] = l;

        // Find the one literal that differs (same var, opposite sign)
        Lit diff_a = Lit(0, false);
        uint32_t ndiff = 0;
        bool bad = false;
        for (const auto& la : a) {
          auto it = bmap.find(la.var());
          if (it == bmap.end()) { bad = true; break; }
          if (it->second != la) {
            if (it->second != la.neg()) { bad = true; break; }
            ndiff++;
            diff_a = la;
          }
        }
        if (bad || ndiff != 1) continue;

        // Merge: remove diff_a from cube i, combine counts, disable cube j
        *cubes[i].cnt += *cubes[j].cnt;
        cubes[i].cnf.erase(std::find(cubes[i].cnf.begin(), cubes[i].cnf.end(), diff_a));
        cubes[i].lbd = calc_lbd(cubes[i].cnf);
        cubes[j].enabled = false;
        stats.num_cubes_resolved++;
        changed = true;
        verb_print(2, "[cube-res] Resolved cube " << i << " and " << j
            << " on var " << diff_a.var());
      }
    }
  }
  if (stats.num_cubes_resolved > before) {
    verb_print(2, "[cube-res] Resolved " << (stats.num_cubes_resolved - before)
        << " cubes this restart. T: " << (cpu_time() - my_time));
  }
}

// Failed-literal probing for cube strengthening: for each blocking literal l
// in the cube, test if assuming the opposite (model assignment = l.neg()) is
// UNSAT under the other cube model assumptions. If UNSAT, l is redundant in
// the blocking clause (the model assignment is forced) and can be dropped.
// Count is unchanged.
void Counter::cube_strengthen_by_flp(vector<Cube>& cubes) {
  auto my_time = cpu_time();
  const auto before = stats.cube_lit_flp;
  for (auto& c : cubes) {
    if (!c.enabled) continue;
    bool changed = true;
    while (changed) {
      changed = false;
      for (uint32_t i = 0; i < c.cnf.size(); i++) {
        // Assumptions: model values for all other literals, opposite for i
        // Blocking literal l = ¬(model_value). Model assumption = ~ganak_to_cms_lit(l).
        // Opposite-of-model assumption for l = ganak_to_cms_lit(l).
        vector<CMSat::Lit> ass;
        ass.reserve(c.cnf.size());
        for (uint32_t j = 0; j < c.cnf.size(); j++) {
          const Lit lj = c.cnf[j];
          ass.push_back(j == i ? ganak_to_cms_lit(lj) : ~ganak_to_cms_lit(lj));
        }
        if (sat_solver->solve(&ass) == CMSat::l_False) {
          // Opposite of model for c.cnf[i] is UNSAT → model value is forced → remove
          verb_print(2, "[cube-flp] Removing forced blocking lit " << c.cnf[i] << " from cube");
          c.cnf.erase(c.cnf.begin() + i);
          stats.cube_lit_flp++;
          changed = true;
          break;
        }
      }
    }
  }
  verb_print(2, "[cube-flp] FLP removed " << (stats.cube_lit_flp - before)
      << " literals. T: " << (cpu_time() - my_time));
}

FF Counter::do_appmc_count() {
  assert(!weighted());
  is_approximate = true;
  ApproxMC::AppMC appmc(fg);
  appmc.new_vars(nVars());
  appmc.set_verbosity(std::max<int>(0, conf.verb));
  appmc.set_epsilon(conf.appmc_epsilon);
  appmc.set_delta(conf.delta);
  appmc.set_seed(conf.seed);

  for(const auto& l: unit_cls)
    appmc.add_clause(ganak_to_cms_cl({l}));

  for(const auto& off: long_irred_cls) {
    const Clause& c = *alloc->ptr(off);
    appmc.add_clause(ganak_to_cms_cl(c));
  }

  all_lits(lit_i) {
    Lit const l(lit_i/2, lit_i%2);
    for(const auto& l2: watches[l].binaries) {
      if (l < l2.lit()) {
        if (l2.irred()) appmc.add_clause(ganak_to_cms_cl({l, l2.lit()}));
        else appmc.add_red_clause(ganak_to_cms_cl({l, l2.lit()}));
      }
    }
  }
  for(const auto& off: long_red_cls) {
    const Clause& c = *alloc->ptr(off);
    appmc.add_red_clause(ganak_to_cms_cl(c));
  }
  vector<uint32_t> indep(indep_support_end > 0 ? indep_support_end - 1 : 0);
  std::iota(indep.begin(), indep.end(), 0);
  appmc.set_sampl_vars(indep);
  ApproxMC::SolCount const appmc_cnt = appmc.count();

  mpz_class num_sols(2);
  mpz_pow_ui(num_sols.get_mpz_t(), num_sols.get_mpz_t(), appmc_cnt.hashCount);
  num_sols *= mpz_class(static_cast<unsigned long>(appmc_cnt.cellSolCount));
  verb_print(1, "[appmc] ApproxMC count: " << num_sols);
  return std::make_unique<ArjunNS::FMpz>(num_sols);
}

FF Counter::count_using_cms() {
  auto cnt = fg->zero();
  auto ret = sat_solver->solve();
  assert(ret != CMSat::l_Undef);
  while(ret == CMSat::l_True) {
    auto this_cnt = fg->one();
    auto sol = sat_solver->get_model();
    if (weighted())
      for(int i = 0; i < (int)opt_indep_support_end-1; i++) {
        assert(sol[i] != CMSat::l_Undef);
        Lit const l = Lit(i+1, (sol[i] == CMSat::l_True));
        assert(get_weight(l) != nullptr);
        *this_cnt *= *get_weight(l);
      }
    *cnt += *this_cnt;
    vector<CMSat::Lit> ban;
    for(int j = 0; j < (int)indep_support_end-1; j++)
      ban.emplace_back(j, sol[j] == CMSat::l_True);
    sat_solver->add_clause(ban);
    ret = sat_solver->solve();
    assert(ret != CMSat::l_Undef);
  }
  if (conf.verb > 0) sat_solver->print_stats();
  return cnt;
}

void Counter::fix_weights() {
  if (!weighted()) {
    for(const auto& w: var_weights) release_assert(w == nullptr);
    for(const auto& w: weights) release_assert(w == nullptr);
    return;
  }

  for (uint32_t v = 1; v < opt_indep_support_end; v++) {
    FF& w0 = weights[Lit(v, false).raw()];
    FF& w1 = weights[Lit(v, true).raw()];
    if (w0 == nullptr && w1 == nullptr) {
      w0 = fg->one();
      w1 = fg->one();
    } else if (w0 == nullptr) {
      w0 = fg->one();
      *w0 -= *w1;
    } else if (w1 == nullptr) {
      w1 = fg->one();
      *w1 -= *w0;
    }
  }
  for(uint32_t v = 1; v < indep_support_end; v++) {
    var_weights[v] = get_weight(Lit(v, false))->dup();
    *var_weights[v] += *get_weight(Lit(v, true));
  }
  debug_print("Fixed weights via " << __func__);
}

FF Counter::outer_count() {
  fix_weights();
  if (!conf.compile_fname.empty()) compiler = make_ddnnf_compiler(*this, conf.compile_fname);
  if (!ok) {
    compiler->finalize_and_write(/*unsat=*/true);
    return fg->zero();
  }

  auto cnt = fg->zero();
  Timer t;
  // Thresholds: if less than appmc_min_time_thresh seconds remain,
  // give ApproxMC appmc_fallback_time seconds
  constexpr double appmc_min_time_thresh = 500.0;
  constexpr double appmc_fallback_time   = 300.0;
  if (!weighted() && conf.appmc_timeout > 0) {
    double time_remain = std::max<double>(conf.appmc_timeout-cpu_time(), 0);
    if (conf.appmc_timeout > appmc_min_time_thresh && time_remain < appmc_min_time_thresh) {
      verb_print(1, "[appmc] Too little time would be given to ganak: " << time_remain
          << " adjusting to: " << appmc_fallback_time);
      time_remain = appmc_fallback_time;
    }
    verb_print(1, "[appmc] timeout set to: " << time_remain);
    if (time_remain == 0) {
      verb_print(1, "[appmc] No time left, disabling TD and HC, we'll run ApproxMC immediately, no need to compute it");
      conf.do_td = 0;
      conf.do_hyper = 0;
    }
    t.set_timeout(appmc_timeout_fired, time_remain);
  }

  verb_print(1, "Sampling set size: " << ((indep_support_end>0) ? (indep_support_end-1) : 0));
  verb_print(1, "Opt sampling set size: " << ((opt_indep_support_end>0) ? (opt_indep_support_end-1) : 0));
  init_activity_scores();
  if (conf.verb) stats.print_short_formula_info(this);
  if (indep_support_end <= 6 && compiler->allows_cms_shortcut()) return count_using_cms();
  auto ret = sat_solver->solve();

  start_time = cpu_time();
  count_wall_start = std::chrono::steady_clock::now();
  bool done = false;
  while(ret == CMSat::l_True) {
    init_and_preproc();
    auto cubes = one_restart_count();
    if (cubes.size() == 1 && cubes[0].cnf.empty()) done = true;
    CHECK_PROPAGATED_DO(check_all_propagated_conflicted());
    stats.num_cubes_orig += cubes.size();

    // Extend, tighten, symm, disable cubes
    if (!done && conf.do_extend_cubes) extend_cubes(cubes);
    if (!done && conf.do_cube_flp) cube_strengthen_by_flp(cubes);
    if (!done && conf.do_cube_resolve) try_resolve_cubes(cubes);
    disable_cubes_if_overlap(cubes);
    symm_cubes(cubes);
    print_and_check_cubes(cubes);
    disable_cubes_if_overlap(cubes);
    if (conf.do_small_cube_disable) {
      const auto disabled = disable_small_cubes(cubes);
      verb_print(2, "[rst-cube] Disabled " << disabled << " small cubes.");
    }

    // Add cubes to count, Ganak & CMS
    auto cubes_cnt_this_rst = fg->zero();
    uint32_t num_cubes_final_this_rst = 0;
    for(const auto&c: cubes) {
      if (!c.enabled) continue;
      num_cubes_final_this_rst++;
      *cnt += *c.cnt;
      *cubes_cnt_this_rst += *c.cnt;
      stats.num_cubes_final++;
    }
    verb_print(1,"[rst-cube] Num restarts: " << stats.num_restarts
        << " orig cubes this rst: " << cubes.size()
        << " final cubes this rst: " << num_cubes_final_this_rst
        << " total orig cubes: " << stats.num_cubes_orig
        << " total final cubes: " << stats.num_cubes_final
        /* << " total so far: " << *cnt */
        /* << " this rst: " << *cubes_cnt_this_rst */
    );

    // Add cubes to counter
    for(auto it = cubes.rbegin(); it != cubes.rend(); it++) if (it->enabled) {
      add_irred_cl(it->cnf);
      verb_print(2,  "[rst-cube] added cube CL to GANAK: " << it->cnf
          << " -- symm: " << it->symm
          /* << " cnt: " << *it->cnt */
          );
    }
    ret = sat_solver->solve();
    if (ret == CMSat::l_False) {ok = false; done = true; break;}
    toplevel_vivify_subsume_fullprobe();
    if (appmc_timeout_fired) break;
  }

  if (!done && ret == CMSat::l_True) {
    if (weighted()) {
      cerr << "ERROR: Not done, so we should be doing appmc, but it's weighted!!!" << endl;
      exit(EXIT_FAILURE);
    } else *cnt += *do_appmc_count();
  }
  compiler->finalize_and_write(/*unsat=*/false);
  collect_bce_stats();
  bce = nullptr;
  print_sweep_stats();
  if (conf.verb && comp_manager) stats.print_short(this, comp_manager->get_cache());
  return cnt;
}

void Counter::toplevel_vivify_subsume_fullprobe() {
    if (conf.do_vivify &&
        stats.num_restarts % conf.vivif_outer_every_n == 0 && stats.num_restarts > 0) {
      double const my_time = cpu_time();
      init_and_preproc(); // TODO this sets up component analysis, but that's not really needed

      // Now vifif, subsume, and full prob
      vivify_all(true, true);
      subsume_all();
      toplevel_full_probe();
      verb_print(2, "[rst-vivif] Outer vivified/subsumed/probed all. T: " << (cpu_time() - my_time));
    }
}

vector<Cube> Counter::one_restart_count() {
  if (indep_support_end == std::numeric_limits<uint32_t>::max()) {
    indep_support_end = nVars()+1;
    opt_indep_support_end = nVars()+1;
  }
  mini_cubes.clear();
  assert(opt_indep_support_end >= indep_support_end);

  if (tdscore.empty() && nVars() > 10 && (conf.do_td || conf.do_hyper)
      && indep_support_end-1 >= td_at_or_above_indep) {
    tdscore.resize(nVars()+1, 0);
    const bool td_ran = td_decompose();
    const bool td_guides = td_ran && td_weight > 0;
    const bool hc = conf.do_hyper == 4 || (conf.do_hyper == 2 && !td_guides);
    hc_ran = hc;
    const char* hc_res = hc ? hyper_cut() : "td-guides";
    if (conf.do_hyper) verb_print(1, "[hc] decision: ran: " << hc << " result: " << hc_res
        << " td_ran: " << td_ran << " td_weight: " << (td_ran ? td_weight : 0));
    td_scored = std::any_of(tdscore.begin(), tdscore.end(), [](double s) { return s != 0; });
  }
  count_loop();
  if (conf.verb >= 3) stats.print_short(this, comp_manager->get_cache());
  return mini_cubes;
}

static const char* hc_kahypar_conf_quality = R"(
mode=recursive
objective=km1
seed=-1
cmaxnet=-1
vcycles=0
p-use-sparsifier=true
p-sparsifier-min-median-he-size=28
p-sparsifier-max-hyperedge-size=1200
p-sparsifier-max-cluster-size=10
p-sparsifier-min-cluster-size=2
p-sparsifier-num-hash-func=5
p-sparsifier-combined-num-hash-func=100
p-detect-communities=true
p-detect-communities-in-ip=false
p-reuse-communities=false
p-max-louvain-pass-iterations=100
p-min-eps-improvement=0.0001
p-louvain-edge-weight=hybrid
p-large-he-threshold=1000
p-smallest-maxnet-threshold=50000
p-maxnet-removal-factor=0.01
c-type=heavy_lazy
c-s=3.25
c-t=160
c-rating-score=heavy_edge
c-rating-use-communities=true
c-rating-heavy_node_penalty=multiplicative
c-rating-acceptance-criterion=best
c-fixed-vertex-acceptance-criterion=free_vertex_only
i-mode=direct
i-technique=flat
i-algo=pool
i-runs=20
i-bp-algorithm=worst_fit
i-bp-heuristic-prepacking=false
i-bp-early-restart=true
i-bp-late-restart=true
i-r-type=twoway_fm
i-r-runs=-1
i-r-fm-stop=simple
i-r-fm-stop-i=50
r-type=twoway_fm_hyperflow_cutter
r-runs=-1
r-fm-stop=adaptive_opt
r-fm-stop-alpha=1
r-fm-stop-i=350
r-flow-execution-policy=exponential
r-hfc-size-constraint=mf-style
r-hfc-scaling=16
r-hfc-distance-based-piercing=true
r-hfc-mbc=true)";

// No sparsifier, no flows, fewer initial partitionings: the deeper, smaller
// bisections don't need the quality preset.
static const char* hc_kahypar_conf_fast = R"(
mode=recursive
objective=km1
seed=-1
cmaxnet=-1
vcycles=0
p-use-sparsifier=false
p-detect-communities=true
p-detect-communities-in-ip=false
p-reuse-communities=false
p-max-louvain-pass-iterations=100
p-min-eps-improvement=0.0001
p-louvain-edge-weight=hybrid
p-large-he-threshold=1000
p-smallest-maxnet-threshold=50000
p-maxnet-removal-factor=0.01
c-type=heavy_lazy
c-s=3.25
c-t=160
c-rating-score=heavy_edge
c-rating-use-communities=true
c-rating-heavy_node_penalty=multiplicative
c-rating-acceptance-criterion=best
c-fixed-vertex-acceptance-criterion=free_vertex_only
i-mode=direct
i-technique=flat
i-algo=pool
i-runs=5
i-bp-algorithm=worst_fit
i-bp-heuristic-prepacking=false
i-bp-early-restart=true
i-bp-late-restart=true
i-r-type=twoway_fm
i-r-runs=-1
i-r-fm-stop=simple
i-r-fm-stop-i=50
r-type=twoway_fm
r-runs=-1
r-fm-stop=adaptive_opt
r-fm-stop-alpha=1
r-fm-stop-i=350
r-flow-execution-policy=exponential)";

// KaHyPar keeps global timing state (Timer::instance()), so one call at a time.
static std::mutex hc_kahypar_mutex;

// Nested dissection of the irred clauses with KaHyPar. Vars in the separator
// of the bisection at depth d get a score that falls with d, like the TD
// score falls with the distance from the centroid. Work is capped by what is
// handed to KaHyPar, never by time.
const char* Counter::hyper_cut() {
  if (nVars() > conf.td_varlim*50 || nVars() < 20 || indep_support_end <= 3) return "size-limit";
  const double my_time = cpu_time();

  vector<vector<uint32_t>> cls;
  all_lits(i) {
    const Lit l(i/2, i%2);
    for(const auto& ws: watches[l].binaries)
      if (ws.irred() && l < ws.lit()) cls.push_back({l.var(), ws.lit().var()});
  }
  for(const auto& off: long_irred_cls) {
    const Clause& cl = *alloc->ptr(off);
    vector<uint32_t> vs;
    for(const auto& l: cl) vs.push_back(l.var());
    cls.push_back(std::move(vs));
  }

  kahypar_context_t* context = kahypar_context_new();
  kahypar_supress_output(context, true);
  kahypar_configure_context_from_string(context,
      conf.hc_conf == 0 ? hc_kahypar_conf_quality : hc_kahypar_conf_fast);
  kahypar_set_seed(context, 42);

  vector<int> cut_depth(nVars()+1, -1);
  vector<uint32_t> he_of(nVars()+1, 0);
  vector<uint32_t> pins_of(nVars()+1, 0);
  struct Part { vector<uint32_t> cls; int depth; };
  std::deque<Part> todo;
  todo.push_back({vector<uint32_t>(cls.size()), 0});
  std::iota(todo.back().cls.begin(), todo.back().cls.end(), 0);

  uint64_t pins_used = 0;
  uint64_t sq_used = 0;
  uint32_t calls = 0;
  int max_depth = -1;
  int budget_depth = -1;
  uint32_t top_cut = 0;
  uint32_t top_he = 0;
  bool flat = false;
  vector<uint32_t> he_vars;
  vector<uint32_t> he_vars_of(nVars()+1);
  vector<size_t> h_indices;
  vector<kahypar_hyperedge_id_t> pins;
  vector<kahypar_hyperedge_weight_t> he_weights;
  vector<kahypar_partition_id_t> partition;
  while (!todo.empty()) {
    Part p = std::move(todo.front());
    todo.pop_front();
    if (p.depth >= conf.hc_max_depth || p.cls.size() < (size_t)conf.hc_min_cls) continue;

    he_vars.clear();
    for(const auto& c: p.cls) for(const auto& v: cls[c]) {
      if (cut_depth[v] != -1) continue;
      if (pins_of[v]++ == 0) he_vars.push_back(v);
    }
    uint32_t n_he = 0;
    uint64_t n_pins = 0;
    uint64_t sq_pins = 0;
    uint32_t n_big = 0;
    for(const auto& v: he_vars) {
      // A var in a huge share of the clauses is cut by any bisection, and it
      // would dominate KaHyPar's work: put it into the separator up front
      if (pins_of[v] > (uint32_t)conf.hc_max_net) {
        cut_depth[v] = p.depth;
        max_depth = std::max(max_depth, p.depth);
        n_big++;
        he_of[v] = std::numeric_limits<uint32_t>::max();
      } else if (pins_of[v] >= 2) {
        he_vars_of[n_he] = v;
        he_of[v] = n_he++;
        n_pins += pins_of[v];
        sq_pins += (uint64_t)pins_of[v]*pins_of[v];
      } else he_of[v] = std::numeric_limits<uint32_t>::max();
    }
    constexpr uint32_t none = std::numeric_limits<uint32_t>::max();
    // Dual: vertex = var, net = clause. Far fewer vertices, small nets, cheap
    // for KaHyPar. It minimizes cut clauses, the separator is then the vars
    // of the cut clauses on one side.
    if (conf.hc_dual) {
      sq_pins = 0;
      n_pins = 0;
      for(const auto& c: p.cls) {
        uint32_t k = 0;
        for(const auto& v: cls[c]) k += cut_depth[v] == -1 && he_of[v] != none;
        if (k >= 2 && k <= (uint32_t)conf.hc_max_net) { n_pins += k; sq_pins += (uint64_t)k*k; }
      }
    }
    if (n_he < 2 || pins_used + n_pins > conf.hc_pin_budget || sq_used + sq_pins > conf.hc_sq_budget) {
      for(const auto& v: he_vars) pins_of[v] = 0;
      if (p.depth == 0) { flat = true; budget_depth = 0; break; }
      if (n_he >= 2) {
        budget_depth = p.depth;
        break; // BFS order: nothing later is worth more
      }
      continue;
    }
    pins_used += n_pins;
    sq_used += sq_pins;

    uint32_t n_vert;
    uint32_t n_nets;
    if (!conf.hc_dual) {
      n_vert = p.cls.size();
      n_nets = n_he;
      h_indices.assign(n_he+1, 0);
      for(const auto& v: he_vars) if (he_of[v] != none) h_indices[he_of[v]+1] = pins_of[v];
      for(uint32_t i = 0; i < n_he; i++) h_indices[i+1] += h_indices[i];
      pins.resize(n_pins);
      he_weights.resize(n_he);
      vector<size_t> at(h_indices.begin(), h_indices.end()-1);
      for(uint32_t ci = 0; ci < p.cls.size(); ci++) for(const auto& v: cls[p.cls[ci]]) {
        if (cut_depth[v] != -1 || he_of[v] == none) continue;
        pins[at[he_of[v]]++] = ci;
      }
      for(const auto& v: he_vars) if (he_of[v] != none)
        he_weights[he_of[v]] = v < opt_indep_support_end ? 1 : conf.hc_nonind_w;
    } else {
      n_vert = n_he;
      n_nets = 0;
      h_indices.assign(1, 0);
      pins.clear();
      for(const auto& c: p.cls) {
        const size_t start = pins.size();
        for(const auto& v: cls[c]) if (cut_depth[v] == -1 && he_of[v] != none) pins.push_back(he_of[v]);
        // a huge clause would be cut by any bisection, leave it out
        if (pins.size()-start < 2 || pins.size()-start > (size_t)conf.hc_max_net) {
          pins.resize(start);
          continue;
        }
        h_indices.push_back(pins.size());
        n_nets++;
      }
      he_weights.assign(n_nets, 1);
    }

    // KaHyPar before cb9b447e crashes on a hypergraph without nets
    if (n_vert < 2 || n_nets == 0) {
      for(const auto& v: he_vars) pins_of[v] = 0;
      if (p.depth == 0) { flat = true; break; }
      continue;
    }
    if (p.depth == 0 && !conf.hc_dump_fname.empty()) {
      std::ofstream f(conf.hc_dump_fname);
      f << n_nets << " " << n_vert << " 1" << endl;
      for(uint32_t he = 0; he < n_nets; he++) {
        f << he_weights[he];
        for(size_t i = h_indices[he]; i < h_indices[he+1]; i++) f << " " << pins[i]+1;
        f << endl;
      }
      verb_print(1, "[hc] wrote top hypergraph to " << conf.hc_dump_fname);
    }
    partition.assign(n_vert, -1);
    kahypar_hyperedge_weight_t objective = 0;
    {
      std::lock_guard<std::mutex> lock(hc_kahypar_mutex);
      kahypar_partition(n_vert, n_nets, conf.hc_imbalance, 2,
          nullptr, he_weights.data(), h_indices.data(), pins.data(),
          &objective, context, partition.data());
    }
    calls++;

    uint32_t ncut = 0;
    Part sides[2] = {{{}, p.depth+1}, {{}, p.depth+1}};
    if (!conf.hc_dual) {
      for(const auto& v: he_vars) {
        if (he_of[v] == none) continue;
        const uint32_t he = he_of[v];
        const auto first = partition[pins[h_indices[he]]];
        for(size_t i = h_indices[he]+1; i < h_indices[he+1]; i++) {
          if (partition[pins[i]] != first) { cut_depth[v] = p.depth; ncut++; break; }
        }
      }
      for(uint32_t ci = 0; ci < p.cls.size(); ci++)
        sides[partition[ci] == 0 ? 0 : 1].cls.push_back(p.cls[ci]);
    } else {
      // pins_of[v] is reused as a mark: bit b = v is in block b and in a cut clause
      for(const auto& v: he_vars) pins_of[v] = 0;
      uint32_t side_sz[2] = {0, 0};
      for(uint32_t he = 0; he < n_nets; he++) {
        const auto first = partition[pins[h_indices[he]]];
        bool cut = false;
        for(size_t i = h_indices[he]+1; i < h_indices[he+1] && !cut; i++) cut = partition[pins[i]] != first;
        if (!cut) continue;
        for(size_t i = h_indices[he]; i < h_indices[he+1]; i++) {
          const uint32_t v = he_vars_of[pins[i]];
          const int b = partition[pins[i]];
          if (!(pins_of[v] & (1U << b))) { pins_of[v] |= 1U << b; side_sz[b]++; }
        }
      }
      const int sep = side_sz[1] < side_sz[0] ? 1 : 0;
      for(const auto& v: he_vars) if (pins_of[v] & (1U << sep)) { cut_depth[v] = p.depth; ncut++; }
      for(const auto& c: p.cls) {
        int b = -1;
        for(const auto& v: cls[c]) if (cut_depth[v] == -1 && he_of[v] != none) { b = partition[he_of[v]]; break; }
        if (b != -1) sides[b].cls.push_back(c);
      }
    }
    for(const auto& v: he_vars) pins_of[v] = 0;
    verb_print((p.depth == 0 ? 1 : 2), "[hc] depth " << p.depth << " clauses: " << p.cls.size()
        << " hyperedges: " << n_he << " big: " << n_big << " pins: " << n_pins << " sq pins: " << sq_pins << " cut: " << ncut
        << " T: " << setprecision(2) << cpu_time() - my_time);
    if (p.depth == 0) {
      top_cut = ncut+n_big;
      top_he = n_he+n_big;
      if (conf.hc_flat_pct > 0 && (uint64_t)(ncut+n_big)*100 >= (uint64_t)conf.hc_flat_pct*(n_he+n_big)) {
        verb_print(1, "[hc] top cut " << ncut << " is >= " << conf.hc_flat_pct << "% of the "
            << n_he << " hyperedges, the cut will not guide the branching");
        flat = true;
        break;
      }
    }
    if (ncut > 0) max_depth = std::max(max_depth, p.depth);
    if (sides[0].cls.empty() || sides[1].cls.empty()) continue;
    todo.push_back(std::move(sides[0]));
    todo.push_back(std::move(sides[1]));
  }
  kahypar_context_free(context);

  uint32_t num_cut = 0;
  hcscore.assign(nVars()+1, 0);
  if (flat) std::fill(cut_depth.begin(), cut_depth.end(), -1);
  vector<uint32_t> cut_per_depth(std::max(conf.hc_max_depth, 0), 0);
  for(uint32_t v = 1; v <= nVars(); v++) if (cut_depth[v] != -1) cut_per_depth[cut_depth[v]]++;
  while (!cut_per_depth.empty() && cut_per_depth.back() == 0) cut_per_depth.pop_back();
  for(uint32_t v = 1; v <= nVars(); v++) {
    if (cut_depth[v] == -1) continue;
    hcscore[v] = 1.0 - (double)cut_depth[v]/(double)(max_depth+1);
    num_cut++;
  }
  hc_weight = num_cut > 0 ? conf.hc_weight : 0;
  if (num_cut == 0) hcscore.clear();
  std::stringstream per_depth;
  for(uint32_t i = 0; i < cut_per_depth.size(); i++) per_depth << (i ? "," : "") << cut_per_depth[i];
  verb_print(1, "[hc] done. calls: " << calls << " max depth: " << max_depth
      << " top cut: " << top_cut << "/" << top_he << " vars cut: " << num_cut << "/" << nVars()
      << " pins used: " << pins_used << " weight: " << hc_weight
      << " budget depth: " << budget_depth
      << " cut/depth: " << (cut_per_depth.empty() ? "-" : per_depth.str())
      << " T: " << setprecision(2) << cpu_time() - my_time);
  if (flat) return budget_depth == 0 ? "budget-at-top" : "flat-cut";
  return num_cut == 0 ? "nothing-cut" : "ok";
}

// The candidates of the component being decided on all have the same TD/HC
// score, so those scores say nothing here: worth cutting this component alone.
bool Counter::hc_recut_needed(const bool also_nonindep) const {
  if (dec_level() >= conf.hc_recut_max_lev || hc_recut_pins_used >= conf.hc_recut_pin_budget) return false;
  if (conf.hc_recut == 1 && td_scored && td_weight > 0) return false;
  const Comp& comp = comp_manager->get_super_comp(decisions.top());
  if (comp.nVars() < (uint32_t)conf.hc_recut_min_vars) return false;
  // a flat re-cut leaves the sub-comps flat too: retry only on halving sizes
  if (comp.nVars() > hc_recut_flat_sz/2) return false;
  uint32_t unset = 0;
  bool first = true;
  double s0 = 0;
  all_vars_in_comp(comp, it) {
    const uint32_t v = *it;
    if (val(v) != X_TRI) continue;
    unset++;
    if (!also_nonindep && v >= opt_indep_support_end) continue;
    const ScoreParts p = score_parts_of(v, false);
    const double s = p.td + p.hc + p.rc;
    if (first) { s0 = s; first = false; }
    else if (s != s0) return false;
  }
  return unset >= (uint32_t)conf.hc_recut_min_vars;
}

// One KaHyPar bisection of the component being decided on (vertex = var, net
// = clause, like hyper_cut()'s dual model). The vars of the cut clauses on the
// smaller side get the re-cut score. Its sub-components re-cut themselves once
// the separator is assigned and their scores are flat again.
bool Counter::hc_recut() {
  const Comp& comp = comp_manager->get_super_comp(decisions.top());
  vector<uint32_t> verts;
  uint64_t key = 1469598103934665603ULL;
  all_vars_in_comp(comp, it) {
    if (val(*it) != X_TRI) continue;
    verts.push_back(*it);
    key = (key ^ *it) * 1099511628211ULL;
  }
  if (!hc_recut_tried.insert(key).second) return false;
  const double my_time = cpu_time();

  if (hc_recut_loc.size() < nVars()+1) hc_recut_loc.assign(nVars()+1, 0);
  for(uint32_t i = 0; i < verts.size(); i++) hc_recut_loc[verts[i]] = i+1;
  vector<size_t> h_indices = {0};
  vector<kahypar_hyperedge_id_t> pins;
  auto add_net = [&](size_t start) {
    const size_t k = pins.size()-start;
    if (k < 2 || k > (size_t)conf.hc_max_net) pins.resize(start);
    else h_indices.push_back(pins.size());
  };
  const auto& analyzer = comp_manager->get_ana();
  all_cls_in_comp(comp, it) {
    // create_init_comp() also adds max_clid, which is no clause
    if (*it >= analyzer.get_max_clid()) continue;
    const auto& lits = analyzer.frontier_clause(*it);
    if (std::any_of(lits.begin(), lits.end(), [this](Lit l) { return val(l) == T_TRI; })) continue;
    const size_t start = pins.size();
    for(const auto& l: lits) if (val(l) == X_TRI && hc_recut_loc[l.var()]) pins.push_back(hc_recut_loc[l.var()]-1);
    add_net(start);
  }
  for(const auto& v: verts) for(const bool sign: {false, true}) {
    for(const auto& w: watches[Lit(v, sign)].binaries) {
      const Lit o = w.lit();
      if (!w.irred() || o.var() < v || val(o) != X_TRI || !hc_recut_loc[o.var()]) continue;
      const size_t start = pins.size();
      pins.push_back(hc_recut_loc[v]-1);
      pins.push_back(hc_recut_loc[o.var()]-1);
      add_net(start);
    }
  }
  for(const auto& v: verts) hc_recut_loc[v] = 0;
  const uint32_t n_nets = h_indices.size()-1;
  hc_recut_pins_used += pins.size();
  if (hc_recut_pins_used > conf.hc_recut_pin_budget || n_nets == 0 || verts.size() < 2) return false;

  if (!hc_recut_ctx) {
    hc_recut_ctx = kahypar_context_new();
    kahypar_supress_output(hc_recut_ctx, true);
    kahypar_configure_context_from_string(hc_recut_ctx,
        conf.hc_conf == 0 ? hc_kahypar_conf_quality : hc_kahypar_conf_fast);
    kahypar_set_seed(hc_recut_ctx, 42);
  }
  vector<kahypar_hyperedge_weight_t> he_weights(n_nets, 1);
  vector<kahypar_partition_id_t> partition(verts.size(), -1);
  kahypar_hyperedge_weight_t objective = 0;
  {
    std::lock_guard<std::mutex> lock(hc_kahypar_mutex);
    kahypar_partition(verts.size(), n_nets, conf.hc_imbalance, 2,
        nullptr, he_weights.data(), h_indices.data(), pins.data(),
        &objective, hc_recut_ctx, partition.data());
  }
  stats.hc_recut_tried++;

  // bit b of mark[i]: vertex i is on side b and in a cut clause
  vector<uint8_t> mark(verts.size(), 0);
  uint32_t side_sz[2] = {0, 0};
  for(uint32_t he = 0; he < n_nets; he++) {
    const auto first = partition[pins[h_indices[he]]];
    bool cut = false;
    for(size_t i = h_indices[he]+1; i < h_indices[he+1] && !cut; i++) cut = partition[pins[i]] != first;
    if (!cut) continue;
    for(size_t i = h_indices[he]; i < h_indices[he+1]; i++) {
      const int b = partition[pins[i]];
      if (!(mark[pins[i]] & (1U << b))) { mark[pins[i]] |= 1U << b; side_sz[b]++; }
    }
  }
  const int sep = side_sz[1] < side_sz[0] ? 1 : 0;
  const uint32_t n_sep = side_sz[sep];
  stats.hc_recut_time += cpu_time() - my_time;
  if (n_sep == 0) return false;
  if (conf.hc_flat_pct > 0 && (uint64_t)n_sep*100 >= (uint64_t)conf.hc_flat_pct*verts.size()) {
    stats.hc_recut_flat++;
    hc_recut_flat_sz = std::min<uint32_t>(hc_recut_flat_sz, verts.size());
    return false;
  }
  if (recutscore.empty()) recutscore.assign(nVars()+1, 0);
  for(uint32_t i = 0; i < verts.size(); i++) recutscore[verts[i]] = (mark[i] & (1U << sep)) ? 1 : 0;
  stats.hc_recut_scored++;
  stats.hc_recut_sep_vars += n_sep;
  verb_print(2, "[hc-recut] lev " << dec_level() << " vars: " << verts.size() << " nets: " << n_nets
      << " sep: " << n_sep << " T: " << cpu_time() - my_time);
  return true;
}

void Counter::print_all_levels() const {
  cout << COLORG "--- going through all decision levels now, printing comps --" << endl;
  uint32_t dec_lev = 0;
  for(const auto& s: decisions) {
    auto const& sup_at = s.super_comp();
    cout << COLORG "super comp of dec_lev " << dec_lev
      << " is at comp_stack position: " << sup_at
      << " branch var here: " << decisions.at(dec_lev).var
      << " unproc'd comp end: " << decisions.at(dec_lev).get_unproc_comps_end()
      << " remaining comp ofs: " << decisions.at(dec_lev).remaining_comps_ofs()
      << " num unproc'd comps: " << decisions.at(dec_lev).num_unproc_comps()
      << " count: " << *decisions.at(dec_lev).total_model_count()
      << " (left: " << *decisions.at(dec_lev).left_model_count()
      << " right: " << *decisions.at(dec_lev).right_model_count()
      << " active: " << (decisions.at(dec_lev).is_right_branch() ? "right" : "left") << "). -- ";

    const auto& c = comp_manager->at(sup_at);
    cout << COLORG "-> Vars in comp_manager->at(" << sup_at << ")."
      << " num vars: " << c->nVars() << " vars: ";
    for(uint32_t i = 0; i < c->nVars(); i++) cout << c->vars_begin()[i] << " ";
    cout << endl;
    dec_lev++;
  }

  cout << "Full comp stack now." << endl;
  for(uint32_t i = 1; i < comp_manager->get_comp_stack().size(); i++) {
    const auto& c = comp_manager->at(i);
    cout << COLORG "-> Vars in comp_manager->at(" << i << ")."
      << " num vars: " << c->nVars() << " vars: ";
    for(uint32_t i2 = 0; i2 < c->nVars(); i2++) cout << c->vars_begin()[i2] << " ";
    cout << endl;
  }
  cout << COLORG "--- Went through all levels now --" << COLDEF << endl;
}

// Paced by wall time, not by conflicts or cache lookups: inputs differ by
// orders of magnitude in both, so those either flooded the log or never printed.
// One progress line at 2, 4, ..., 64s, then every minute; the full statistics
// (which get_data_ganak.py reads for timed-out runs) at 1, 2, 4, 8 minutes,
// then every 5.
void Counter::print_stat_line() {
  if (!conf.verb || (++stat_line_calls & 15) != 0) return;
  const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - count_wall_start).count();
  if (t >= next_progress_t) {
    print_progress(t);
    while (next_progress_t <= t && next_progress_t < 64) next_progress_t *= 2;
    if (next_progress_t <= t) next_progress_t = t + 60;
  }
  if (t >= next_full_t) {
    stats.print_short(this, comp_manager->get_cache());
    while (next_full_t <= t && next_full_t < 480) next_full_t *= 2;
    if (next_full_t <= t) next_full_t = t + 300;
  }
}

void Counter::print_progress(const double t) const {
  using H = DataAndStatistics;
  const double ct = std::max(t, 1e-9);
  std::ostringstream ss;
  ss << COLCYN "[progress] " COLDEF << COLWHT << std::left << std::setw(7) << H::human_time(t) << COLDEF
    << " dec " COLWHT << H::human(stats.decisions) << COLDEF << " (" << H::human(stats.decisions/ct) << "/s)"
    << "  confl " COLWHT << H::human(stats.conflicts) << COLDEF << " (" << H::human(stats.conflicts/ct) << "/s)"
    << "  cache " COLWHT << std::fixed << std::setprecision(1)
    << 100.0*safe_div(stats.num_cache_hits, stats.num_cache_look_ups) << "%" COLDEF " hit, "
    << H::human(comp_manager->get_cache()->get_num_entries_used()) << " ent, "
    << H::human(stats.cache_bytes_memory_usage()/(1024.0*1024.0)) << "MB"
    << "  lev " << dec_level()
    << "  rst " << stats.num_restarts;
  if (conf.do_buddy && stats.buddy_called + stats.buddy_cm_dpll > 0)
    ss << "  " COLYEL2 "buddy" COLDEF " " << H::human(stats.buddy_counted) << " cnt, "
      << H::human(stats.buddy_gave_up) << " up, " << H::human(stats.buddy_cm_dpll) << " ->br, "
      << std::setprecision(0) << 100.0*safe_div(stats.buddy_time, t) << "% T";
  verb_print(1, ss.str());
}

bool Counter::chrono_check() {
  debug_print("--- CHRONO CHECK ----");
  VERBOSE_DEBUG_DO(print_trail());
  auto data = find_conflict_level(confl_lit);
  if (data.bOnlyOneLitFromHighest) {
    debug_print(COLYEL2  << __func__ << " -- going back to " << data.nHighestLevel-1
        << " curlev: " << dec_level());
    go_back_to(data.nHighestLevel-1, true);
    VERBOSE_DEBUG_DO(print_trail());
    debug_print(COLYEL2  << __func__ << " went back -- now Declev: " << dec_level());
    return true;
  }
  return false;
}

namespace {
// frontier:: ring over ganak's field; w[2*v + value] is the weight of local var v
struct FieldRing {
  using V = FF;
  static constexpr bool weighted = true;
  const CMSat::FieldGen* fg;
  std::vector<const FF*> w;
  mutable FF scratch;
  explicit FieldRing(const CMSat::FieldGen* g) : fg(g), scratch(g->zero()) {}
  mutable uint64_t units = 0, ops = 0; // ops: field ops done, allocations included
  void work(uint64_t k) const { units += k; }
  V zero() const { ops++; return fg->zero(); }
  V one() const { ops++; return fg->one(); }
  V copy(const V& a) const { ops++; return a->dup(); }
  void set(V& a, const V& b) const { ops++; *a = *b; }
  void set_zero(V& a) const { a->set_zero(); }
  void add(V& a, const V& b) const { ops++; *a += *b; }
  // mpq pays a gcd even for zeros and ones, and most weights are one
  void mul(V& a, const V& b) const {
    if (b->is_zero()) a->set_zero();
    else if (!a->is_zero() && !b->is_one()) { ops++; *a *= *b; }
  }
  void muladd(V& a, const V& b, const V& c) const {
    if (b->is_zero() || c->is_zero()) return;
    ops++;
    if (c->is_one()) { *a += *b; return; }
    ops++;
    *scratch = *b; *scratch *= *c; *a += *scratch;
  }
  bool is_zero(const V& a) const { return a->is_zero(); }
  const V& lit(unsigned v, bool value) const { return *w[2*v + value]; }
};
}

void Counter::print_sweep_stats() const {
  const auto& s = sweep_stats;
  if (conf.frontier_states > 0)
    verb_print(1, "[sweep] residual attempts " << s.attempts << " finished " << s.finished
      << " (words " << s.word << " buckets " << s.bucket << " sparse " << s.sparse << ")"
      << " peak states " << s.peak << " field recounts " << s.field << " T: " << s.cpu);
  if (weighted() && conf.frontier_field_states > 0) {
    uint64_t picks = 0, br = 0, tab = 0;
    for (const auto& r : sweep_cost) { picks += r.picks; br += r.br_n; tab += r.tab_n; }
    verb_print(1, "[sweep] cost picks " << picks << " to branching " << s.cost_to_branch
      << " table samples " << tab << " branching samples " << br
      << " | int units " << s.int_units << " field ops " << s.field_ops);
    for (int b = 0; b < sweep_nbuckets; b++) {
      const auto& r = sweep_cost[b];
      if (r.picks) verb_print(2, "[sweep] cost vars " << 4+4*(b/4) << "-" << 7+4*(b/4)
        << " cls-class " << b%4 << " picks " << r.picks << " table " << r.tab << " giveup " << r.giveup
        << " branch " << r.br << " (" << r.tab_n << "/" << r.br_n << " samples)");
    }
  }
  if (conf.grouped_sweep)
    verb_print(1, "[sweep] grouped residual attempts " << s.grouped_attempts
      << " finished " << s.grouped_finished);
}

// The cost model for weighted comps: per size bucket, the table counter's
// measured cost (plus branching after a give-up) against branching's.
// Branching a comp also caches its sub-comps for other comps to hit, which its
// own cost does not show: the table must be --frontiercostmargin times cheaper.
// Every 32nd pick goes the other way to keep both estimates fresh; after 4096
// picks every 1024th at most, and only as often as costs 3% of the bucket's work.
static void sweep_cost_update(double& avg, const uint64_t n, const double x) {
  avg += (x - avg) / (double)std::min<uint64_t>(n, 64);
}

bool Counter::sweep_cost_pick(const int b) {
  auto& r = sweep_cost[b];
  r.picks++;
  if (r.tab_n < 8) return true;
  if (r.br_n < 8) return r.picks & 1;
  const double et = r.tab + r.giveup * r.br;
  bool pick = et * conf.frontier_cost_margin < r.br;
  uint64_t every = 32;
  if (r.picks >= 4096) {
    const double ratio = std::max(et, r.br) / std::max(std::min(et, r.br), 1.0);
    every = std::max<uint64_t>(1024, (uint64_t)std::min(ratio * 1000.0 / 30.0, (double)(1 << 20)));
  }
  if (r.picks % every == 0) pick = !pick;
  return pick;
}

void Counter::sweep_cost_sample(const int b, const uint64_t work, const bool gave_up) {
  auto& r = sweep_cost[b];
  r.tab_n++;
  sweep_cost_update(r.tab, r.tab_n, (double)work);
  sweep_cost_update(r.giveup, r.tab_n, gave_up ? 1.0 : 0.0);
}

void Counter::sweep_cost_branch_sample(const StackLevel& lev) {
  auto& r = sweep_cost[lev.sweep_bucket];
  r.br_n++;
  sweep_cost_update(r.br, r.br_n, (double)(sweep_work_now() - lev.sweep_work_start));
}

// Count the cache miss selected by the parent with a bounded table method
// instead of branching on it. Returns true if the component was counted.
// Only components over independent variables, of at most 62 variables,
// qualify; each method gives up as soon as it exceeds its bound. The methods
// count in uint64_t first: whether they finish and whether the comp is UNSAT
// depend only on its clauses. A weighted comp is then recounted in the field
// by the method that finished.
bool Counter::try_sweep() {
  sweep_pending_bucket = -1;
  auto& parent = decisions.top();
  const auto index = parent.curr_remain_comp();
  const auto& comp = *comp_manager->at(index);
  const unsigned n = comp.nVars();
  // run 2963257: the field recounts lost 4-14 solves on track2/4, off by default
  if (compiler->active() || n < 4 || n > 62 || (weighted() && conf.frontier_field_states <= 0)) return false;
  const unsigned num_clauses = comp.num_long_cls() + comp.num_bin_cls()/2;
  const bool sweep_enabled = conf.frontier_states > 0 && int(n) >= conf.frontier_min_vars;
  bool wide_candidate = sweep_enabled && num_clauses > 64 && num_clauses <= 256;
  if (wide_candidate && wide_skip) {
    --wide_skip;
    wide_candidate = false;
  }
  const bool sweep_candidate = (sweep_enabled && num_clauses <= 64) || wide_candidate;
  const bool grouped_candidate = conf.grouped_sweep && sweep_stats.grouped_attempts < 32 && num_clauses > 64;
  if (!sweep_candidate && !grouped_candidate) return false;
  const unsigned limit = weighted() ? std::min(conf.frontier_states, conf.frontier_field_states) : conf.frontier_states;
  const auto* vars = comp.vars_begin();
  if (vars[n-1] >= indep_support_end) return false;
  if (sweep_int_field < 0) sweep_int_field = dynamic_cast<const ArjunNS::FMpz*>(two.get()) != nullptr;
  const int cost_b = weighted() ? sweep_bucket_of(n, num_clauses) : -1;
  if (cost_b >= 0 && !sweep_cost_pick(cost_b)) {
    ++sweep_stats.cost_to_branch;
    sweep_pending_bucket = cost_b;
    return false;
  }
  // a table attempt is sampled when it ends; a give-up's branching too
  struct CostSample {
    Counter& c; int b; uint64_t start; bool counted = false;
    ~CostSample() {
      if (b < 0) return;
      c.sweep_cost_sample(b, c.sweep_work_now() - start, !counted);
      if (!counted) c.sweep_pending_bucket = b;
    }
  } cost_sample{*this, cost_b, cost_b >= 0 ? sweep_work_now() : 0};

  struct SweepTimer {
    double& total;
    double start;
    ~SweepTimer() { total += cpu_time() - start; }
  } timer{sweep_stats.cpu, cpu_time()};
  // Wide components rarely finish: back off exponentially after each failure
  if (wide_candidate) {
    wide_misses = std::min(7u, wide_misses + 1);
    wide_skip = (1u << (wide_misses - 1)) - 1;
  }
  if (num_clauses > 65536) return false; // bound the snapshot's memory
  std::vector<frontier::Clause> clauses;
  clauses.reserve(num_clauses);
  auto add_lit = [&](frontier::Clause& clause, Lit l) {
    auto* p = std::lower_bound(vars, vars+n, l.var());
    if (p == vars+n || *p != l.var()) return false;
    (l.sign() ? clause.pos : clause.neg) |= frontier::bit(p-vars);
    return true;
  };
  const auto& analyzer = comp_manager->get_ana();
  for (auto it = comp.cls_begin(); *it != sentinel; ++it) {
    frontier::Clause clause;
    for (Lit l : analyzer.frontier_clause(*it)) {
      if (val(l) == T_TRI) return false;
      if (val(l) == X_TRI && !add_lit(clause, l)) return false;
    }
    clauses.push_back(clause);
  }
  for (unsigned i=0; i<n; ++i) {
    if (val(vars[i]) != X_TRI) return false;
    for (bool sign : {false,true}) {
      Lit l(vars[i],sign);
      for (const auto& w : watches[l].binaries) {
        if (!w.irred() || val(w.lit()) == T_TRI) continue;
        if (val(w.lit()) != X_TRI) return false;
        if (w.lit() < l) continue;
        frontier::Clause clause;
        if (!add_lit(clause,l) || !add_lit(clause,w.lit())) return false;
        clauses.push_back(clause);
      }
    }
  }
  // The analyzer counts binary incidences at both endpoints. Decline if
  // its active component and our watch-based view disagree (e.g. BCE).
  if (clauses.size() != num_clauses) return false;
  auto finish = [&](FF count, const bool unsat) {
    cost_sample.counted = true;
    if (conf.do_use_cache) comp_manager->save_count(index, count);
    // weighted, a zero count need not be UNSAT: count_loop's zero-branch SAT check sorts it out
    if (!unsat) parent.include_solution(count);
    else parent.mark_branch_unsat();
    parent.next_unproc_comp();
  };
  auto to_field = [&](const mpz_class& value) -> FF {
    if (sweep_int_field) return std::make_unique<ArjunNS::FMpz>(value);
    FF one = fg->one(), ret = fg->zero();
    for (size_t b = mpz_sizeinbase(value.get_mpz_t(), 2); b-- > 0;) {
      *ret += *ret;
      if (mpz_tstbit(value.get_mpz_t(), b)) *ret += *one;
    }
    return ret;
  };
  std::optional<FieldRing> ring;
  if (weighted()) {
    ring.emplace(fg.get());
    ring->w.resize(2*n);
    for (unsigned i = 0; i < n; ++i)
      for (const bool value : {false, true}) ring->w[2*i + value] = &get_weight(Lit(vars[i], value));
  }
  frontier::IntRing iring;
  auto done = [&](const mpz_class& value, auto&& recount) {
    if (weighted()) sweep_stats.int_units += iring.units;
    if (value == 0) finish(fg->zero(), true);
    else if (!weighted()) finish(to_field(value), false);
    else {
      ++sweep_stats.field;
      auto c = recount();
      assert(c);
      sweep_stats.field_ops += ring->ops;
      finish(std::move(*c), false);
    }
  };
  if (grouped_candidate) {
    ++sweep_stats.grouped_attempts;
    grouped::Factors groups;
    bool eligible = true;
    for (auto clause : clauses) {
      std::vector<int> lits;
      for (unsigned v = 0; v < n; ++v) {
        if (clause.pos & frontier::bit(v)) lits.push_back(int(v + 1));
        if (clause.neg & frontier::bit(v)) lits.push_back(-int(v + 1));
      }
      if (!groups.add(lits)) {
        eligible = false;
        break;
      }
    }
    if (eligible) {
      // the bucket's budget
      const uint64_t max_work = weighted() ? 16*uint64_t(std::max(limit, 1u)) : grouped::max_plan_work;
      if (auto order = grouped::plan(groups.factors, n, max_work)) {
        ++sweep_stats.grouped_finished;
        iring.work(order->work);
        done(grouped::execute<uint64_t>(groups.factors, *order, n), [&] {
          return std::optional<FF>(grouped::execute_ring(groups.factors, *order, n, *ring)); });
        return true;
      }
    }
  }
  if (!sweep_candidate) return false;
  ++sweep_stats.attempts;
  auto finish_int = [&](uint64_t value, auto&& recount) {
    ++sweep_stats.finished;
    if (wide_candidate) wide_misses = wide_skip = 0;
    mpz_class exact;
    mpz_import(exact.get_mpz_t(), 1, 1, sizeof(value), 0, 0, &value);
    done(exact, recount);
    return true;
  };
  if (auto r = frontier::word_count(n, clauses, limit, iring)) {
    ++sweep_stats.word;
    return finish_int(*r, [&] { return frontier::word_count(n, clauses, limit, *ring); });
  }
  if (conf.frontier_bucket && (wide_candidate || n >= 20)) {
    if (auto r = frontier::bucket_count(n, clauses, limit, iring)) {
      ++sweep_stats.bucket;
      return finish_int(*r, [&] { return frontier::bucket_count(n, clauses, limit, *ring); });
    }
  }
  if (num_clauses <= frontier::max_sweep_clauses) {
    // On binary-heavy residuals many open clauses can share one boundary
    // variable. The assignment bound makes that visible to the orderer.
    const bool variable_bound = n >= 20 && 2*std::count_if(clauses.begin(), clauses.end(),
        [](auto c) { return std::popcount(c.vars()) == 2; }) >= num_clauses;
    // Components with more than 64 clauses mostly either need a few dozen
    // states or blow up; a small cap keeps the failed attempts cheap.
    const unsigned wide_limit = std::min(limit, frontier::wide_sweep_states);
    const unsigned lim = num_clauses > 64 ? wide_limit : limit;
    if (auto r = frontier::sweep(n, clauses, lim, sweep_stats.peak, variable_bound, iring)) {
      ++sweep_stats.sparse;
      return finish_int(*r, [&] {
        uint64_t peak = 0;
        return frontier::sweep(n, clauses, lim, peak, variable_bound, *ring); });
    }
  }
  if (weighted()) sweep_stats.int_units += iring.units;
  return false;
}

void Counter::count_loop() {
  assert(mini_cubes.empty());
  RetState state = RESOLVED;

  while (true) {
    CHECK_PROPAGATED_DO(
        check_trail(true, true);
        check_all_propagated_conflicted();
    );

    debug_print("var top of decision stack: " << decisions.top().var);
    // NOTE: find_next_remain_comp_of finds disjoint comps
    // we then solve them all with the decide_lit & calling findNext.. again
    while (comp_manager->find_next_remain_comp_of(decisions.top())) {
      // weighted zero != UNSAT, but an UNSAT comp here would pollute the cache.
      // --compile must still compile these comps: the circuit can't depend on weights.
      if (decisions.top().branch_is_zero() && !compiler->active()) {
        is_indep = false;
        if (run_sat_solver(state, true)) continue;
        goto start11;
      }
      if ((conf.frontier_states > 0 || (conf.grouped_sweep && sweep_stats.grouped_attempts < 32))
          && try_sweep()) {
        if (decisions.top().branch_found_unsat()) goto backtrack;
        continue;
      }
      if (conf.do_buddy && try_buddy()) {
        sweep_pending_bucket = -1; // counted by BuDDy, so not branched on
        if (decisions.top().branch_found_unsat()) goto backtrack;
        continue;
      }
      decide_lit();
      if (!is_indep) {
        if (run_sat_solver(state, false)) goto backtrack;
        else goto start11;
      }

      while (!propagate()) {
        start1:
        if (chrono_check()) continue;
        state = resolve_conflict();
        start11:
        if (state == GO_AGAIN) goto start1;
        if (state == BACKTRACK) goto backtrack;
      }
      // If we successfully propagated, we're in RESOLVED state
      // (chrono_check may have resolved without updating state)
      if (state != BACKTRACK && state != PROCESS_COMPONENT) state = RESOLVED;
      if (state == BACKTRACK) goto backtrack;
      if (state == RESOLVED) {
        const RstRet r = restart_if_needed();
        if (r == RstRet::end) goto end;
        if (r == RstRet::backtrack) goto backtrack;
      }

      if (state != PROCESS_COMPONENT && state != RESOLVED) {
        cerr << "ERROR: state: " << state << endl;
        release_assert(false);
      }
      CHECK_PROPAGATED_DO(
          check_trail(true, true);
          check_all_propagated_conflicted();
      );
    }

    // Falls through from the inner while loop when no more components remain at this level,
    // or jumps here via goto when a conflict/backtrack is needed.
    backtrack:
    print_stat_line();
    state = backtrack();
    if (state == EXIT) goto end;

    while (!propagate()) {
      start2:
      if (chrono_check()) continue;
      state = resolve_conflict();
      if (state == GO_AGAIN) goto start2;
      if (state == BACKTRACK) {
        state = backtrack();
        if (state == EXIT) goto end;
      }
    }
    assert(state != GO_AGAIN);

    if (conf.do_vivify) {
      vivify_all();
      bool const ret = propagate();
      assert(ret);
    }
  }

end:
  if (state == EXIT) {
    Cube const c(vector<Lit>(), decisions.top().total_model_count());
    debug_print("Exiting due to EXIT state, the cube count: " << *c.cnt);
    mini_cubes.push_back(c);
    compiler->finalize_root();
  }

  if (weighted()) {
    // this_restart_multiplier accounts for level-0 assigned vars whose weights
    // are never applied via unset_lit (they're never unset during search).
    // It is ONLY applied to EXIT cubes (empty cnf, DPLL-derived count).
    // Cubes from compute_cube already include all var weights from the SAT model,
    // so applying the multiplier to them would double-count level-0 vars.
    auto this_restart_multiplier = fg->one();
    for(uint32_t i = 1; i < opt_indep_support_end; i++)
      if (!is_unknown(i)) {
        Lit const l(i, val(i) == T_TRI);
        *this_restart_multiplier *= *get_weight(l);
        debug_print("[cube-final] lit: " <<  l << " mul: " << *get_weight(l));
      }
    debug_print("[cube-final] This restart multiplier: " << *this_restart_multiplier);
    for (auto& c: mini_cubes) {
      if (!c.cnf.empty()) continue; // SAT-model cube: full weight already in c.cnt
      *c.cnt *= *this_restart_multiplier;
      CHECK_COUNT_DO({
        check_exact_field(fg);
        if (c.enabled) {
          auto check_cnt = check_count_cms(c);
          if (*check_cnt != *c.cnt) {
            cerr << "ERROR [weight-mul]: cube cnt mismatch after multiplier: " << c << endl;
            cout << "  cube.cnt : " << *c.cnt << "  check: " << *check_cnt << endl;
            assert(*check_cnt == *c.cnt);
          }
        }
      });
      if (c.enabled) debug_print("[cube-final] cube: " << c);
    }
  }

  // We have to propagate at the end due to non-chrono BT
  bool const ret = propagate();
  assert(ret && "never UNSAT");
}

bool Counter::standard_polarity(const uint32_t v) const {
  if (lit_act.lit(v, true) == lit_act.lit(v, false))
    return var(Lit(v, true)).last_polarity;
  return lit_act.lit(v, true) > lit_act.lit(v, false);
}

bool Counter::get_polarity(const uint32_t v) const {
  bool polarity;
  switch (static_cast<PolarType>(conf.polar_type)) {
    case PolarType::standard:      polarity = standard_polarity(v); break;
    case PolarType::cache:         polarity = var(v).last_polarity; break;
    case PolarType::forced_false:  polarity = false; break;
    case PolarType::forced_true:   polarity = true; break;
    default: release_assert(false);
  }
  return polarity;
}

void Counter::decide_lit() {
  VERBOSE_DEBUG_DO(print_all_levels());
  debug_print("new decision level is about to be created, lev now: " << dec_level() << " branch: " << decisions.top().is_right_branch());
  decisions.push_back(
    StackLevel(decisions.top().curr_remain_comp(), comp_manager->comp_stack_size(),
      is_indep, tstamp, fg));

  // The decision literal is now ready. Deal with it.
  uint32_t v = 0;
  switch (static_cast<DecideType>(conf.decide)) {
    case DecideType::td:        v = find_best_branch(false, false); break;
    case DecideType::ignore_td: v = find_best_branch(true,  false); break;
    default: assert(false);
  }

  if (v == 0) {
    decisions.pop_back();
    sweep_pending_bucket = -1;
    buddy_pending_bucket = -1;
    return;
  }
  assert(val(v) == X_TRI);

  decisions.top().var = v;
  decisions.top().is_indep = is_indep;
  if (sweep_pending_bucket >= 0) {
    decisions.top().sweep_bucket = (int8_t)sweep_pending_bucket;
    decisions.top().sweep_work_start = sweep_work_now();
    sweep_pending_bucket = -1;
  }
  if (buddy_pending_bucket >= 0) {
    decisions.top().buddy_bucket = (int8_t)buddy_pending_bucket;
    decisions.top().buddy_work_start = buddy_work_now();
    if (buddy_snap.size() < decisions.size()) buddy_snap.resize(decisions.size());
    buddy_snap[decisions.size()-1] = {stats.work_vec(), std::chrono::steady_clock::now()};
    buddy_pending_bucket = -1;
  }

  Lit const lit = Lit(v, get_polarity(v));
  /* cout << "decided on: " << setw(4) << lit.var() << " sign:" << lit.sign() <<  endl; */
  debug_print(COLYEL "decide_lit() is deciding: " << lit << " dec level: "
      << dec_level());
  set_lit(lit, dec_level());
  stats.decisions++;
  vsads_readjust();
  compiler->new_decision_level();
  assert( decisions.top().remaining_comps_ofs() <= comp_manager->comp_stack_size());
}

Counter::ScoreParts Counter::score_parts_of(const uint32_t v, bool ignore_td) const {
  ScoreParts p;
  if (!tdscore.empty() && !ignore_td) p.td = td_weight*tdscore[v];
  if (!hcscore.empty() && !ignore_td) p.hc = hc_weight*hcscore[v];
  if (!recutscore.empty() && !ignore_td) p.rc = conf.hc_recut_weight*recutscore[v];
  p.act = var_act(v)/conf.act_score_divisor;
  p.freq = (double)comp_manager->freq_score_of(v)/conf.freq_score_divisor;
  return p;
}

// The higher, the better. It is never below 0.
double Counter::score_of(const uint32_t v, bool ignore_td) const {
  bool const print = false;
  /* if (stats.decisions % 40000 == 0) print = 1; */
  /* print = true; */
  /* print = false; */
  const ScoreParts p = score_parts_of(v, ignore_td);
  double const score = p.total();
  if (print) cout << "v: " << setw(4) << v
    << setw(3) << " conflK: " << stats.conflicts/1000
    << setw(5) << " decK: " << stats.decisions/1000
    << setw(6) << " act_score: " << safe_div(p.act, score)
    << setw(6) << " freq_score: " << safe_div(p.freq, score)
    << setw(6) << " td_score: " << safe_div(p.td, score)
    << setw(6) << " total: " << score
    << setw(6) << endl;

  return score;
}

uint32_t Counter::find_best_branch(const bool ignore_td, const bool also_nonindep) {
  last_dec_candidates = 0;
  bool only_optional_indep = true;
  uint32_t best_var = 0;
  double best_var_score = -1e8;
  ScoreParts best_parts;
  bool have_second = false; // runner-up, for the decider stats
  double second_score = 0;
  ScoreParts second_parts;
  uint64_t* at = nullptr;
  is_indep = false;
  bool couldnt_find_indep = false; // only used when also_nonindep is true

  VERBOSE_DEBUG_DO(cout << "decision level: " << dec_level() << " var options: ");
  if (weighted()) {
    const auto needed = (size_t)(int64_t(dec_level()+1) * int64_t(nVars()+1));
    if (vars_act_dec.size() < needed) vars_act_dec.resize(needed, 0);
    at = vars_act_dec.data()+int64_t(nVars()+1)*int64_t(dec_level());
    vars_act_dec_num++;
    at[0] = vars_act_dec_num;
    VERBOSE_DEBUG_DO(cout << "(at[0] = " << at[0] << ") ");
  }

  if (conf.hc_recut && !ignore_td && hc_recut_needed(also_nonindep)) hc_recut();

  // Branching stats, see statistics.hpp
  // a TD that ran but gave no score, or was dropped (weight 0), is not counted
  const bool use_td = td_scored && td_weight > 0 && !ignore_td;
  const bool use_hc = !hcscore.empty() && hc_weight > 0 && !ignore_td;
  double br_max_td = -1;
  double br_min_td = 1e9;
  uint32_t br_td_ties = 0;
  double br_max_hc = -1;
  double br_min_hc = 1e9;

  stats.work_branch += comp_manager->get_super_comp(decisions.top()).nVars();
  all_vars_in_comp(comp_manager->get_super_comp(decisions.top()), it) {
    const uint32_t v = *it;
    // Update at[v] for ALL vars in the component (including already-set ones) so that
    // in_comp stays correct for unset_lit even when find_best_branch is called multiple
    // times at the same dec_level (e.g. inside the SAT loop with !do_sat_vsids).
    if (weighted()) at[v] = vars_act_dec_num;
    if (val(v) != X_TRI) continue;
    VERBOSE_DEBUG_DO(cout << v << " ");

    // They are sorted by var number, so once it's over, we can break
    if (!also_nonindep && v >= opt_indep_support_end) break;
    last_dec_candidates++;

    // If we all are possible, we should first pick the independent ones
    if (also_nonindep && v >= opt_indep_support_end) {
      if (best_var == 0) couldnt_find_indep = true;
      if (best_var != 0 && !couldnt_find_indep) break; // we could find an indep var
    }

    if (v < opt_indep_support_end) is_indep = true;
    if (v < indep_support_end) only_optional_indep = false;
    const ScoreParts parts = score_parts_of(v, ignore_td);
    const double score = parts.total();
    if (use_td) {
      const double t = tdscore[v];
      if (t > br_max_td) { br_max_td = t; br_td_ties = 1; }
      else if (t == br_max_td) br_td_ties++;
      br_min_td = std::min(br_min_td, t);
    }
    if (use_hc) {
      br_max_hc = std::max(br_max_hc, hcscore[v]);
      br_min_hc = std::min(br_min_hc, hcscore[v]);
    }
    if (best_var == 0 || score > best_var_score) {
      if (best_var != 0) { second_score = best_var_score; second_parts = best_parts; have_second = true; }
      best_var = v;
      best_var_score = score;
      best_parts = parts;
    } else if (!have_second || score > second_score) {
      second_score = score;
      second_parts = parts;
      have_second = true;
    }
  }
  VERBOSE_DEBUG_DO(cout << endl);

  if (only_optional_indep && !also_nonindep) {
    is_indep = false;
    return 0;
  }

  if (best_var != 0) {
    stats.br_decisions++;
    stats.br_cands += last_dec_candidates;
    stats.br_dec_level_sum += dec_level();
    const double tot = best_parts.total();
    if (tot > 0) {
      stats.br_share_td += best_parts.td/tot;
      stats.br_share_hc += best_parts.hc/tot;
      stats.br_share_act += best_parts.act/tot;
      stats.br_share_freq += best_parts.freq/tot;
      stats.br_share_rc += best_parts.rc/tot;
    }
    if (have_second) {
      const int band = dec_level() < 10 ? 0 : (dec_level() < 50 ? 1 : 2);
      int decider = 5;
      if (best_var_score != second_score) {
        const double d[5] = {best_parts.td - second_parts.td, best_parts.hc - second_parts.hc,
          best_parts.rc - second_parts.rc, best_parts.act - second_parts.act, best_parts.freq - second_parts.freq};
        decider = std::max_element(d, d+5) - d;
      }
      stats.br_decider[band][decider]++;
      stats.br_decider_w[decider] += last_dec_candidates;
      stats.br_dec_band[band]++;
      if (best_var_score > 0) stats.br_margin[band] += (best_var_score - second_score)/best_var_score;
    }
    if (use_hc) {
      stats.br_hc_decisions++;
      stats.br_hc_obeyed += hcscore[best_var] == br_max_hc;
      stats.br_hc_flat += br_max_hc == br_min_hc;
    }
    if (use_td) {
      stats.br_td_decisions++;
      stats.br_td_ties += br_td_ties;
      stats.br_td_obeyed += tdscore[best_var] == br_max_td;
      stats.br_td_flat += br_max_td == br_min_td;
    }
  }

  return best_var;
}

static double luby(double y, int x){
  // Find the finite subsequence that contains index 'x', and the
  // size of that subsequence:
  int size, seq;
  for (size = 1, seq = 0; size < x+1; seq++, size = 2*size+1);

  while (size-1 != x){
      size = (size-1)>>1;
      seq--;
      x = x % size;
  }

  return pow(y, seq);
}

Counter::RstRet Counter::restart_if_needed() {
  if (appmc_timeout_fired) {
    verb_print(1, "[rst] AppMC timeout fired. Restarting.");
    restart_with_cubes();
    return RstRet::end;
  }
  if (!restart_due()) return RstRet::none;
  return restart_in_search();
}

bool Counter::restart_due() const {
  if (conf.max_num_rst > 0 && (int32_t)stats.num_restarts > conf.max_num_rst) return false;
  if (!conf.do_restart || td_width < conf.rst_min_tw) return false;

  bool restart = false;

  // Conflicts, luby
  if (conf.restart_type == 7) {
    auto cutoff = luby(2, stats.num_restarts) * conf.first_restart+stats.last_restart_num_conflicts;
    verb_print(3, "[rst] Will restart at confl: " << cutoff << " now confl: " << stats.conflicts);
    if (stats.conflicts > cutoff) {
      verb_print(1, "[rst] restarting. Next restart confl: "
          << luby(2, stats.num_restarts+1) * conf.first_restart + stats.conflicts);
      restart = true;
    }
  }

  // Decisions, luby
  if (conf.restart_type == 8) {
      verb_print(3, "[rst] Will restart at decK: "
        << (stats.decisions + luby(2, stats.num_restarts) * conf.first_restart * 20)/1000.0
        << " now decK: " << stats.decisions/1000.0);

    if ((stats.decisions-stats.last_restart_num_decisions) >
      (luby(2, stats.num_restarts) * conf.first_restart * 20)) {
      verb_print(2, "[rst] restarting. Next restart decK: "
        << (stats.decisions + luby(2, stats.num_restarts+1) * conf.first_restart * 20)/1000);
      restart = true;
    }
  }

  // Comps, luby
  if (conf.restart_type == 9) {
    verb_print(3, "[rst] Will restart at comps: "
        << (stats.num_cached_comps + luby(2, stats.num_restarts) * conf.first_restart * 1000)
        << " now comps: " << stats.num_cached_comps);
    if ((stats.num_cached_comps) > (luby(2, stats.num_restarts) * conf.first_restart*1000)) {
      verb_print(2, "[rst] restarting. Next restart comps: "
        << (stats.num_cached_comps + luby(2, stats.num_restarts+1) * conf.first_restart * 1000));
      restart = true;
    }
  }

  return restart;
}

// The AppMC fallback: what was counted becomes cubes, they are blocked, and
// the counter (and its cache) is rebuilt
void Counter::restart_with_cubes() {
  verb_print(2, "************* Restarting.  **************");
  verb_print(2, "Num decisions since last restart: "
    << stats.decisions-stats.last_restart_num_decisions << endl
    << "c o Num conflicts since last restart: "
    << stats.conflicts-stats.last_restart_num_conflicts << endl
    << "c o Num comps since last restart: "
    << stats.num_cache_look_ups-stats.last_restart_num_cache_look_ups);

  // Reset stats
  stats.last_restart_num_conflicts = stats.conflicts;
  stats.last_restart_num_decisions = stats.decisions;
  stats.last_restart_num_cache_look_ups = stats.num_cache_look_ups;

  assert(mini_cubes.empty());
  auto tot_cnt = fg->zero();
  while (dec_level() > 0) {
    verb_print(2, COLBLBACK <<  COLCYN "--> Mini cube gen. "
      << " lev: " << dec_level()
      << " left cnt: " << *decisions.top().left_model_count()
      << " right cnt: " << *decisions.top().right_model_count()
      << COLDEF);
    for(auto i: {0, 1}) {
      const FF& models = decisions.top().get_model_side(i);
      if (models == nullptr || models->is_zero()) continue;
      verb_print(2, "->> branch: " << i << " doing compute_cube...");

      Cube cube;
      if (compute_cube(cube, i)) {
        CHECK_COUNT_DO({
          check_exact_field(fg);
          auto check_cnt = check_count_cms(cube);
          if (*check_cnt != *cube.cnt) {
            cerr << "ERROR [restart loop]: cube cnt mismatch after compute_cube: " << cube << endl;
            cout << "  cube.cnt : " << *cube.cnt << "  check: " << *check_cnt << endl;
            assert(*check_cnt == *cube.cnt);
          }
        });
        mini_cubes.push_back(cube);
        *tot_cnt += *cube.cnt;
        verb_print(2, "[mini-cube] rst: " << stats.num_restarts << " mini cube: " << cube);
      }
      else comp_manager->remove_cache_pollutions_of(decisions.top(), /*skip_missing=*/true);
    }
    reactivate_comps_and_backtrack_trail(false);
    bool const ret = propagate(true);
    assert(ret);
    decisions.pop_back();
    VERY_SLOW_DEBUG_DO(if (!check_watchlists()) {print_trail(false, false);assert(false);});
  }
  verb_print(2, "[mini-cube] rst: " << stats.num_restarts << " tot cnt before overlap: " << tot_cnt);

  // Because of non-chrono backtrack, we need to propagate here:
  // zero decision level stuff now gets propagated at 0-level
  bool const ret = propagate();
  assert(ret && "never UNSAT");
  CHECK_PROPAGATED_DO(check_all_propagated_conflicted());
  stats.num_restarts++;
  readjust_for_restart();
}

// Backtracks to level 0 inside the search, keeping every finished comp's
// cached count. Abandoning a branch normally drops all that was counted in
// it: if a comp not yet counted there is UNSAT, learnt clauses over lits
// outside a finished comp may have pruned some of its models. With a model of
// the trail's decisions, every comp not yet counted is SAT, so no cached count
// is too low. If CMS says UNSAT, the failed assumptions show the branch of
// their highest level is UNSAT: we go there, and the caller backtracks out of
// it as if a conflict had shown it.
Counter::RstRet Counter::restart_in_search() {
  const double my_time = cpu_time();
  stats.last_restart_num_conflicts = stats.conflicts;
  stats.last_restart_num_decisions = stats.decisions;
  stats.last_restart_num_cache_look_ups = stats.num_cache_look_ups;

  vector<CMSat::Lit> ass;
  for (const auto& l: trail)
    if (var(l).decision_level > 0 && var(l).ante.isNull()) ass.push_back(ganak_to_cms_lit(l));
  sat_solver->set_max_confl(conf.rst_sat_confl);
  const auto sat = sat_solver->solve(&ass);
  if (sat == CMSat::l_False) {
    int32_t lev = 0;
    for (const auto& l: sat_solver->get_conflict())
      lev = std::max(lev, var(l.var()+1).decision_level);
    release_assert(lev > 0 && "the formula is SAT");
    verb_print(2, "[rst] trail UNSAT, highest lev in core: " << lev
        << " dec lev: " << dec_level() << " core sz: " << sat_solver->get_conflict().size());
    stats.rst_unsat++;
    go_back_to(lev);
    decisions.top().mark_branch_unsat();
    stats.rst_time += cpu_time() - my_time;
    return RstRet::backtrack;
  }
  if (sat == CMSat::l_Undef) {
    stats.rst_skip_sat++;
    stats.rst_time += cpu_time() - my_time;
    return RstRet::none;
  }

  stats.num_restarts++;
  readjust_for_restart();
  verb_print(2, "[rst] restarting from lev " << dec_level() << " confl: " << stats.conflicts);
  stats.rst_levels_undone += dec_level();
  while (dec_level() > 0) {
    reactivate_comps_and_backtrack_trail(false);
    decisions.pop_back();
  }
  decisions.top().reset_act_branch();
  comp_manager->clean_remain_comps_of(decisions.top());
  decisions.top().reset_remain_comps();
  bool const ret = propagate();
  assert(ret && "the trail is a subset of a propagated one");
  CHECK_PROPAGATED_DO(check_all_propagated_conflicted());
  stats.rst_time += cpu_time() - my_time;
  return RstRet::none;
}

void Counter::readjust_for_restart() {
  // Decay TD weight so stale scores have less influence after each restart
  if (conf.td_weight_restart_decay < 1.0) {
    // The floor must never RAISE the weight: it may have been set below the
    // floor on purpose (TD wider than the indep support, dense graph, ...)
    const double floor_w = std::min(td_weight, (double)conf.td_minweight);
    td_weight *= conf.td_weight_restart_decay;
    td_weight = std::max(td_weight, floor_w);
    verb_print(2, "[rst] td_weight decayed to: " << td_weight);
    const double hc_floor_w = std::min(hc_weight, (double)conf.td_minweight);
    hc_weight *= conf.td_weight_restart_decay;
    hc_weight = std::max(hc_weight, hc_floor_w);
  }

  // Readjust
  if (conf.do_readjust_for_restart) {
    conf.decide = stats.num_restarts%2;
    /* conf.polar_type = (stats.num_restarts % 5 == 3) ? (stats.num_restarts%4) : 0; */
  }
  verb_print(2, "[rst] new config. decide: " << conf.decide
    << " polar_type: " << conf.polar_type);
}

// returns cube in `c`. Uses LEFT/RIGHT branch
// if UNSAT that SAT solver figured out, returns false
//    in this case, the cache elements much be deleted (they are erroneous)
bool Counter::compute_cube(Cube& c, const int side) {
  assert(c.cnt == nullptr);
  assert(c.cnf.empty());
  debug_print(COLWHT "-- " << __func__ << " BEGIN");

  c.cnt = decisions.top().get_model_side(side)->dup();
  debug_print("Own cnt: " << c.cnt);
  for(int32_t i = 0; i < dec_level(); i++) {
    const auto& dec = decisions[i];
    const auto& mul = dec.get_branch_sols(); // ACTIVE branch (i.e. currently counted one)
    if (mul == nullptr || mul->is_zero()) continue;
    *c.cnt *= *mul;
  }
  debug_print("Mult cnt: " << c.cnt);
  if (c.cnt->is_zero()) return false;

  const bool opposite_branch = side != decisions.top().is_right_branch();

  // Add decisions
  debug_print(COLWHT "Indep decisions in the c.cnf: ");
  for(const auto& l: trail) {
    if (!var(l).ante.isNull()) continue;
    if (l.var() >= opt_indep_support_end) continue;
    if (var(l).decision_level == dec_level() && opposite_branch) {
      assert(l == top_dec_lit());
      c.cnf.push_back(l);
    } else {
      c.cnf.push_back(l.neg());
    }
    debug_print_noendl(l << " ");
  }
  c.lbd = calc_lbd(c.cnf);
  debug_print_noendl(COLDEF << endl);

  // Get a solution: assume negation of each blocking literal (i.e. model value)
  vector<CMSat::Lit> ass;
  ass.reserve(c.cnf.size());
  std::ranges::transform(c.cnf, std::back_inserter(ass), [](Lit l){ return ~ganak_to_cms_lit(l); });
  auto solution = sat_solver->solve(&ass);
  debug_print("cube solution: " << solution);
  if (solution == CMSat::l_False) return false;

  // Add values for all components not yet counted
  for(int32_t i = 0; i <= dec_level(); i++) {
    const StackLevel& dec = decisions[i];
    const auto off_start = dec.remaining_comps_ofs();
    const auto off_end = dec.get_unproc_comps_end();
    debug_print("lev: " << i << " off_start: " << off_start << " off_end: " << off_end);
    // add all components; indep-support vars not covered by decisions need to be
    // pinned from the SAT model regardless of whether the component is the one
    // being counted at a deeper level
    for(uint32_t i2 = off_start; i2 < off_end; i2++) {
      const auto& comp = comp_manager->at(i2);
      all_vars_in_comp(*comp, v) {
        Lit const l = Lit(*v, sat_solver->get_model()[*v-1] == CMSat::l_False);
        debug_print("Lit from comp: " << l);
        if (l.var() >= indep_support_end) continue;
        c.cnf.push_back(l);
      }
    }
  }

  // Deduplicate and complete c.cnf so it covers every required indep-support var.
  // Variables in already-processed sub-components (accumulated into branch_mc) and
  // implied (non-decided) vars are not added by the loops above; pin them from the
  // SAT model here so the blocking clause identifies exactly one indep-support
  // assignment and c.cnt = fg->one() is correct for non-weighted.
  {
    set<uint32_t> seen_vars;
    auto it = std::remove_if(c.cnf.begin(), c.cnf.end(),
        [&seen_vars](const Lit& l) { return !seen_vars.insert(l.var()).second; });
    c.cnf.erase(it, c.cnf.end());
    for (uint32_t v = 1; v < indep_support_end; v++) {
      if (seen_vars.count(v)) continue;
      c.cnf.emplace_back(v, sat_solver->get_model()[v-1] == CMSat::l_False);
    }
  }

  // Replace the DPLL-tree-based c.cnt with a value that matches what the cube pins.
  if (weighted()) {
    // For weighted: multiply the weights of all vars in the SAT model.
    // The DPLL count is wrong at restart time because decision literal weights
    // are applied by unset_lit during backtracking, which hasn't happened yet.
    // This produces the FULL weighted count including level-0 assigned vars.
    // count_loop's this_restart_multiplier must NOT be applied to these cubes
    // (it's only for EXIT cubes whose DPLL count omits level-0 var weights).
    c.cnt = fg->one();
    for (uint32_t v = 1; v < opt_indep_support_end; v++) {
      Lit const l(v, sat_solver->get_model()[v-1] == CMSat::l_True);
      *c.cnt *= *get_weight(l);
    }
    if (c.cnt->is_zero()) return false;
  } else {
    // For non-weighted: c.cnf now pins all indep-support vars from the SAT model,
    // so there is exactly one satisfying assignment consistent with this cube.
    c.cnt = fg->one();
  }

#ifdef VERBOSE_DEBUG
  // Show decision stack's comps
  for(int32_t i = 0; i <= dec_level(); i++) {
    const auto& dst = decisions.at(i);
    cout << COLWHT "decisions.at(" << i << "):"
      << " decision var: " << dst.var
      << " num unproc comps: " << dst.num_unproc_comps()
      << " unproc comps end: " << dst.get_unproc_comps_end()
      << " remain comps offs: " << dst.remaining_comps_ofs()
      << " total count here: " << *dst.total_model_count()
      << " left count here: " << *dst.left_model_count()
      << " right count here: " << *dst.right_model_count()
      << " branch: " << dst.is_right_branch() << endl;
    const auto off_start = dst.remaining_comps_ofs();
    const auto off_end = dst.get_unproc_comps_end();
    for(uint32_t i2 = off_start; i2 < off_end; i2++) {
      const auto& comp = comp_manager->at(i2);
      cout << COLWHT "-> comp at: " << setw(3) << i2 << " ID: " << comp->id() << " -- vars : ";
      all_vars_in_comp(*comp, v) cout << *v << " ";
      cout << COLDEF << endl;
    }
  }

  cout << COLORG "cube so far. Size: " << c.cnf.size() << " cube: ";
  for(const auto& l: c.cnf) cout << l << " ";
  cout << endl;
  const auto& tmp = decisions.top().get_model_side(side);
  cout << COLORG "cube's SOLE count: " << *tmp << endl;
  cout << COLORG "cube's RECORDED count: " << *c.cnt << COLDEF << endl;
#endif
#ifdef CHECK_COUNT
  check_exact_field(fg);
  auto check_cnt = check_count_cms(c);
  if (*check_cnt != *c.cnt) {
    cerr << "ERROR [compute_cube]: cnt mismatch for cube: " << c << endl;
    cout << "  recorded c.cnt : " << *c.cnt << endl;
    cout << "  actual check   : " << *check_cnt << endl;
    cout << "  dec_level      : " << dec_level() << " side: " << side << endl;
    // c.cnt accumulation breakdown
    cout << "  top get_model_side(" << side << "): "
         << *decisions.top().get_model_side(side) << endl;
    for (int32_t i = 0; i < dec_level(); i++) {
      const auto& mul = decisions[i].get_branch_sols();
      cout << "  lev " << i << " get_branch_sols: ";
      if (mul) cout << *mul; else cout << "null";
      cout << endl;
    }
    // For each level below dec_level, show the excluded "last component"
    // and how many of its indep-support vars are/aren't pinned in c.cnf
    {
      set<uint32_t> cnf_vars;
      for (const auto& l : c.cnf) cnf_vars.insert(l.var());
      for (int32_t i = 0; i < dec_level(); i++) {
        const StackLevel& dec = decisions[i];
        const auto off_start = dec.remaining_comps_ofs();
        const auto off_end   = dec.get_unproc_comps_end();
        if (off_end == 0 || off_end <= off_start) continue;
        const auto& excl_comp = comp_manager->at(off_end - 1);
        cout << "  lev " << i << " excluded last comp (id=" << excl_comp->id() << ") vars: ";
        all_vars_in_comp(*excl_comp, v) cout << *v << " ";
        cout << endl;
        uint32_t covered = 0, uncovered = 0;
        all_vars_in_comp(*excl_comp, v) {
          if (*v < indep_support_end) {
            if (cnf_vars.count(*v)) covered++;
            else uncovered++;
          }
        }
        cout << "  lev " << i << " excluded comp indep covered/uncovered: "
             << covered << "/" << uncovered << endl;
        if (uncovered > 0) {
          cout << "  lev " << i << " UNCOVERED vars: ";
          all_vars_in_comp(*excl_comp, v) {
            if (*v < indep_support_end && !cnf_vars.count(*v))
              cout << *v << " ";
          }
          cout << endl;
        }
      }
      cout << "  indep_support_end: " << indep_support_end
           << " opt_indep_support_end: " << opt_indep_support_end << endl;
      cout << "  opposite_branch: " << opposite_branch << endl;
    }
    print_all_levels();
    assert(*check_cnt == *c.cnt);
  }
#endif
  return true;
}

// Checks one-by-one using a SAT solver
FF Counter::check_count(const bool also_incl_curr_and_later_dec) {
    check_exact_field(fg);
    //let's get vars active
    set<uint32_t> active;

    const auto& s = decisions.top();
    auto const& sup_at = s.super_comp();
    const auto& c = comp_manager->at(sup_at);
#ifdef VERBOSE_DEBUG
    cout << "-> Checking count. also_incl_curr_and_later_dec: " COLRED << std::boolalpha <<  also_incl_curr_and_later_dec << COLDEF
      << " dec lev: " << dec_level() << " [ stats: decisions so far: " << stats.decisions << " confl so far: " << stats.conflicts << " ]" << endl;
    cout << "-> Vars in comp_manager->at(" << sup_at << ")."
      << " num vars: " << c->nVars() << " vars: ";
    for(uint32_t i = 0; i < c->nVars(); i++) cout << c->vars_begin()[i] << " ";
    cout << endl;
#endif

    auto dec_w = fg->one();
    for(uint32_t i = 0; i < c->nVars(); i++) {
      uint32_t const v = c->vars_begin()[i];
      if (v < opt_indep_support_end) {
        active.insert(v);
        if (weighted() && val(v) != X_TRI && var(v).decision_level == dec_level()) {
          *dec_w *= *get_weight(Lit(v, val(v) == T_TRI));
          if (!get_weight(Lit(v, val(v) == T_TRI))->is_one()) {
            debug_print(COLYEL "mult var: " << setw(4) << v << " val: " << setw(3) << val(v)
              << " weight: " << setw(9) << *get_weight(Lit(v, val(v) == T_TRI)) << COLDEF
              << " dec_lev: " << var(v).decision_level);
          }
        }
      }
    }

#ifdef VERBOSE_DEBUG
    cout << "active for count chk: "; for(const auto&a: active) cout << a << " "; cout << endl;
#endif
    // Check dec level 0's
    vector<CMSat::Lit> cl;
    for(const auto& t: trail) {
      if (var(t).decision_level == 0) {
        cl = { ~ganak_to_cms_lit(t) };
        auto ret = sat_solver->solve(&cl);
        if (ret != CMSat::l_False) {
          cerr << "ERROR: unit " << t << " is not correct!!" << endl;
          assert(false);
        }
      }
    }

    // Checking
    VERBOSE_DEBUG_DO(print_trail());
    debug_print("dec lev: " << dec_level());
    VERBOSE_DEBUG_DO(if (!trail.empty()) cout << "top dec lit: " << top_dec_lit() << endl;);
    CMSat::SATSolver s2;
    CMSat::copy_solver_to_solver(sat_solver.get(), &s2);
    for(const auto& t: trail) {
      if (!also_incl_curr_and_later_dec) {
        if (var(t).decision_level >= dec_level()) continue;
      }
      // don't include propagations or lev0 stuff
      if (!var(t).ante.isNull() || var(t).decision_level == 0) continue;
      cl ={ ganak_to_cms_lit(t) };
      s2.add_clause(cl);
    }
    auto cnt = fg->zero();
    bool solution_exist = false;
    while(true) {
      auto ret = s2.solve();
      if (ret == CMSat::l_True) {
        solution_exist = true;
        if (!weighted()) *cnt += *fg->one();
        else {
          auto cube_cnt = fg->one();
          for(uint32_t i = 0; i < s2.nVars(); i++) {
            if (active.count(i+1)
                && (val(i+1) == X_TRI || var(i+1).decision_level >= dec_level())
                ) {
              *cube_cnt *= *get_weight(Lit(i+1, s2.get_model()[i] == CMSat::l_True));
            }
          }
          VERBOSE_DEBUG_DO(cout << *cube_cnt << " + ";);
          *cnt += *cube_cnt;
        }

        // Ban solution
        cl.clear();
        for(uint32_t i = 0; i < s2.nVars(); i++) {
          if (active.count(i+1)) {
            CMSat::Lit const l = CMSat::Lit(i, s2.get_model()[i] == CMSat::l_False);
            cl.push_back(~l);
          }
        }
        /* cout << "banning sol: " << cl << endl; */
        s2.add_clause(cl);
      } else if (ret == CMSat::l_False) break;
      else assert(false);
    }
    VERBOSE_DEBUG_DO(cout << endl);
    auto after_mul = fg->zero();
    if (!decisions.top().is_right_branch()) {
      FF tmp = decisions.top().left_model_count()->dup();
      *tmp *= *dec_w;
      *after_mul += *tmp;
      *after_mul += *decisions.top().right_model_count();
    } else {
      *after_mul += *decisions.top().left_model_count();
      FF tmp = decisions.top().right_model_count()->dup();
      *tmp *= *dec_w;
      *after_mul += *tmp;
    }
    debug_print("correct                            : " << setprecision(10) << *cnt);
    debug_print("after_mul:                         : " << *after_mul);
    debug_print("dec_w                              : " << *dec_w);
    debug_print("active                             : " << (decisions.top().is_right_branch() ? "right" : "left"));
    debug_print("ds.top().left_model_count()    : " << *decisions.top().left_model_count());
    debug_print("ds.top().right_model_count()   : " << *decisions.top().right_model_count());

    // It can be that a subcomponent above is UNSAT, in that case, it'd be UNSAT
    // and the count cannot be checked
    if (solution_exist) {
      if (!weighted()) {
        assert(*decisions.top().total_model_count() == *cnt);
      }
      else {
        bool okay = true;
        auto diff = after_mul->dup();
        *diff-= *cnt;
        if (!diff->is_zero()) {
          auto diff_ratio = diff->dup();
          *diff_ratio /= *cnt;
          debug_print("OOps, diff              : " << *diff << " diff ratio: " << *diff_ratio);
          print_all_levels();
          okay = false;
        }
        assert(okay);
      }
    }
    cout << setprecision(3);
    return cnt;
}

RetState Counter::backtrack() {
  debug_print("in " << __FUNCTION__ << " now. Dec lev: " << dec_level());
  assert(decisions.top().remaining_comps_ofs() <= comp_manager->comp_stack_size());

  //When we enter, either it must be UNSAT, or there must be no other component possible.
  //As we backtrack, another component can become possible
  assert(decisions.top().branch_found_unsat() || decisions.top().branch_is_zero() ||
      !decisions.top().another_comp_possible() || dec_level() == 0);
  do {
#ifdef VERBOSE_DEBUG
    if (dec_level() > 0) {
      debug_print("[backtrack] top count here: " << *decisions.top().total_model_count()
        << " left: " << *decisions.top().left_model_count()
        << " right: " << *decisions.top().right_model_count()
        << " is right: " << decisions.top().is_right_branch()
        << " dec lit: " << top_dec_lit()
        << " dec lev: " << dec_level());
    }
#endif
    // unweighted, zero == UNSAT
    if (!weighted() && decisions.top().branch_is_zero()) decisions.top().mark_branch_unsat();
    if (decisions.top().branch_found_unsat()) {
      comp_manager->remove_cache_pollutions_of(decisions.top());
    } else if (decisions.top().another_comp_possible()) {
      debug_print("[backtrack] Processing another comp at dec lev "
          << dec_level()
          << " instead of backtracking." << " Num unprocessed comps: "
          << decisions.top().num_unproc_comps()
          << " so far the count: " << *decisions.top().total_model_count());
      return PROCESS_COMPONENT;
    }

    // We have NOT explored the other side and it hasn't been re-written to be
    // propagation.
    if (!decisions.top().is_right_branch() && var(top_dec_lit()).ante.isNull()) {
      debug_print("[backtrack] We have NOT explored the right branch (isSecondBranch==false). Let's do it!"
          << " -- dec lev: " << dec_level());
      const Lit lit = top_dec_lit();
      assert(dec_level() > 0);
      CHECK_COUNT_DO(check_count(true));
      SLOW_DEBUG_DO(assert(decisions.top().right_model_count()->is_zero()));
      // could be the flipped that's FALSEified so that would
      // mean the watchlist is not "sane". We need to propagate the flipped var and
      // then it'll be fine
      /* CHECK_PROPAGATED_DO(check_all_propagated_conflicted()); */

      // NOTE: replacing a decision literal x with y when y->x binary clause exists does
      // not work, because we'll count (x, y) = 01 (left hand branch), and
      // 10 (right hand branch, setting y = 0, forcing x = 1), but not 11.
      compiler->save_left_lits();
      reactivate_comps_and_backtrack_trail(false);
      decisions.top().change_to_right_branch();
      bool const ret = propagate(true);
      assert(ret);
      debug_print("[backtrack] Flipping lit to: " << lit.neg() << " val is: " << val_to_str(val(lit)));
      if (val(lit.neg()) == X_TRI) {
        set_lit(lit.neg(), dec_level());
        VERBOSE_DEBUG_DO(print_trail());
        debug_print(COLORGBG "[backtrack] Backtrack finished -- we flipped the branch. "
            "count left: " << *decisions.top().left_model_count()
            << " count right: " << *decisions.top().right_model_count());
        return RESOLVED;
      }
      assert(val(lit.neg()) == F_TRI && "Cannot be TRUE because that would mean that the branch we just explored was UNSAT and we should have detected that");
      decisions.top().mark_branch_unsat();
      continue;
    }
    debug_print(COLORGBG "[backtrack] We have explored BOTH branches, actually BACKTRACKING."
        << " -- dec lev: " << dec_level());
    if (dec_level() == 0) {
      // Backtrack from end, i.e. finished.
      debug_print(COLORGBG "[backtrack] Backtracking from lev 0, i.e. ending");
      CHECK_COUNT_DO(check_count());
      break;
    }

    CHECK_COUNT_DO(check_count());
    // d-DNNF: build this level's OR node before the trail is undone (right-branch lits).
    compiler->build_level_node();
    reactivate_comps_and_backtrack_trail(false);
    assert(dec_level() >= 1);
    const FF tot = decisions.top().total_model_count();
    if (conf.do_use_cache) {
#ifdef VERBOSE_DEBUG
      cout << "comp vars: ";
      all_vars_in_comp(comp_manager->get_super_comp(decisions.top()), it) cout << *it << " ";
      cout << endl;
#endif
      if (weighted()) {
        FF cnt = tot->dup();
        all_vars_in_comp(comp_manager->get_super_comp(decisions.top()), it) {
          if (val(*it) != X_TRI && var(*it).decision_level < dec_level()) {
            Lit const l(*it, val(*it) == T_TRI);
            if (l.var() < opt_indep_support_end && !get_weight(l)->is_one()) {
              debug_print(COLYEL2 << "MULT STORE var: " << setw(3) << *it
                << " val: " << val_to_str(val(*it))
                << " dec lev: " << var(*it).decision_level);
              *cnt *= *get_weight(Lit(*it, val(*it) == T_TRI));
            }
          }
        }
        comp_manager->save_count(decisions.top().super_comp(), cnt);
      } else {
        comp_manager->save_count(decisions.top().super_comp(), tot);
      }
      compiler->record_comp_node();
    }

#ifdef VERBOSE_DEBUG
    const auto parent_count_before = (decisions.end() - 2)->total_model_count()->dup();
    const auto parent_count_before_left = (decisions.end() - 2)->left_model_count()->dup();
    const auto parent_count_before_right = (decisions.end() - 2)->right_model_count()->dup();
#endif
    if (decisions.top().sweep_bucket >= 0) sweep_cost_branch_sample(decisions.top());
    if (decisions.top().buddy_bucket >= 0) buddy_cm_dpll_sample(decisions.top());
    // so the parent's cache cleanup runs
    if (decisions.top().comp_unsat()) (decisions.end() - 2)->mark_branch_unsat();
    else (decisions.end() - 2)->include_solution(tot);
    compiler->attach_to_parent();
    decisions.pop_back();

    auto& dst = decisions.top();
    debug_print(__FUNCTION__  << " -> Backtracked to level " << dec_level()
        // NOTE: -1 here because we have JUST processed the child
        //     ->> (see below next_unproc_comp() call)
        << " num unprocessed comps here: " << dst.num_unproc_comps()-1
        << " current count here: " << *dst.total_model_count()
        << " branch: " << dst.is_right_branch()
        << " before including child it was: " <<  *parent_count_before
        << " (left: " << *parent_count_before_left
        << " right: " << *parent_count_before_right
        << ")");

    dst.next_unproc_comp(); // step to the next comp not yet processed
    assert(dst.remaining_comps_ofs() < comp_manager->comp_stack_size() + 1);
  } while (true);
  return EXIT;
}

void Counter::print_dec_info() const {
  cout << "dec lits: " << endl;
  for(uint32_t i = 1; i < decisions.size(); i ++) {
    uint32_t const dvar = decisions[i].var;
    Lit const l = Lit(dvar, val(dvar) == T_TRI);
    cout << "dec lev: " << setw(3) << i <<
      " lit: " << setw(6)
      << l
      << " is right: "
      << (int)decisions[i].is_right_branch()
      << " ante: " << setw(10) << var(l).ante
      << " lev: " << var(l).decision_level
      << endl;
  }
}

void Counter::print_conflict_info() const
{
  print_dec_info();
  cout << "UIP cl lits: " << endl;
  print_cl(uip_clause);
  cout << "uip_clause[0]: " << uip_clause[0] << endl;
}

void Counter::print_comp_stack_info() const {
    cout << "decisions.top().remaining_comps_ofs(): "
      << decisions.top().remaining_comps_ofs() << endl;
    cout << "comp_manager->comp_stack_size(): " <<
      comp_manager->comp_stack_size() << endl;
}

struct UIPFixer {
  UIPFixer(vector<VarData>& _vars) : vars(_vars) { }
  bool operator()(const Lit& a, const Lit& b) const {
    auto a_dec = vars[a.var()].decision_level;
    auto b_dec = vars[b.var()].decision_level;
    if (a_dec != b_dec) return a_dec > b_dec;
    return !vars[a.var()].ante.isAnt();
  }
  vector<VarData>& vars;
};

int32_t Counter::find_backtrack_level_of_learnt() {
  assert(!uip_clause.empty());
  auto max_it = std::max_element(uip_clause.begin(), uip_clause.end(),
      [this](const Lit& a, const Lit& b) {
        return var(a).decision_level < var(b).decision_level;
      });
  std::swap(*max_it, uip_clause[0]);
  return var(uip_clause[0]).decision_level;
}

int32_t Counter::find_lev_to_set([[maybe_unused]] const int32_t backj) {
  assert(!uip_clause.empty());
  if (uip_clause.size() == 1) return 0;
  // uip_clause[0] is the UIP at level backj; find the second-highest level among the rest
  auto best_it = std::max_element(uip_clause.begin() + 1, uip_clause.end(),
      [this](const Lit& a, const Lit& b) {
        return var(a).decision_level < var(b).decision_level;
      });
  int32_t const lev_to_set = var(*best_it).decision_level;
  debug_print("lev_to_set: " << lev_to_set << " backj: " << backj);
  assert(lev_to_set < backj && "Guaranteed by 1-UIP: if size > 1, "
      "at least one non-UIP literal exists at a level strictly below backj (the UIP's level)");
  std::swap(uip_clause[1], *best_it);
  return lev_to_set;
}

void Counter::print_trail(bool check_entail, bool check_anything) const {
  cout << "Current trail :" << endl;
  for(uint32_t i = 0; i < trail.size(); i++) {
    const auto l = trail[i];
    cout << "lit " << std:: left << setw(6) << l
      << " lev: " << setw(4) << var(l).decision_level
      << " ante: " << setw(5) << std::left << var(l).ante
    << " val: " << setw(8) << lit_val_str(l)
    << " trail pos: " << setw(4) << i
    << " sublevel: "  << setw(3) << var(l).sublevel << endl;
  }
  cout << "qhead: " << qhead << endl;
  if (check_anything) check_trail(check_entail);
}

void Counter::go_back_to(int32_t backj, bool may_keep) {
  debug_print("going back to lev: " << backj << " dec level now: " << dec_level());
  while(dec_level() > backj) {
    debug_print("at dec lit: " << top_dec_lit() << " lev: " << dec_level()
        << " cnt: " << *decisions.top().total_model_count());
    VERBOSE_DEBUG_DO(print_comp_stack_info());
    decisions.top().mark_branch_unsat();
    if (!sat_mode()) {
      comp_manager->remove_cache_pollutions_of(decisions.top());
    }
    reactivate_comps_and_backtrack_trail(false);
    decisions.pop_back();
    decisions.top().zero_out_branch_sol();
    compiler->branch_reset();
    if (!sat_mode()) {
      if (may_keep && dec_level() == backj && conf.bj_defer) {
        // Its finished comps stay valid unless this branch turns out UNSAT,
        // and then removing its pollution removes them too
        const CacheEntryID from = comp_manager->pollution_start_of(decisions.top());
        auto& kf = decisions.top().kept_from;
        if (from != 0 && (kf == 0 || from < kf)) kf = from;
        stats.bj_deferred++;
      } else comp_manager->remove_cache_pollutions_of(decisions.top());
      comp_manager->clean_remain_comps_of(decisions.top());
      decisions.top().reset_remain_comps();
    }
    debug_print("now at dec lit: " << top_dec_lit() << " lev: " << dec_level()
        << " cnt:" <<  *decisions.top().total_model_count());
  }
  VERBOSE_DEBUG_DO(print_comp_stack_info());
  debug_print("DONE backw cleaning");
}

void Counter::check_trail([[maybe_unused]] bool check_entail, bool force_check_units) const {
  assert(ok);
  if (decisions.empty()) {
    assert(trail.empty());
    return; // root level before any decisions, nothing to check
  }

  // Check units. Dec level 0 is when we enqueue them, so can't check there
  if (force_check_units || dec_level() > 0) {
    set<Lit> units;
    for(const auto& l: unit_cls) {
      assert(!units.count(l.neg()) && "UNSAT cannot be implied by units, we should be !ok then");
      units.insert(l);
      assert(val(l) == T_TRI);
    }
    for(const auto& l: trail) units.erase(l);
    if (!units.empty()) {
      cerr << "ERROR: Unit cls not in trail: ";
      for(const auto& u: units) cout << u << " ";
      cout << endl;
      assert(false);
    }
  }

  vector<uint32_t> num_decs_at_level(dec_level()+1, 0);
  bool entailment_fail = false;
  for(const auto& t: trail) {
    int32_t const lev = var(t).decision_level;
    if (lev > dec_level()) {
      cout << "Too high decision level enqueued." << endl;
      assert(false);
    }
    if (var(t).ante.isNull() && lev > 0) {
      num_decs_at_level.at(lev)++;
      if (num_decs_at_level.at(lev) >= 2) {
        cerr << "ERROR: Two or more of decs at level: " << lev << " trail follows." << endl;
        print_trail(false, false);
        assert(false);
      }
    }
    if (val(t) != T_TRI) {
      assert(false && "Trail is wrong, trail[val] is not TRUE");
    }
#ifdef CHECK_TRAIL_ENTAILMENT
    if (check_entail && sat_solver) {
      // Check entailment
      // No need to check if we are flipping and immediately backtracking
      if (!var(t).ante.isNull()) {
        CMSat::SATSolver s2;
        CMSat::copy_solver_to_solver(sat_solver.get(), &s2);
        vector<CMSat::Lit> cl = { ~ganak_to_cms_lit(t) }; //add opposite of implied
        s2.add_clause(cl);
        int32_t this_lev = var(t).decision_level;
        for(const auto& t2: trail) {
          if (var(t2).ante.isNull() &&
              var(t2).decision_level <= this_lev &&
              var(t2).decision_level != 0) {
            cl = { ganak_to_cms_lit(t2) }; // add all decisions (non-negated)
            s2.add_clause(cl);
          }
        }
        auto ret = s2.solve();
        if (ret != CMSat::l_False) {
          cout << "Not implied by decisions above or at its level "
            << this_lev << " lit: " << t << " solver said: " << ret << endl;
          entailment_fail = true;
        }
      }
    }
#endif
  }
  if (entailment_fail) {
    cout << "Entailment fail." << endl;
    print_trail(false, false);
    print_dec_info();
  }
  assert(!entailment_fail);
}

bool Counter::is_implied(const vector<Lit>& cl) {
    assert(sat_solver);
    vector<CMSat::Lit> lits;
    lits.reserve(cl.size());
    std::ranges::transform(cl, std::back_inserter(lits), [](Lit l){ return ~ganak_to_cms_lit(l); });
    debug_print("to check lits: " << lits);
    auto ret = sat_solver->solve(&lits);
    debug_print("Ret: " << ret);
    return ret == CMSat::l_False;
}


void Counter::check_implied(const vector<Lit>& cl) {
  bool const implied = is_implied(cl);
  if (!implied) {
    cerr << "ERROR, not implied" << endl;
    cout << "last dec lit: " << top_dec_lit() << endl;
    print_comp_stack_info();
    print_conflict_info();
    assert(false);
  }
}

void Counter::reduce_db_if_needed() {
  if (stats.learnt_cls_added > last_reducedb_cls_added+conf.reduce_db_everyN) {
    reduce_db();
    if (stats.cls_deleted_since_compaction > conf.consolidate_every_n && alloc->consolidate(this)) {
        stats.cls_deleted_since_compaction = 0;
    }
    last_reducedb_confl = stats.conflicts;
    last_reducedb_cls_added = stats.learnt_cls_added;
    last_reducedb_dec = stats.decisions;
  }
}

///out-ganak-7178163.pbs101-2/mc2023_track3_152.cnf.gz.out_d4
RetState Counter::resolve_conflict() {
  VERBOSE_DEBUG_DO(cout << "******" << __FUNCTION__<< " START" << endl);
  VERBOSE_DEBUG_DO(print_trail());

  create_uip_cl();
  if (uip_clause.size() == 1 && !exists_unit_cl_of(uip_clause[0]))
    unit_cls.push_back(uip_clause[0]);

  assert(uip_clause.front() != NOT_A_LIT);

  reduce_db_if_needed();
  VERBOSE_DEBUG_DO(print_conflict_info());

  stats.conflicts++;
  assert(decisions.top().remaining_comps_ofs() <= comp_manager->comp_stack_size());
  decisions.top().zero_out_branch_sol();
  decisions.top().mark_branch_unsat();

  VERBOSE_DEBUG_DO(cout << "backwards cleaning" << endl);
  VERBOSE_DEBUG_DO(print_comp_stack_info());
  int32_t const backj = find_backtrack_level_of_learnt();
  int32_t const lev_to_set = find_lev_to_set(backj);

  debug_print("backj: " << backj << " lev_to_set: " << lev_to_set);
  bool const flipped_declit = (
      uip_clause[0].var() == decisions.at(backj).var
           && lev_to_set == backj-1);
  // --compile: a flip sets the lit at backj-1 without resetting that level, so
  // what it implies in a sibling comp not yet searched is on no arc (issue #132)
  if (!flipped_declit || (sat_mode() && backj-1 >= sat_start_dec_level)
      || (compiler->active() && !sat_mode())) {
    debug_print("---- NOT FLIPPED DECLIT ----------");
    VERBOSE_DEBUG_DO(print_trail(true, false));
    VERBOSE_DEBUG_DO(print_conflict_info());
    debug_print("Not flipped. backj: " << backj << " lev_to_set: " << lev_to_set
      << " current lev: " << dec_level());
    // --compile: no chronological backtracking. A lit asserted below the
    // current level would be recorded both by the children already compiled
    // (which derived it themselves) and by its own level: not decomposable.
    // Backjumping to its level resets that branch, so it is compiled once.
    // (Also in SAT mode: a lit it asserts below its start would be lost too.)
    if (compiler->active()) go_back_to(lev_to_set);
    else go_back_to(backj-1, !sat_mode());
    auto ant = add_uip_confl_cl(uip_clause);
    set_lit(uip_clause[0], lev_to_set, ant);
    VERBOSE_DEBUG_DO(print_trail());
    return RESOLVED;
  }

  assert(flipped_declit);
  VERBOSE_DEBUG_DO(cout << "after finding backj lev: " << backj << " lev_to_set: " << lev_to_set <<  endl);
  VERBOSE_DEBUG_DO(print_conflict_info());

  go_back_to(backj);
  VERBOSE_DEBUG_DO(print_conflict_info());
  debug_print("dec_level(): " << dec_level());

  Antecedent ant;
  assert(!uip_clause.empty());
  CHECK_IMPLIED_DO(check_implied(uip_clause));
  if (dec_level() > 0) {
    assert(top_dec_lit().neg() == uip_clause[0]);
    debug_print("FLIPPING. Setting reason the conflict cl");
    assert(var(uip_clause[0]).decision_level != -1);
    ant = add_uip_confl_cl(uip_clause);
    var(top_dec_lit()).ante = ant;
  }
  debug_print("Ant is :" << ant);
  debug_print("AFTER conflict, setup: ");
  VERBOSE_DEBUG_DO(print_conflict_info());
  debug_print("is right here? " << decisions.top().is_right_branch());

  decisions.top().zero_out_branch_sol();
  decisions.top().mark_branch_unsat();
  if (!sat_mode()) {
    comp_manager->remove_cache_pollutions_of(decisions.top());
    decisions.top().reset_remain_comps();
  }

  if (decisions.top().is_right_branch()) {
    reactivate_comps_and_backtrack_trail(false);
    set_lit(uip_clause[0], lev_to_set, ant);
    qhead = std::min(qhead, var(uip_clause[0]).sublevel);
    if (!propagate()) return GO_AGAIN;

#ifdef VERBOSE_DEBUG
    cout << "FLIPPED Returning from resolveConflict() with:";
    print_conflict_info();
    print_trail(false); // we re-written the level above, so entailment
                        // may fail. when backtracking it'll be fine, though
    cout << "We have already counted this LEFT branch, so we backtrack now." << endl;
#endif
    return BACKTRACK;
  }

  if (dec_level() > 0 && !sat_mode()) {
    assert(decisions.top().remaining_comps_ofs() == comp_manager->comp_stack_size());
  }

  reactivate_comps_and_backtrack_trail(false);
  decisions.top().change_to_right_branch();
  set_lit(uip_clause[0], lev_to_set, ant);

#ifdef VERBOSE_DEBUG
  cout << "Returning from resolveConflict() with:";
  print_conflict_info();
  print_trail();
#endif

  return RESOLVED; // will ALWAYS propagate afterwards.
}

inline void Counter::get_maxlev_maxind(ClauseOfs ofs, int32_t& maxlev, uint32_t& maxind) {
  Clause& cl = *alloc->ptr(ofs);
  auto* best = std::max_element(cl.begin() + 2, cl.end(),
      [this](Lit a, Lit b) { return var(a).decision_level < var(b).decision_level; });
  if (best != cl.end()) {
    int32_t const nlev = var(*best).decision_level;
    debug_print("best l: " << *best << " var(*best).decision_level: " << nlev << " maxlev: " << maxlev);
    if (nlev > maxlev) { maxlev = nlev; maxind = best - cl.begin(); }
  }
}

bool Counter::propagate(bool out_of_order) {
  confl = Antecedent();
  debug_print("qhead in propagate(): " << qhead << " trail sz: " << trail.size() << " dec lev: " << dec_level() << " trail follows.");
  VERBOSE_DEBUG_DO(print_trail());
  uint64_t prop_cl = 0;
  const uint32_t qhead_start = qhead;
  for (; qhead < trail.size(); qhead++) {
    const Lit plit = trail[qhead].neg();
    const int32_t lev = var(plit).decision_level;
    bool lev_at_declev = false;

    if (!out_of_order)
      lev_at_declev = decisions.size() <= 1 || var(top_dec_lit()).decision_level == lev;
    debug_print("&&Propagating: " << plit.neg() << " qhead: " << qhead << " lev: " << lev);

    //Propagate bin clauses
    for (const auto& bincl : watches[plit].binaries) {
      const auto& l = bincl.lit();
      const auto lval = val(l);
      if (lval == F_TRI) {
        set_confl_state(plit, l);
        VERBOSE_DEBUG_DO(cout << "Bin confl. otherlit: " << l << endl);
      } else if (lval == X_TRI) {
        set_lit(l, lev, Antecedent(plit));
        VERBOSE_DEBUG_DO(cout << "Bin prop: " << l << " lev: " << lev << endl);
      }
    }

    //Propagate long clauses
    auto& ws = watches[plit].watch_list_;

#if 0
    cout << "prop-> will go through norm cl:" << endl;
    for(const auto& w: ws) {
      cout << "norm cl offsets: " << w.ofs << " cl: ";
      const auto ofs = w.ofs;
      for(Lit* c = beginOf(ofs); *c != NOT_A_LIT; c++) { cout << *c << " "; }
    }
    cout << "--> will do it now... " << endl;
#endif

    auto* it2 = ws.begin();
    auto* it = ws.begin();
    for (; it != ws.end(); it++) {
      if (is_true(it->blckLit)) { *it2++ = *it;
        debug_print("cl ofs: " << it->ofs << " blocked on lit: " << it->blckLit << " -> skipping");
        continue; }

      const auto ofs = it->ofs;
      Clause& c = *alloc->ptr(ofs);
      prop_cl++;
      if (c[0] == plit) { std::swap(c[0], c[1]); }

#ifdef VERBOSE_DEBUG
      cout << "Prop Norm cl: " << ofs << " red: " << std::boolalpha << (bool)c.red << endl;
      for(const auto&l: c) {
        cout << "lit " << setw(6) << l
          << " lev: " << setw(4) << var(l).decision_level
          << " ante: " << setw(5) << std::left << var(l).ante
          << " val: " << lit_val_str(l) << endl;
      }
#endif

      assert(c[1] == plit);
      if (is_true(c[0])) {
        *it2++ = ClOffsBlckL(ofs, c[0]);
        continue;
      }

      // Search from cached position, wrap around if needed (Gent 2013)
      uint32_t start = (c.pos < c.sz) ? c.pos : 2;
      uint32_t i = start;
      for (; i < c.sz; i++) if (!is_false(c[i])) break;
      if (i == c.sz) {
        for (i = 2; i < start; i++) if (!is_false(c[i])) break;
        if (i == start) i = c.sz; // not found
      }
      // either we found a free or satisfied lit
      if (i != c.sz) {
        c.pos = i;
        c[1] = c[i];
        c[i] = plit;
        debug_print("New watch for cl: " << c[1]);
        watches[c[1]].add_cl(ofs, c[0]);
      } else {
        *it2++ = *it;
        if (val(c[0]) == F_TRI) {
          debug_print("Conflicting state from norm cl offs: " << ofs);
          set_confl_state(&c);
          it++;
          break;
        }
        {
          assert(val(c[0]) == X_TRI);
          debug_print("prop long lev: " << lev << " dec_stack.get_lev : " << dec_level());
          if (lev_at_declev) {
            set_lit(c[0], lev, Antecedent(ofs));
            debug_print("Norm long prop: " << c[0] << " lev: " << lev);
          } else {
            int32_t maxlev = lev;
            uint32_t maxind = 1;
            get_maxlev_maxind(ofs, maxlev, maxind);
            if (maxind != 1) {
                std::swap(c[1], c[maxind]);
                it2--; // undo last watch
                watches[c[1]].add_cl(ofs, plit);
            }
            set_lit(c[0], maxlev, Antecedent(ofs));
            VERBOSE_DEBUG_DO(cout << "Weird long prop: " << c[0] << " lev: " << maxlev << endl);
          }
        }
      }
    }
    while(it != ws.end()) *it2++ = *it++;
    ws.resize(it2-ws.begin());
    if (!confl.isNull()) break;
  }
  VERY_SLOW_DEBUG_DO(
      if (confl.isNull()) check_trail();
      if (confl.isNull() && !check_watchlists()) {
        print_trail(false, false);
        assert(false);
    });
  CHECK_PROPAGATED_DO(if (confl.isNull()) check_all_propagated_conflicted());
  debug_print("After propagate, qhead is: " << qhead << " conflict: " << std::boolalpha << !confl.isNull());
  stats.work_prop_cl += prop_cl;
  stats.work_prop += qhead - qhead_start;
  return confl.isNull();
}

bool Counter::lit_redundant(Lit p, uint32_t abstract_levels) {
    debug_print(__func__ << " called");

    analyze_stack.clear();
    analyze_stack.push_back(p);

    Lit* c = nullptr;
    uint32_t size;
    size_t const top = to_clear.size();
    while (!analyze_stack.empty()) {
      debug_print("At point in lit_redundant: " << analyze_stack.back());
      const auto reason = var(analyze_stack.back()).ante;
      assert(reason.isAnt());  //Must have a reason
      p = analyze_stack.back();
      analyze_stack.pop_back();
      fill_cl(reason, c, size, p);

      for (uint32_t i = 1; i < size; i++) {
        debug_print("at i: " << i);
        Lit const p2 = c[i];
        debug_print("Examining lit " << p2 << " seen: " << (int)seen[p2.var()]);
        if (var(p2).decision_level == 0) continue;
        if (seen[p2.var()] == 4) {
          // Poison: a previous lit_redundant call proved this variable
          // blocks removal. Mark all intermediates as poison too, and fail.
          debug_print("lit " << p2 << " POISONED");
          for (size_t j = top; j < to_clear.size(); j++) seen[to_clear[j]] = 4;
          return false;
        }
        if (seen[p2.var()]) continue; // in clause or already proven removable
        if (var(p2).ante.isAnt()
            && (abst_level(p2.var()) & abstract_levels) != 0
        ) {
            debug_print("lit " << p2 << " OK");
            seen[p2.var()] = 1;
            analyze_stack.push_back(p2);
            to_clear.push_back(p2.var());
        } else {
            debug_print("lit " << p2 << " NOT OK -- poisoning");
            // Mark all intermediates explored in this call as poison
            for (size_t j = top; j < to_clear.size(); j++) seen[to_clear[j]] = 4;
            // Mark the failing variable as poison too
            if (!seen[p2.var()]) {
              seen[p2.var()] = 4;
              to_clear.push_back(p2.var());
            }
            return false;
        }
      }
    }
    debug_print("Returning OK from " << __func__);
    return true;
}

uint32_t Counter::abst_level(const uint32_t x) const {
  return ((uint32_t)1) << (var_data[x].decision_level & 31);
}

void Counter::recursive_cc_min() {
  VERBOSE_DEBUG_DO(print_conflict_info());
  debug_print("recursive ccmin now.");
  // Maintain an abstraction of all decision levels in the conflict
  const uint32_t abstract_level = std::accumulate(uip_clause.begin() + 1, uip_clause.end(), 0u,
      [this](uint32_t acc, const Lit& l) { return acc | abst_level(l.var()); });

  size_t j = 1;
  for (size_t i = 1; i < uip_clause.size(); i++) {
    if (var(uip_clause[i]).ante.isNull()
      || !lit_redundant(uip_clause[i], abstract_level)
    ) {
      debug_print("ccmin -- keeping lit: " << uip_clause[i]);
      uip_clause[j++] = uip_clause[i];
    } else {
      debug_print("ccmin -- NOT keeping lit: " << uip_clause[i]);
    }
  }
  uip_clause.resize(j);
}

void Counter::minimize_uip_cl() {
  stats.uip_cls++;
  stats.orig_uip_lits += uip_clause.size();
  shrink_uip_clause();
  recursive_cc_min();
  for(const auto& c: to_clear) seen[c] = 0;
  to_clear.clear();

  CHECK_IMPLIED_DO(check_implied(uip_clause));
  tmp_cl_minim = uip_clause;

  stats.uip_lits_ccmin+=tmp_cl_minim.size();
  // A || (!A && C) simplifies to A || C
  if (stats.rem_lits_tried <= (200ULL*1000ULL) ||
      ((double)stats.rem_lits_with_bins/(double)stats.rem_lits_tried > 3))
    minimize_uip_cl_with_bins(tmp_cl_minim);
  stats.final_cl_sz+=tmp_cl_minim.size();
  uip_clause = tmp_cl_minim;
  CHECK_IMPLIED_DO(check_implied(uip_clause));
}

void Counter::vivify_cls(vector<ClauseOfs>& cls) {
  stats.vivif_tried++;
  uint32_t j = 0;
  for(uint32_t i = 0; i < cls.size(); i++) {
    bool rem = false;
    auto& off = cls[i];
    if (v_tout > 0) {
      Clause const& cl = *alloc->ptr(off);
      if (cl.vivified == 0 &&
          (!cl.red || cl.lbd <= lbd_cutoff || (cl.used && cl.total_used > conf.tot_used_cutoff_vivif)))
        rem = vivify_cl(off);
    }
    if (!rem) cls[j++] = off;
  }

  cls.resize(j);
  // We didn't timeout, reset vivified flag.
  if (v_tout > 0) for(const auto& off: cls) alloc->ptr(off)->vivified = 0;
}

void Counter::vivif_setup() {
  // Set up internals
  v_lev = 0;
  v_levs.clear();
  v_levs.resize(nVars()+1, -1);
  v_values.clear();
  v_values.resize(nVars()+1, X_TRI);
  v_reasons.assign(nVars()+1, Antecedent());
  v_reason_red.assign(nVars()+1, 0);
  v_l0_red.assign(nVars()+1, 0);
  v_seen.assign(nVars()+1, 0);
  v_qhead = 0;

  // Set up units
  v_trail.clear();
  for(const auto& l: unit_cls) seen[l.raw()] = 1;
  for(const auto& l: trail) if (var(l).decision_level == 0) v_enqueue(l, Antecedent(), !seen[l.raw()]);
  for(const auto& l: unit_cls) if (v_val(l) == X_TRI) v_enqueue(l);
  for(const auto& l: unit_cls) seen[l.raw()] = 0;
  bool const ret = v_propagate();
  assert(ret);
}

bool Counter::vivify_all(bool force, bool only_irred) {
  VERY_SLOW_DEBUG_DO(check_trail(true, true));
  if (!force && last_confl_vivif + conf.vivif_every > stats.conflicts) return false;
#ifdef CHECK_VIVIF
  check_vivif_state("before");
  VivifSnap const vsnap = vivif_snap();
#endif

  CHECK_PROPAGATED_DO(check_all_propagated_conflicted());
  double const my_time = cpu_time();
  uint64_t const last_vivif_lit_rem = stats.vivif_lit_rem;
  uint64_t const last_vivif_cl_minim = stats.vivif_cl_minim;
  auto last_vivif_cl_tried = stats.vivif_tried_cl;

  // Sanity check here.
  last_confl_vivif = stats.conflicts;

  // Backup 1st&2nd watch + block lit
  off_to_lit12.clear();
  auto save_cls = [&](const vector<ClauseOfs>& cls) {
    for(const auto& off: cls) {
      const Clause& cl = *alloc->ptr(off);
      off_to_lit12[off] = SavedCl(cl[0], cl[1], currently_propagating_cl(cl));
    }
  };
  save_cls(long_irred_cls);
  save_cls(long_red_cls);
  all_lits(i) {
    Lit const lit(i/2, i%2);
    for(const auto& ws: watches[lit].watch_list_) {
      auto it = off_to_lit12.find(ws.ofs);
      assert(it != off_to_lit12.end());
      if (lit == it->second.first) it->second.blk1 = ws.blckLit;
      else if (lit == it->second.second) it->second.blk2 = ws.blckLit;
      else assert(false);
    }
  }

  vivif_setup();
  verb_print(2, "[vivif] setup. T: " << setprecision(2) << (cpu_time()-my_time));

  // Vivify clauses. Budgets are in "operations" (decremented per propagation step).
  constexpr int64_t vivif_irred_budget_base = 2LL * 1000LL * 1000LL;
  constexpr int64_t vivif_irred_budget_force_mult = 50;
  constexpr int64_t vivif_red_budget_base  = 20LL * 1000LL * 1000LL;
  v_tout = conf.vivif_mult * vivif_irred_budget_base;
  if (force) v_tout *= vivif_irred_budget_force_mult;
  vivify_cls(long_irred_cls);
  bool const tout_irred = (v_tout <= 0);
  if (!v_promoted.empty()) {
    long_irred_cls.insert(long_irred_cls.end(), v_promoted.begin(), v_promoted.end());
    std::erase_if(long_red_cls, [this](ClauseOfs o) { return !alloc->ptr(o)->red; });
    v_promoted.clear();
  }
  verb_print(2, "[vivif] irred vivif remain: " << v_tout/1000 << "K T: " << (cpu_time()-my_time));

  bool tout_red = false;
  if (!only_irred) {
    v_tout = conf.vivif_mult * vivif_red_budget_base;
    vivify_cls(long_red_cls);
    verb_print(2, "[vivif] red vivif remain: " << v_tout/1000 << "K T: " << (cpu_time()-my_time));
    tout_red = (v_tout <= 0);
  }

  // Restore
  for(auto& ws: watches) ws.watch_list_.clear();
  if (!decisions.empty()) {
    for(const auto& off: long_irred_cls) v_cl_repair(off);
    for(const auto& off: long_red_cls) v_cl_repair(off);
  } else {
    // Move all 0-level stuff to unit_cls
    for(const auto& l: v_trail) {
      if (val(l) == X_TRI) {
        assert(!exists_unit_cl_of(l));
        unit_cls.push_back(l);
        set_lit(l, 0);
      }
      assert(val(l) != F_TRI); // it would be UNSAT
    }
    v_cl_toplevel_repair(long_irred_cls);
    v_cl_toplevel_repair(long_red_cls);
    bool const ret2 = propagate();
    assert(ret2);
  }
  off_to_lit12.clear();
  verb_print(2, "[vivif] finished."
      << " cl tried: " << (stats.vivif_tried_cl - last_vivif_cl_tried)
      << " cl minim: " << (stats.vivif_cl_minim - last_vivif_cl_minim)
      << " lit rem: " << (stats.vivif_lit_rem - last_vivif_lit_rem)
      << " force: " << (int)force
      << " tout-irred: " << (int)tout_irred
      << " tout-red: " << (int)tout_red
      << " T: " << (cpu_time()-my_time));
  CHECK_PROPAGATED_DO(check_all_propagated_conflicted());
  VERY_SLOW_DEBUG_DO(check_trail(true, true));
  CHECK_VIVIF_DO(check_vivif_state("after"); check_vivif_vs_snap(vsnap));
  return (stats.vivif_cl_minim > last_vivif_cl_minim);
}

template<class T2>
bool Counter::v_satisfied(const T2& lits) {
  return std::any_of(lits.begin(), lits.end(), [this](const Lit& l){ return v_val(l) == T_TRI; });
}

template<class T2>
bool Counter::v_unsat(const T2& lits) {
  return std::all_of(lits.begin(), lits.end(), [this](const Lit& l){ return v_val(l) == F_TRI; });
}

void Counter::v_shrink(Clause& cl) const {
  auto* end = std::remove_if(cl.begin(), cl.end(), [this](Lit l) { return v_val(l) == F_TRI; });
  cl.resize(end - cl.begin());
}

void Counter::v_cl_toplevel_repair(vector<ClauseOfs>& offs) {
  uint32_t j = 0;
  for(uint32_t i = 0; i < offs.size(); i++) {
    Clause* cl = alloc->ptr(offs[i]);
    assert(!v_unsat(*cl));
    if (v_satisfied(*cl)) {alloc->clause_free(cl);continue;}
    v_shrink(*cl);
    assert(cl->size() >= 2);
    if (cl->size() == 2) {
      add_bin_cl((*cl)[0], (*cl)[1], cl->red);
      alloc->clause_free(cl);
      continue;
    }
    attach_cl(offs[i], (*cl));
    offs[j++] = offs[i];
  }
  offs.resize(j);
}

void Counter::v_cl_repair(ClauseOfs off) {
  Clause& cl = *alloc->ptr(off);
  auto& offs = off_to_lit12[off];

  if (offs.currently_propagating) {
    // Move 1st & 2nd literal to position
    auto swap_to = [&](size_t pos, const Lit& lit) {
      auto* at = std::find(cl.begin(), cl.end(), lit);
      assert(at != cl.end());
      std::swap(cl[pos], *at);
    };
    swap_to(0, offs.first);
    swap_to(1, offs.second);

    watches[cl[0]].add_cl(off, offs.blk1);
    watches[cl[1]].add_cl(off, offs.blk2);
    return;
  }

  std::sort(cl.begin(), cl.end(),
    [=, this](const Lit& a, const Lit& b) {
      // undef must be at the beginning.
      if (val(a) == X_TRI && val(b) != X_TRI) return true;
      if (val(b) == X_TRI && val(a) != X_TRI) return false;
      if (var(a).decision_level == 0) return false;
      if (var(b).decision_level == 0) return true;

      // Largest sublevel first
      return var(a).sublevel > var(b).sublevel;
    });

  auto* t_it = std::find_if(cl.begin() + 2, cl.end(), [this](Lit l){ return val(l) == T_TRI; });

  debug_print("Vivified cl off: " << off);
  VERBOSE_DEBUG_DO(print_cl(cl));
  Lit const blk = (t_it == cl.end()) ? cl[cl.sz/2] : *t_it;
  watches[cl[0]].add_cl(off, blk);
  watches[cl[1]].add_cl(off, blk);
}

// We could have removed a TRUE. This may be an issue.
void Counter::v_fix_watch(Clause& cl, uint32_t i) {
  if (val(cl[i]) == X_TRI || val(cl[i]) == T_TRI) return;
  auto off = alloc->get_offset(&cl);
  watches[cl[i]].del_c(off);
  auto* it2 = std::find_if(cl.begin() + 2, cl.end(),
      [this](Lit l){ return val(l) == X_TRI || val(l) == T_TRI; });
  assert(it2 != cl.end());
  std::swap(cl[i], *it2);
  watches[cl[i]].add_cl(off, cl[cl.sz/2]);
}

void Counter::v_new_lev() {
  assert(v_lev == 0);
  v_lev++;
  v_backtrack_to = v_trail.size();
}

void Counter::v_unset_lit(const Lit l) {
  debug_print("v_unset_lit: " << l);
  assert(v_levs[l.var()] == 1);
  v_levs[l.var()] = -1;
  v_values[l] = X_TRI;
  v_values[l.neg()] = X_TRI;
}

void Counter::v_backtrack() {
  assert(v_lev == 1);
  std::for_each(v_trail.begin() + v_backtrack_to, v_trail.end(),
      [this](const Lit& l){ v_unset_lit(l); });
  v_trail.resize(v_backtrack_to);
  v_lev = 0;
  v_qhead = v_trail.size();
}

template<class T2>
bool Counter::v_cl_satisfied(const T2& cl) const {
  return std::any_of(cl.begin(), cl.end(), [this](const Lit& l){ return v_val(l) == T_TRI; });
}

template<class T2>
bool Counter::propagation_correctness_of_vivified(const T2& cl) const {
  uint32_t num_t = 0;
  int32_t t_lev = -1;
  int32_t maxlev_f = -1;
  // Check if it should_have_propagated_earlier
  for(const auto&l: cl) {
    if (val(l) == T_TRI) {
      num_t++;
      if (num_t >= 2) return true;
      t_lev = var(l).decision_level;
    } else if (val(l) == X_TRI) {
      return true;
    } else if (val(l) == F_TRI) {
      maxlev_f = std::max(maxlev_f, var(l).decision_level);
    }
  }

  // Should have propagated at level maxlev_f -- but it only got set TRUE at t_lev!
  if (maxlev_f < t_lev) return false;

  // Have to find a FALSE at the level the TRUE is at
  return std::any_of(cl.begin(), cl.end(), [this, t_lev](const Lit& l) {
    return val(l) == F_TRI && var(l).decision_level == t_lev;
  });
}

#ifdef CHECK_VIVIF
Counter::VivifSnap Counter::vivif_snap() const {
  VivifSnap s;
  s.trail = trail;
  for(const auto& l: trail) {
    s.levs.push_back(var(l).decision_level);
    s.antes.push_back(var(l).ante);
  }
  for(const auto& off: long_irred_cls) {
    const Clause& cl = *alloc->ptr(off);
    s.irred.emplace_back(cl.begin(), cl.end());
  }
  all_lits(i) {
    Lit const lit(i/2, i%2);
    for(const auto& b: watches[lit].binaries)
      if (b.irred() && lit < b.lit()) s.irred.push_back({lit, b.lit()});
  }
  for(const auto& l: unit_cls) s.irred.push_back({l});
  for(const auto& off: long_red_cls) {
    const Clause& cl = *alloc->ptr(off);
    s.red.emplace_back(cl.begin(), cl.end());
  }
  for(auto* v: {&s.irred, &s.red}) {
    for(auto& c: *v) std::sort(c.begin(), c.end());
    std::sort(v->begin(), v->end());
  }
  return s;
}

// Static check of the search state: lists, watches, reasons, and that the
// watches stay valid after popping any number of levels, given that a pop
// re-propagates only the kept lits from the popped decision's trail position on.
void Counter::check_vivif_state(const char* where) const {
  auto lit_to_str = [](Lit l) { std::ostringstream o; o << l; return o.str(); };
  auto fail = [&](const string& msg, const Clause* cl = nullptr) {
    cerr << "ERROR [check-vivif " << where << "] " << msg
      << " dec_level: " << dec_level() << " conflicts: " << stats.conflicts << endl;
    if (cl) for(const auto& l: *cl)
      cerr << "  lit " << l << " val: " << lit_val_str(l)
        << " lev: " << var(l).decision_level << " sublev: " << var(l).sublevel << endl;
    release_assert(false);
  };
  if (decisions.empty()) return;

  std::unordered_map<ClauseOfs, uint32_t> watched; // bit0: cl[0] watched, bit1: cl[1]
  auto chk_list = [&](const vector<ClauseOfs>& cls, bool red) {
    for(const auto& off: cls) {
      const Clause& cl = *alloc->ptr(off);
      if (cl.freed) fail("freed clause in list, off: " + std::to_string(off));
      if (cl.sz < 3) fail("short clause in long list", &cl);
      if (cl.red != red) fail("red flag mismatch", &cl);
      if (!watched.emplace(off, 0).second) fail("clause twice in lists", &cl);
      for(uint32_t i = 0; i < cl.sz; i++) {
        if (cl[i].var() == 0 || cl[i].var() > nVars()) fail("bad var in clause", &cl);
        for(uint32_t j = i+1; j < cl.sz; j++)
          if (cl[i].var() == cl[j].var()) fail("var twice in clause", &cl);
      }
    }
  };
  chk_list(long_irred_cls, false);
  chk_list(long_red_cls, true);

  all_lits(i) {
    Lit const lit(i/2, i%2);
    for(const auto& w: watches[lit].watch_list_) {
      auto it = watched.find(w.ofs);
      if (it == watched.end()) fail("watched clause not in lists, off: " + std::to_string(w.ofs));
      const Clause& cl = *alloc->ptr(w.ofs);
      uint32_t const bit = (cl[0] == lit) ? 1 : ((cl[1] == lit) ? 2 : 0);
      if (bit == 0) fail("clause watched by lit " + lit_to_str(lit) + " not at pos 0/1", &cl);
      if (it->second & bit) fail("clause watched twice by " + lit_to_str(lit), &cl);
      it->second |= bit;
      if (std::find(cl.begin(), cl.end(), w.blckLit) == cl.end())
        fail("blocker " + lit_to_str(w.blckLit) + " not in clause", &cl);
    }
  }
  for(const auto& [off, bits]: watched)
    if (bits != 3) fail("clause not watched by both cl[0] and cl[1]", alloc->ptr(off));

  std::map<std::tuple<uint32_t, uint32_t, bool>, int64_t> bin_bal;
  all_lits(i) {
    Lit const lit(i/2, i%2);
    for(const auto& b: watches[lit].binaries) {
      if (b.lit().var() == lit.var()) fail("binary on one var: " + lit_to_str(lit));
      auto const lo = std::min(lit.raw(), b.lit().raw()), hi = std::max(lit.raw(), b.lit().raw());
      bin_bal[{lo, hi, b.red()}] += (lit.raw() == lo) ? 1 : -1;
    }
  }
  for(const auto& [k, bal]: bin_bal) if (bal != 0)
    fail("binary watched asymmetrically (or red flags differ): "
        + lit_to_str(Lit::toLit(std::get<0>(k))) + " " + lit_to_str(Lit::toLit(std::get<1>(k))));

  if (qhead != trail.size()) fail("qhead not at end of trail");
  for(uint32_t pos = 0; pos < trail.size(); pos++) {
    Lit const l = trail[pos];
    const auto& vd = var(l);
    if (val(l) != T_TRI) fail("trail lit not true: " + lit_to_str(l));
    if (vd.sublevel != pos) fail("sublevel != trail pos for " + lit_to_str(l));
    if (vd.decision_level > dec_level()) fail("too high level: " + lit_to_str(l));
    if (vd.decision_level == 0) continue;
    if (vd.ante.isAClause()) {
      if (!watched.count(vd.ante.as_cl())) fail("reason clause not in lists for " + lit_to_str(l));
      const Clause& cl = *alloc->ptr(vd.ante.as_cl());
      bool found = false;
      for(const auto& l2: cl) {
        if (l2 == l) {found = true; continue;}
        if (val(l2) != F_TRI || var(l2).decision_level > vd.decision_level)
          fail("bad reason clause for " + lit_to_str(l), &cl);
      }
      if (!found) fail("reason clause lacks " + lit_to_str(l), &cl);
    } else if (vd.ante.isALit()) {
      Lit const o = vd.ante.as_lit();
      if (val(o) != F_TRI || var(o).decision_level > vd.decision_level)
        fail("bad binary reason for " + lit_to_str(l));
    }
  }

  // Full state: nothing unit, nothing conflicting.
  all_lits(i) {
    Lit const lit(i/2, i%2);
    if (val(lit) != F_TRI) continue;
    for(const auto& b: watches[lit].binaries)
      if (val(b.lit()) != T_TRI) fail("binary unit/conflict: " + lit_to_str(lit) + " " + lit_to_str(b.lit()));
  }
  auto chk_prop = [&](const vector<ClauseOfs>& cls) {
    for(const auto& off: cls) {
      const Clause& cl = *alloc->ptr(off);
      uint32_t undef = 0;
      bool sat = false;
      for(const auto& l: cl) { if (val(l) == T_TRI) sat = true; else if (val(l) == X_TRI) undef++; }
      if (!sat && undef <= 1) fail("long clause unit/conflict", &cl);
    }
  };
  chk_prop(long_irred_cls);
  chk_prop(long_red_cls);

  // After popping levels >= k, the lits before decision k's trail pos stay
  // propagated. A false watch among them needs a true lit at level < k.
  vector<uint32_t> pos_of_dec(dec_level()+2, trail.size());
  for(int32_t k = 1; k <= dec_level(); k++) {
    uint32_t const dv = decisions[k].var;
    // The flipped decision may since have been implied at a lower level.
    // Backtracking still starts the pop at its trail pos.
    if (dv == 0 || values[Lit(dv, true)] == X_TRI) fail("decision var unassigned at level " + std::to_string(k));
    pos_of_dec[k] = var_data[dv].sublevel;
  }
  for(int32_t k = 1; k <= dec_level()+1; k++) {
    uint32_t const p = pos_of_dec[k];
    for(uint32_t pos = 0; pos < p; pos++) if (var(trail[pos]).decision_level >= k)
      fail("lit before decision " + std::to_string(k) + " has level >= k: " + lit_to_str(trail[pos]));
    auto chk_cls = [&](const vector<ClauseOfs>& cls) {
      for(const auto& off: cls) {
        const Clause& cl = *alloc->ptr(off);
        bool bad_watch = false;
        for(uint32_t w = 0; w < 2; w++)
          if (val(cl[w]) == F_TRI && var(cl[w]).sublevel < p) bad_watch = true;
        if (!bad_watch) continue;
        bool sat = std::any_of(cl.begin(), cl.end(), [&](Lit l) {
            return val(l) == T_TRI && var(l).decision_level < k; });
        if (!sat) fail("propagated false watch without true lit below level "
            + std::to_string(k) + " (popping would miss a propagation)", &cl);
      }
    };
    chk_cls(long_irred_cls);
    chk_cls(long_red_cls);
  }
}

// Same trail and reasons as before, and the irred formula is equivalent.
void Counter::check_vivif_vs_snap(const VivifSnap& s) {
  auto lit_to_str = [](Lit l) { std::ostringstream o; o << l; return o.str(); };
  auto lits_to_str = [](const vector<Lit>& c) { std::ostringstream o; for(const auto& l: c) o << l << " "; return o.str(); };
  auto same_ante = [](const Antecedent& a, const Antecedent& b) {
    if (a.isNull() || b.isNull()) return a.isNull() && b.isNull();
    if (a.isAClause() != b.isAClause()) return false;
    return a.isAClause() ? a.as_cl() == b.as_cl() : a.as_lit() == b.as_lit();
  };
  auto fail = [&](const string& msg) {
    cerr << "ERROR [check-vivif snap] " << msg << endl;
    release_assert(false);
  };
  if (s.trail != trail) fail("trail changed");
  for(uint32_t i = 0; i < trail.size(); i++) {
    if (var(trail[i]).decision_level != s.levs[i]) fail("level changed: " + lit_to_str(trail[i]));
    if (!same_ante(var(trail[i]).ante, s.antes[i])) fail("reason changed: " + lit_to_str(trail[i]));
  }
  VivifSnap const now = vivif_snap();
  vector<vector<Lit>> added, removed;
  std::set_difference(now.irred.begin(), now.irred.end(), s.irred.begin(), s.irred.end(),
      std::back_inserter(added));
  std::set_difference(s.irred.begin(), s.irred.end(), now.irred.begin(), now.irred.end(),
      std::back_inserter(removed));
  for(const auto& c: added) if (!is_implied(c)) fail("new irred clause not implied: " + lits_to_str(c));
  vector<vector<Lit>> added_red;
  std::set_difference(now.red.begin(), now.red.end(), s.red.begin(), s.red.end(),
      std::back_inserter(added_red));
  for(const auto& c: added_red) if (!is_implied(c)) fail("new red clause not implied: " + lits_to_str(c));
  if (removed.empty()) return;
  CMSat::SATSolver s2;
  s2.new_vars(nVars()+1);
  vector<CMSat::Lit> tmp;
  for(const auto& c: now.irred) {
    tmp.clear();
    for(const auto& l: c) tmp.push_back(ganak_to_cms_lit(l));
    s2.add_clause(tmp);
  }
  for(const auto& c: removed) {
    tmp.clear();
    for(const auto& l: c) tmp.push_back(~ganak_to_cms_lit(l));
    if (s2.solve(&tmp) != CMSat::l_False) fail("removed irred clause not implied by the new formula: " + lits_to_str(c));
  }
}
#endif

// Returns TRUE if we can remove the clause
bool Counter::vivify_cl(const ClauseOfs off) {
  SLOW_DEBUG_DO(for(auto& l: seen) assert(l == 0));
  bool fun_ret = false;
  Clause& cl = *alloc->ptr(off);

  /* cout << "orig CL: " << endl; v_print_cl(cl); */
  auto it = off_to_lit12.find(off);
  if (it->second.currently_propagating) return false;
  v_tmp.clear();
  v_tmp2.clear();
  v_tmp2.assign(cl.begin(), cl.end());
  std::shuffle(v_tmp2.begin(), v_tmp2.end(), mtrand);

  // Swap to 1st & 2nd the two original 1st & 2nd
  auto swap_to = [&](size_t pos, const Lit& lit) {
    auto it2 = std::find(v_tmp2.begin(), v_tmp2.end(), lit);
    std::swap(*it2, v_tmp2[pos]);
  };
  swap_to(0, it->second.first);
  swap_to(1, it->second.second);
  if (v_val(v_tmp2[0]) != X_TRI || v_val(v_tmp2[1]) != X_TRI) return false;

  v_new_lev();
  cl.vivified = 1;
  stats.vivif_tried_cl++;

  debug_print("vivifying cl offs: " << off);
  VERBOSE_DEBUG_DO(print_cl(cl));

  // The clause itself is ignored, otherwise it would just propagate its own
  // last literal. If nothing conflicts, every literal ends up false, so the
  // clause itself is the conflict.
  v_ignore = off;
  v_enqueue(v_tmp2[0].neg());
  v_enqueue(v_tmp2[1].neg());
  bool ret = v_propagate();
  Lit true_lit = NOT_A_LIT;
  if (ret) {
    for(uint32_t i = 2; i < v_tmp2.size(); i++) {
      const auto& l = v_tmp2[i];
      debug_print("Vivif lit l: " << l << " val: " << val_to_str(v_val(l)));
      if (v_val(l) == T_TRI) {true_lit = l; break;}
      if (v_val(l) == F_TRI) continue;
      v_enqueue(l.neg());
      ret = v_propagate();
      if (!ret) {
        debug_print("vivif ret FALSE, exiting");
        break;
      }
    }
    if (ret && true_lit == NOT_A_LIT) {
      v_confl = Antecedent(off);
      v_confl_lit = NOT_A_LIT;
      v_confl_red = cl.red;
    }
  }
  for(const auto& l: v_tmp2) seen[l.raw()] = 1;
  // The earliest true lit depends on the fewest decisions
  if (true_lit != NOT_A_LIT && v_levs[true_lit.var()] == 1) {
    for(uint32_t i = v_backtrack_to; i < v_trail.size(); i++)
      if (seen[v_trail[i].raw()]) {true_lit = v_trail[i]; break;}
  }
  v_analyze_into_tmp(true_lit);
  for(const auto& l: v_tmp2) seen[l.raw()] = 0;
  if (v_sub.found && (cl.red || !v_sub.l0_red)) {
    v_ignore = std::numeric_limits<ClauseOfs>::max();
    v_backtrack();
    v_del_subsumed(off);
    return true;
  }
  v_ignore = std::numeric_limits<ClauseOfs>::max();
  // A unit can't be added mid-search; keep it 2-long.
  if (v_tmp.size() == 1) stats.vivif_unit_dropped++;
  for(uint32_t i = 0; i < 2 && v_tmp.size() < 2; i++)
    if (std::find(v_tmp.begin(), v_tmp.end(), v_tmp2[i]) == v_tmp.end()) v_tmp.push_back(v_tmp2[i]);
  v_backtrack();
  VERBOSE_DEBUG_DO(cout << "new vivified CL offs: " << off << endl; print_cl(v_tmp));
  uip_clause.clear();
  CHECK_IMPLIED_DO(check_implied(v_tmp));
  for(const auto&l: v_tmp) seen[l.raw()] = 1;

  uint32_t removable = 0;
  for(const auto& l: v_tmp2) {
    if (seen[l.raw()] == 0) {
      removable++;
    } else {
      to_clear.push_back(l.raw());
    }
  }

  if (removable != 0 &&
      // TODO once chronological backtracking works, we can have level-0 stuff. Not now.
      //      so we must skip this
      !propagating_cl(v_tmp) && !conflicting_cl(v_tmp) &&
      propagation_correctness_of_vivified(v_tmp)) {
    watches[cl[0]].del_c(off);
    watches[cl[1]].del_c(off);
    VERBOSE_DEBUG_DO(cout << "orig CL: " << endl; v_print_cl(cl));
    stats.vivif_cl_minim++;
    stats.vivif_lit_rem += removable;
    std::copy(v_tmp.begin(), v_tmp.end(), cl.begin());
    cl.resize(v_tmp.size());
    assert(cl.sz >= 2);
    VERBOSE_DEBUG_DO(cout << "vivified CL: " << endl; v_print_cl(cl));

    std::sort(cl.begin(), cl.end(), [=, this](const Lit l1, const Lit l2) {
        return v_val(l1) != v_val(l2) && v_val(l1) == X_TRI;
      });
    if (cl.sz == 2) {
      // Not propagating
      assert(!(val(cl[0]) == X_TRI && val(cl[1])==F_TRI));
      assert(!(val(cl[1]) == X_TRI && val(cl[0])==F_TRI));
      // Not conflicting
      assert(!(val(cl[0]) == F_TRI && val(cl[1])==F_TRI));

      add_bin_cl(cl[0], cl[1], cl.red);
      if (v_val(cl[0]) == X_TRI && v_val(cl[1]) == F_TRI) {
        // cannot propagate!
        assert(false);
      }
      // Reasons are never vivified (they are currently_propagating).
      SLOW_DEBUG_DO(for(const auto& l: trail)
          assert(!(var(l).ante.isAClause() && var(l).ante.as_cl() == off)));
      alloc->clause_free(off);
      fun_ret = true;
    } else {
      watches[cl[0]].add_cl(off, cl[cl.sz/2]);
      watches[cl[1]].add_cl(off, cl[cl.sz/2]);
      if (!v_cl_satisfied(cl) && v_val(cl[0]) == X_TRI && v_val(cl[1]) != X_TRI) {
        //cannot propagate!
        assert(v_val(cl[1]) == F_TRI);
        assert(false);
      }
      cl.update_lbd(cl.sz); // we may be smaller than LBD
    }
    ret = v_propagate();
    assert(ret);
  } else {
    if (removable != 0) stats.vivif_cl_rejected++;
    VERBOSE_DEBUG_DO(cout << "Can't vivify." << endl);
  }

  for(const auto& l: to_clear) seen[l] = 0;
  to_clear.clear();
  return fun_ret;
}

// Fills v_tmp with the clause lits whose (negated) decisions the conflict, or
// the implication of true_lit, depends on. The candidate's lits must be marked
// in seen; sets v_sub.
void Counter::v_analyze_into_tmp(const Lit true_lit) {
  v_tmp.clear();
  v_sub = VSub();
  bool in_cand = true;
  bool l0_red = false;
  auto visit = [&](const Lit l, bool mark) {
    if (v_levs[l.var()] == 0) {
      // Reason and conflict lits at level 0 are false
      assert(v_val(l) == F_TRI);
      l0_red |= v_l0_red[l.var()];
      return;
    }
    if (!seen[l.raw()]) in_cand = false;
    if (mark) v_seen[l.var()] = 1;
  };
  auto done_cl = [&](bool red, bool bin, ClauseOfs off, Lit a, Lit b) {
    if (!v_sub.found && in_cand && conf.vivif_subs) {
      v_sub.found = true;
      v_sub.bin = bin;
      v_sub.red = red;
      v_sub.l0_red = l0_red;
      v_sub.off = off;
      v_sub.a = a;
      v_sub.b = b;
    }
    in_cand = true;
    l0_red = false;
  };

  if (true_lit != NOT_A_LIT) {
    v_tmp.push_back(true_lit);
    if (v_levs[true_lit.var()] == 1) v_seen[true_lit.var()] = 1;
  } else if (v_confl.isAClause()) {
    if (v_confl.as_cl() == v_ignore) {
      for(const auto& l: *alloc->ptr(v_confl.as_cl()))
        if (v_levs[l.var()] == 1) v_seen[l.var()] = 1;
    } else {
      for(const auto& l: *alloc->ptr(v_confl.as_cl())) visit(l, true);
      done_cl(v_confl_red, false, v_confl.as_cl(), NOT_A_LIT, NOT_A_LIT);
    }
  } else {
    visit(v_confl.as_lit(), true);
    visit(v_confl_lit, true);
    done_cl(v_confl_red, true, 0, v_confl.as_lit(), v_confl_lit);
  }
  for(uint32_t i = v_trail.size(); i-- > v_backtrack_to;) {
    const Lit t = v_trail[i];
    if (!v_seen[t.var()]) continue;
    v_seen[t.var()] = 0;
    const Antecedent& r = v_reasons[t.var()];
    if (r.isNull()) {v_tmp.push_back(t.neg()); continue;}
    visit(t, false);
    if (r.isALit()) {
      visit(r.as_lit(), true);
      done_cl(v_reason_red[t.var()], true, 0, t, r.as_lit());
    } else {
      for(const auto& l: *alloc->ptr(r.as_cl())) if (l != t) visit(l, true);
      done_cl(v_reason_red[t.var()], false, r.as_cl(), NOT_A_LIT, NOT_A_LIT);
    }
  }
}

// The candidate at off is subsumed by v_sub: delete it, and make v_sub irred if
// the candidate was.
void Counter::v_del_subsumed(const ClauseOfs off) {
  Clause& cl = *alloc->ptr(off);
  if (cl.red) stats.vivif_subs_red++;
  else stats.vivif_subs_irred++;
  if (v_sub.bin) {
    if (!cl.red && v_sub.red) {
      stats.vivif_subs_promoted++;
      auto promote = [&](Lit x, Lit y) {
        auto& bins = watches[x].binaries;
        auto* it = std::find_if(bins.begin(), bins.end(),
            [y](const BinCl& b) { return b.lit() == y && b.red(); });
        assert(it != bins.end());
        *it = BinCl(y, false);
      };
      promote(v_sub.a, v_sub.b);
      promote(v_sub.b, v_sub.a);
    }
  } else {
    Clause& d = *alloc->ptr(v_sub.off);
    if (d.red) {
      if (!cl.red) {
        stats.vivif_subs_promoted++;
        d.red = false;
        v_promoted.push_back(v_sub.off);
      } else {
        d.update_lbd(cl.lbd);
        d.used |= cl.used;
        d.total_used += cl.total_used;
      }
    }
  }
  watches[cl[0]].del_c(off);
  watches[cl[1]].del_c(off);
  SLOW_DEBUG_DO(for(const auto& l: trail)
      assert(!(var(l).ante.isAClause() && var(l).ante.as_cl() == off)));
  alloc->clause_free(off);
}

void Counter::v_enqueue(const Lit l, Antecedent ante, bool red) {
  debug_print("v-enq: " << l << " lev: " << v_lev);
  assert(v_val(l) == X_TRI);
  v_levs[l.var()] = v_lev;
  v_reasons[l.var()] = ante;
  v_reason_red[l.var()] = red;
  if (v_lev == 0) {
    if (ante.isALit()) red |= v_l0_red[ante.as_lit().var()];
    else if (ante.isAClause()) for(const auto& l2: *alloc->ptr(ante.as_cl())) if (l2 != l) red |= v_l0_red[l2.var()];
    v_l0_red[l.var()] = red;
  }
  v_trail.push_back(l);
  v_values[l] = T_TRI;
  v_values[l.neg()] = F_TRI;
}

bool Counter::v_propagate() {
  bool ret = true;
  for (; v_qhead < v_trail.size(); v_qhead++) {
    const Lit plit = v_trail[v_qhead].neg();

    //Propagate bin clauses
    const auto& wsbin = watches[plit].binaries;
    v_tout-=wsbin.size()/2;
    for (const auto& bincl : wsbin) {
      const auto& l = bincl.lit();
      if (v_val(l) == F_TRI) {
        debug_print("v Conflict from bin.");
        v_confl = Antecedent(l);
        v_confl_lit = plit;
        v_confl_red = bincl.red();
        return false;
      }
      if (v_val(l) == X_TRI) {
        v_enqueue(l, Antecedent(plit), bincl.red());
        debug_print("v Bin prop: " << l);
      }
    }

    //Propagate long clauses
    auto& ws = watches[plit].watch_list_;
    v_tout-=ws.size()/2;

#ifdef VERBOSE_DEBUG
    cout << "v prop-> will go through norm cl:" << endl;
    for(const auto& w: ws) {
      cout << "norm cl offsets: " << w.ofs << " cl: ";
      const auto ofs = w.ofs;
      Clause& c = *alloc->ptr(ofs);
      cout << c << endl;
    }
    cout << "--> will do it now... " << endl;
#endif

    auto* it2 = ws.begin();
    auto* it = ws.begin();
    for (; it != ws.end(); it++) {
      if (v_val(it->blckLit) == T_TRI) { *it2++ = *it; continue; }

      const auto ofs = it->ofs;
      if (ofs == v_ignore) { *it2++ = *it; continue; }
      Clause& c = *alloc->ptr(ofs);
      if (c[0] == plit) { std::swap(c[0], c[1]); }
      v_tout--;

#ifdef VERBOSE_DEBUG
      cout << "v Prop Norm cl: " << ofs << endl;
      for(const auto&l: c) {
        cout << "lit " << setw(6) << l
          << " lev: " << setw(4) << var(l).decision_level
          << " ante: " << setw(5) << std::left << var(l).ante
          << " val: " << lit_val_str(l) << endl;
      }
#endif

      assert(c[1] == plit);
      if (v_val(c[0]) == T_TRI) {
        *it2++ = ClOffsBlckL(ofs, c[0]);
        continue;
      }

      uint32_t i = 2;
      for(; i < c.sz; i++) if (v_val(c[i]) != F_TRI) break;
      // either we found a free or satisfied lit
      if (i != c.sz) {
        c[1] = c[i];
        c[i] = plit;
        debug_print("v New watch for cl: " << c[1]);
        watches[c[1]].add_cl(ofs, c[0]);
      } else {
        *it2++ = *it;
        if (v_val(c[0]) == F_TRI) {
          debug_print("v Conflicting state from norm cl offs: " << ofs);
          v_confl = Antecedent(ofs);
          v_confl_lit = NOT_A_LIT;
          v_confl_red = c.red;
          ret = false;
          it++;
          break;
        }
        assert(v_val(c[0]) == X_TRI);
        debug_print("v prop long");
        v_enqueue(c[0], Antecedent(ofs), c.red);
      }
    }
    while(it != ws.end()) *it2++ = *it++;
    ws.resize(it2-ws.begin());
    if (!ret) break;
  }
  debug_print("v After propagate, v_qhead is: " << v_qhead << " returning: " << ret);
  return ret;
}

void Counter::fill_cl(const Antecedent& ante, Lit*& c, uint32_t& size, Lit p) const {
  if (ante.isAClause()) {
    Clause* cl = alloc->ptr(ante.as_cl());
    c = cl->data();
    size = cl->sz;
  } else if (ante.isALit()) {
    //Binary
    tmp_lit.resize(2);
    c = tmp_lit.data();
    c[0] = (p == NOT_A_LIT) ? confl_lit : p;
    c[1] = ante.as_lit();
    size = 2;
  } else {assert(false && "Should never be a decision");}
}

typename Counter::ConflictData Counter::find_conflict_level(Lit p) {
  ConflictData data;
  Lit* c;
  uint32_t size;
  fill_cl(confl, c, size, p);
  VERBOSE_DEBUG_DO(cout << "CL in find_conflict_level " << confl << " : " << endl;print_cl(c, size));
  data.nHighestLevel = var(c[0]).decision_level;
  if (data.nHighestLevel == dec_level() && var(c[1]).decision_level == dec_level())
    return data;

  int highest_id = 0;
  data.bOnlyOneLitFromHighest = true;
  // find the largest decision level in the clause
  for (uint32_t i = 1; i < size; ++i) {
    int32_t const lev = var(c[i]).decision_level;
    if (lev > data.nHighestLevel) {
      highest_id = i;
      data.nHighestLevel = lev;
      data.bOnlyOneLitFromHighest = true;
    } else if (lev == data.nHighestLevel && data.bOnlyOneLitFromHighest) {
      data.bOnlyOneLitFromHighest = false;
    }
  }

  // fixing clause & watchlist
  if (highest_id != 0 && confl.isAClause()) {
    Clause& cl = *alloc->ptr(confl.as_cl());
    std::swap(cl[0], cl[highest_id]); // swap to position 1, since we'll swap 1&0 in recordLastUIPClauses
    debug_print("SWAPPED");
    VERBOSE_DEBUG_DO(print_cl(cl.data(), cl.size()));
    if (highest_id > 1 && size > 2) {
      ClauseOfs const off = confl.as_cl();
      watches[cl[highest_id]].del_c(off);
      watches[c[0]].add_cl(off, c[1]);
    }
  }
  return data;
}

// ============================================================

// ============================================================
// Block-wise secondary UIP shrinking
// Ported from CaDiCaL (Sörenson, Biere, Heule SAT'09).
//
// After 1-UIP derivation, uip_clause[1..] may contain several literals at
// the same decision level ("a block").  For each block of size >= 2 we run a
// small BFS starting from all block literals, resolving along reason clauses.
// If BFS reaches open=0 it has found a secondary UIP that dominates the
// entire block; all other block members are then redundant and replaced by
// the secondary UIP.  If BFS fails we leave the block unchanged and let the
// subsequent recursive CCMin handle it.
// ============================================================

void Counter::reset_shrinkable() {
  for (uint32_t v : shrinkable_vars) shrink_seen[v] = 0;
  shrinkable_vars.clear();
  shrink_work.clear();
}

// Try to mark false_lit as shrinkable (open) in the current block search.
//   +1  = newly marked
//    0  = already open, or harmlessly skippable
//   -1  = fail (would add a new literal at a lower level)
int Counter::shrink_literal(Lit false_lit, int32_t blevel) {
  assert(val(false_lit) == F_TRI);
  const auto& vd = var_data[false_lit.var()];

  if (vd.decision_level == 0) return 0;        // backbone: always false
  if (shrink_seen[false_lit.var()]) return 0;   // already in open set

  if (vd.decision_level < blevel) {
    // Lower-level literal: OK only if already tracked in uip_clause
    if (seen[false_lit.var()]) return 0;
    return -1;  // would add a new literal to clause — fail
  }

  // Same level: add to open set, insert into work list sorted by sublevel DESC
  shrink_seen[false_lit.var()] = 1;
  shrinkable_vars.push_back(false_lit.var());
  Lit true_lit = false_lit.neg();
  auto it = shrink_work.begin();
  while (it != shrink_work.end() &&
         var_data[it->var()].sublevel > vd.sublevel) ++it;
  shrink_work.insert(it, true_lit);
  return 1;
}

// Pop the highest-sublevel open literal from the work list.
Lit Counter::shrink_next() {
  assert(!shrink_work.empty());
  Lit t = shrink_work.front();
  shrink_work.erase(shrink_work.begin());
  return t;
}

// Resolve along the reason of true_lit (a trail literal at blevel).
// Returns number of newly opened literals; sets failed=true on hard failure.
uint32_t Counter::shrink_along_reason(Lit true_lit, int32_t blevel, bool& failed) {
  const auto& ante = var_data[true_lit.var()].ante;
  if (ante.isNull()) { failed = true; return 0; }  // decision literal

  uint32_t opened = 0;
  if (ante.isALit()) {
    // Binary reason: antecedent stores the other (false) literal
    int ret = shrink_literal(ante.as_lit(), blevel);
    if (ret < 0) { failed = true; return 0; }
    if (ret > 0) opened++;
  } else {
    Clause& cl = *alloc->ptr(ante.as_cl());
    for (uint32_t i = 0; i < cl.sz; i++) {
      if (val(cl[i]) != F_TRI) continue;  // skip the propagated (true) literal
      int ret = shrink_literal(cl[i], blevel);
      if (ret < 0) { failed = true; return 0; }
      if (ret > 0) opened++;
    }
  }
  return opened;
}

// Try to shrink the block uip_clause[bstart..bend).
// Returns number of literals removed (0 if no secondary UIP found).
uint32_t Counter::shrink_block(size_t bstart, size_t bend, int32_t blevel, Lit /*uip0*/) {
  assert(shrinkable_vars.empty() && shrink_work.empty());

  uint32_t open = 0;
  for (size_t k = bstart; k < bend; k++) {
    [[maybe_unused]] int ret = shrink_literal(uip_clause[k], blevel);
    assert(ret == 1);
    open++;
  }

  bool failed = false;
  Lit secondary_uip = NOT_A_LIT;
  while (!failed && open > 0) {
    Lit t = shrink_next();
    open--;
    if (open == 0) { secondary_uip = t; break; }
    open += shrink_along_reason(t, blevel, failed);
  }

  reset_shrinkable();

  if (failed || secondary_uip == NOT_A_LIT) return 0;

  // Replace block with secondary UIP (negated = false form for the clause)
  Lit suip_false = secondary_uip.neg();
  uip_clause[bstart] = suip_false;
  if (!seen[suip_false.var()]) {
    seen[suip_false.var()] = 1;
    to_clear.push_back(suip_false.var());
  }
  inc_act(suip_false);

  uint32_t removed = 0;
  for (size_t k = bstart + 1; k < bend; k++) {
    uip_clause[k] = NOT_A_LIT;
    removed++;
  }
  return removed;
}

// Main entry: sort uip_clause[1..] into decision-level blocks, then try to
// shrink each block with >= 2 literals down to a single secondary UIP.
void Counter::shrink_uip_clause() {
  if (!conf.do_shrink || uip_clause.size() < 3) return;
  stats.shrink_tried++;

  // Sort by (decision_level DESC, sublevel DESC): same-level lits are contiguous
  // and in reverse trail order (needed for the BFS to find the dominator).
  std::sort(uip_clause.begin() + 1, uip_clause.end(),
            [this](Lit a, Lit b) {
              const auto& va = var_data[a.var()];
              const auto& vb = var_data[b.var()];
              if (va.decision_level != vb.decision_level)
                return va.decision_level > vb.decision_level;
              return va.sublevel > vb.sublevel;
            });

  const Lit uip0 = uip_clause[0];
  uint32_t total_removed = 0;

  size_t i = 1;
  while (i < uip_clause.size()) {
    int32_t blevel = var_data[uip_clause[i].var()].decision_level;
    size_t bstart = i;
    size_t bend = i + 1;
    while (bend < uip_clause.size() &&
           var_data[uip_clause[bend].var()].decision_level == blevel) bend++;

    if (bend - bstart >= 2)
      total_removed += shrink_block(bstart, bend, blevel, uip0);
    i = bend;
  }

  if (total_removed > 0) {
    size_t k = 1;
    for (size_t m = 1; m < uip_clause.size(); m++)
      if (uip_clause[m] != NOT_A_LIT) uip_clause[k++] = uip_clause[m];
    uip_clause.resize(k);
    stats.shrink_success++;
    stats.shrink_shrunken += total_removed;
  }
}

void Counter::create_uip_cl() {
  assert(to_clear.empty());

  uip_clause.clear();
  uip_clause.emplace_back(0, false);
  Lit p = NOT_A_LIT;

  SLOW_DEBUG_DO(for(const auto& t:seen) assert(t == 0););
  VERBOSE_DEBUG_DO(print_dec_info());
  int32_t n_dec_level = std::numeric_limits<int32_t>::min();

  Lit* c;
  uint32_t size;
  VERBOSE_DEBUG_DO(cout << "Doing loop:" << endl);
  int32_t index = trail.size()-1;
  uint32_t path_c = 0;
  do {
    fill_cl(confl, c, size, p);
    if (confl.isAClause()) {
      Clause& cl = *alloc->ptr(confl.as_cl());
      if (cl.red && cl.lbd > lbd_cutoff) {
        cl.set_used();
        /* cl.update_lbd(calc_lbd(cl)); */
      }
    }
    if (p == NOT_A_LIT) {
      if (var(c[0]).decision_level < var(c[1]).decision_level) std::swap(c[0], c[1]);
      n_dec_level = var(c[0]).decision_level;
      SLOW_DEBUG_DO(check_cl_unsat(c, size));
    }
    debug_print("next cl: ");VERBOSE_DEBUG_DO(print_cl(c, size));
    debug_print("n_dec_level: " <<  n_dec_level);
    debug_print("For loop.");
    for(uint32_t j = ((p == NOT_A_LIT) ? 0 : 1); j < size ;j++) {
      Lit const q = c[j];
      if (!seen[q.var()] && var(q).decision_level > 0){
        inc_act(q);
        seen[q.var()] = 1;
        to_clear.push_back(q.var());
        debug_print(setw(5) << q
          << " lev: " << setw(3) << var(q).decision_level
          << " ante: " << setw(8) << var(q).ante
          << " val : " << setw(7) << lit_val_str(q));
        if (var(q).decision_level >= n_dec_level) {
          path_c++;
          debug_print("pathc inc.");
        } else {
          uip_clause.push_back(q);
          debug_print("added to cl.");
        }
      }
    }
    debug_print("PathC: " << path_c);

    do {
      while (!seen[trail[index--].var()]) { SLOW_DEBUG_DO(assert(index >= 0));}
      p = trail[index+1];
      assert(p != NOT_A_LIT);
#ifdef VERBOSE_DEBUG
      cout << "going back on trail: " << setw(5) << p
        << " lev: " << setw(3) << var(p).decision_level
        << " ante: " << setw(8) << var(p).ante
        << " val : " << setw(7) << lit_val_str(p)
        << endl;
#endif
    } while(var(trail[index+1]).decision_level < n_dec_level);
    debug_print("Next p: " << p);
    confl = var(p).ante;
    seen[p.var()] = 0;
    path_c--;
  } while (path_c > 0);
  assert(path_c == 0);
  uip_clause[0] = p.neg();
  VERBOSE_DEBUG_DO(cout << "UIP cl: " << endl; print_cl(uip_clause.data(), uip_clause.size()));
  CHECK_IMPLIED_DO(check_implied(uip_clause));
  minimize_uip_cl();

  if (conf.do_bump_reason) {
    for (uint32_t k = 1; k < uip_clause.size(); k++) {
      const Lit q = uip_clause[k];
      const auto& ante = var(q).ante;
      if (ante.isNull()) continue;
      if (ante.isALit()) {
        const Lit other = ante.as_lit();
        if (var(other).decision_level > 0) inc_act(other);
      } else {
        const Clause& cl = *alloc->ptr(ante.as_cl());
        for (uint32_t i = 0; i < cl.sz; i++)
          if (cl[i].var() != q.var() && var(cl[i]).decision_level > 0)
            inc_act(cl[i]);
      }
    }
  }

  SLOW_DEBUG_DO(for(const auto& s: seen) assert(s == 0));
  debug_print(__FUNCTION__ << " finished");
}

bool Counter::check_watchlists() const {
  bool ret = true;
#if 0
  // All watchlists
  cout << "All watchlists: " << endl;
  all_lits(i) {
    Lit lit = Lit(i/2, i%2);
    cout << "->Watchlist for lit " << lit << " (val: " << lit_val_str(lit) << ") " << endl;
    auto& ws = watches[lit].watch_list_;
    for(const auto& w: ws) {
      const auto ofs = w.ofs;
      cout << "--> Cl ofs " << ofs << " lits: ";
      for(Lit const* c = beginOf(ofs); *c != NOT_A_LIT; c++) {
        cout << *c << " (val: " << lit_val_str(*c) << ") ";
      }
      cout << endl;
    }
  }
#endif

  // Also check that after propagation, if the clause is not satisfied,
  // it's NOT the case that prop queue contains
  // FALSE & UNK. Must be UNK & UNK
  all_lits(i) {
    Lit const lit = Lit(i/2, i%2);
    const auto& ws = watches[lit].watch_list_;
    for(const auto& w: ws) {
      const auto ofs = w.ofs;
      const auto& checked_cl = *alloc->ptr(ofs);
      bool const sat = std::any_of(checked_cl.begin(), checked_cl.end(), [this](Lit l){ return is_true(l); });
      uint32_t const num_unk = std::count_if(checked_cl.begin(), checked_cl.end(), [this](Lit l){ return is_unknown(l); });
      if (!sat && num_unk >=2 && !is_unknown(lit)) {
        cerr << "ERROR, we are watching a FALSE: " << lit << ", but there are at least 2 UNK in cl offs: " << ofs << " clause: " << endl;
      for(const auto& l: *alloc->ptr(ofs)) {
          cout << l << " (val: " << lit_val_str(l)
            << " lev: " << var(l).decision_level << ") " << endl;
        }
        ret = false;
      }
    }
  }

  // Check that all clauses are attached 2x in the watchlist
  std::unordered_map<ClauseOfs, uint32_t> off_att_num;
  all_lits(i) {
    Lit const lit = Lit(i/2, i%2);
    for(const auto& ws: watches[lit].watch_list_) {
      off_att_num[ws.ofs]++;
    }
  }
  auto check_attach = [&](ClauseOfs off) {
    if (off_att_num.find(off) == off_att_num.end()) {
      cerr << "ERROR: Not found clause in watchlist." << endl;
      print_cl(*alloc->ptr(off));
      ret = false;
    }
    if (off_att_num[off] !=2 ) {
      cerr << "ERROR: Clause not attached 2 times. It's attached: " << off_att_num[off] << " times" << endl;
      print_cl(*alloc->ptr(off));
      ret = false;
    }
    off_att_num.erase(off);
  };
  for(const auto& off: long_irred_cls) check_attach(off);
  for(const auto& off: long_red_cls) check_attach(off);
  if (!off_att_num.empty()) {
    cerr << "ERROR: The following clauses are attached but are NOT in longRed/longIrred clauses" << endl;
    for(const auto& p: off_att_num) {
      cout << "Offset: " << p.first << endl;
      print_cl(*alloc->ptr(p.first));
    }
  }
  return ret;
}

// BEWARE! It sorts clauses, hence invalidates a lot of invariants about
// propagations
void Counter::attach_occ(vector<ClauseOfs>& cls, bool sort_and_clear) {
  for(const auto& off: cls) {
    occ_cls.push_back(off);
    Clause& cl = *alloc->ptr(off);
    if (sort_and_clear) std::sort(cl.begin(), cl.end());
    auto abs = calc_abstr(cl);
    for(const auto& l: cl) {
      SLOW_DEBUG_DO(assert(l.var() <= nVars()));
      SLOW_DEBUG_DO(assert(occ.size() > l.raw()));
      occ[l.raw()].emplace_back(off, abs);
    }
  }
  if (sort_and_clear) cls.clear();
}

void Counter::backw_subsume_cl(ClauseOfs off) {
  Clause& cl = *alloc->ptr(off);
  uint32_t const abs = calc_abstr(cl);
  auto* min_it = std::min_element(cl.begin(), cl.end(),
      [this](Lit a, Lit b){ return occ[a.raw()].size() < occ[b.raw()].size(); });

  for(const auto& check: occ[min_it->raw()]) {
    if (off == check.off) continue;
    if (!subset_abstr(abs, check.abs)) continue;
    Clause& check_cl = *alloc->ptr(check.off);
    if (check_cl.freed) continue;
    if (subset(cl, check_cl)) {
      if (cl.red && !check_cl.red) cl.red = false;
      if (cl.red && check_cl.red) {
        cl.used |= check_cl.used;
        cl.total_used += check_cl.total_used;
      }
      debug_print( "Subsumed cl: " << check_cl << endl
                << "->by cl    : " << cl);
      alloc->clause_free(&check_cl);
      stats.subsumed_long_red_cls+=cl.red;
      stats.subsumed_long_irred_cls+=!cl.red;
    }
  }
}

void Counter::backw_subsume_cl_with_bin(BinClSub& cl) {
  uint32_t const abs = calc_abstr(cl);
  auto* min_it = std::min_element(cl.begin(), cl.end(),
      [this](Lit a, Lit b){ return occ[a.raw()].size() < occ[b.raw()].size(); });

  for(const auto& check: occ[min_it->raw()]) {
    if (!subset_abstr(abs, check.abs)) continue;
    Clause& check_cl = *alloc->ptr(check.off);
    if (check_cl.freed) continue;
    if (subset(cl, check_cl)) {
      if (cl.red && !check_cl.red) cl.red = false;
      debug_print( "Subsumed cl: " << check_cl << endl
                << "->by cl    : " << cl);
      alloc->clause_free(&check_cl);
      stats.subsumed_long_red_cls+=cl.red;
      stats.subsumed_long_irred_cls+=!cl.red;
    }
  }
}

void Counter::toplevel_full_probe() {
  SLOW_DEBUG_DO(for(auto& l: seen) assert(l == 0));
  assert(to_clear.empty());
  assert(bothprop_toset.empty());

  double const my_time = cpu_time();
  auto old_probe = stats.toplevel_probe_fail;
  auto old_bprop = stats.toplevel_bothprop_fail;
  stats.toplevel_probe_runs++;
  assert(dec_level() == 0);

  SLOW_DEBUG_DO(for(const auto&c: seen) assert(c == 0));
  for(uint32_t i = 1; i <= nVars(); i++) {
    Lit const l = Lit(i, 0);
    if (val(l) != X_TRI) continue;

    decisions.push_back(StackLevel(1,2,true,tstamp,fg));
    decisions.back().var = l.var();
    set_lit(l, 1);
    uint32_t trail_before = trail.size();
    bool ret = propagate();
    if (ret) {
      for(uint32_t i2 = trail_before; i2 < trail.size(); i2++) {
        Lit const l2 = trail[i2];
        seen[l2.raw()] = 1;
        to_clear.push_back(l2.raw());
      }
    }
    reactivate_comps_and_backtrack_trail();
    decisions.pop_back();
    if (!ret) {
      clear_toclear_seen();
      debug_print("Probing setting toplevel: " << l.neg());
      add_irred_cl({l.neg()});
      ret = propagate();
      assert(ret && "we are never UNSAT");
      stats.toplevel_probe_fail++;
      continue;
    }

    // Negation
    assert(dec_level() == 0);
    decisions.push_back(StackLevel(1,2,true,tstamp,fg));
    decisions.back().var = l.var();
    set_lit(l.neg(), 1);

    trail_before = trail.size();
    ret = propagate();
    if (ret) {
      for(uint32_t i2 = trail_before; i2 < trail.size(); i2++) {
        Lit const l2 = trail[i2];
        if (seen[l2.raw()] == 1) {
          bothprop_toset.push_back(l2);
          stats.toplevel_bothprop_fail++;
        }
      }
    }
    reactivate_comps_and_backtrack_trail();
    decisions.pop_back();
    if (!ret) {
      clear_toclear_seen();
      debug_print("Probing setting toplevel: " << l);
      add_irred_cl({l});
      ret = propagate();
      assert(ret && "we are never UNSAT");
      stats.toplevel_probe_fail++;
      continue;
    }

    clear_toclear_seen();
    for(const auto& x: bothprop_toset) {
      debug_print("Both prop setting toplevel: " << x);
      add_irred_cl({x});
    }
    bothprop_toset.clear();
    ret = propagate();
    assert(ret && "we are never UNSAT");
  }

  SLOW_DEBUG_DO(for(const auto&c: seen) assert(c == 0));
  verb_print(2, "[top-probe] "
      << " failed: " << (stats.toplevel_probe_fail - old_probe)
      << " bprop: " << (stats.toplevel_bothprop_fail - old_bprop)
      << " T: " << (cpu_time()-my_time));
  VERY_SLOW_DEBUG_DO(check_trail(true, true));
}

void Counter::subsume_all() {
  assert(dec_level() == 0);
  assert(occ.empty());
  assert(occ_cls.empty());

  // setup
  double const my_time = cpu_time();
  auto old_subsumed_long_irred_cls = stats.subsumed_long_irred_cls;
  auto old_subsumed_long_red_cls = stats.subsumed_long_red_cls;
  auto old_subsumed_bin_irred_cls = stats.subsumed_bin_irred_cls;
  auto old_subsumed_bin_red_cls = stats.subsumed_bin_red_cls;
  stats.subsume_runs++;
  occ.resize((nVars()+1)*2);
  attach_occ(long_irred_cls, true); // beware-- sorts the clauses, invalidates prop invariants
  attach_occ(long_red_cls, true);

  // Detach everything
  for(auto& ws: watches) ws.watch_list_.clear();

  // Binary clauses
  vector<BinClSub> bin_cls;
  all_lits(i) {
    Lit const lit = Lit(i/2, i%2);
    for(const auto& l2: watches[lit].binaries) {
      if (l2.lit() < lit) continue;
      assert(lit < l2.lit());
      bin_cls.emplace_back(lit, l2.lit(), l2.red());
    }
    watches[lit].binaries.clear();
  }
  std::sort(bin_cls.begin(), bin_cls.end());
  uint32_t j = 0;
  for(uint32_t i = 1; i < bin_cls.size(); i++) {
    if (bin_cls[i] == bin_cls[j]) {
      stats.subsumed_bin_red_cls+= bin_cls[i].red;
      stats.subsumed_bin_irred_cls+= !bin_cls[i].red;
      continue;
  }
    if (bin_cls[i].lit[0] == bin_cls[j].lit[0]
       && bin_cls[i].lit[1] == bin_cls[j].lit[1]) {
      // ordering ensures IRRED is first
      stats.subsumed_bin_red_cls+= bin_cls[i].red;
      stats.subsumed_bin_irred_cls+= !bin_cls[i].red;
      continue;
    }
    j++;
    bin_cls[j] = bin_cls[i];
  }
  j++;
  if (!bin_cls.empty()) bin_cls.resize(j);
  for(auto& b: bin_cls) backw_subsume_cl_with_bin(b);

  // Long clauses
  std::shuffle(occ_cls.begin(), occ_cls.end(), mtrand);
  for(const auto& off: occ_cls) {
    Clause const* cl = alloc->ptr(off);
    if (cl->freed) continue;
    backw_subsume_cl(off);
  }

  // Cleanup
  for(const auto& b: bin_cls) add_bin_cl(b[0], b[1], b.red);
  for(const auto& off: occ_cls) {
    Clause& cl = *alloc->ptr(off);
    if (cl.freed) continue;
    if (cl.red) long_red_cls.push_back(off);
    else long_irred_cls.push_back(off);

    std::sort(cl.begin(), cl.end(),
      [=, this](const Lit& a, const Lit& b) {
        // undef must be at the beginning.
        if (val(a) == X_TRI && val(b) != X_TRI) return true;
        if (val(b) == X_TRI && val(a) != X_TRI) return false;

        // Undef first as long as it's the same declevel
        if (var(a).decision_level == var(b).decision_level) {
          if(val(a) != val(b)) return val(a) == X_TRI;
          return false;
        }

        // Largest declevel first
        return var(a).decision_level > var(b).decision_level;
      });
    attach_cl(off, cl);
  }
  occ.clear();
  occ_cls.clear();
  verb_print(2, "[sub] "
      << " bin-irred-cls: " << stats.subsumed_bin_irred_cls - old_subsumed_bin_irred_cls
      << " bin-red-cls: " << stats.subsumed_bin_red_cls - old_subsumed_bin_red_cls
      << " long-irred-cls: " << stats.subsumed_long_irred_cls - old_subsumed_long_irred_cls
      << " long-red-cls: " << stats.subsumed_long_red_cls - old_subsumed_long_red_cls
      << " T: " << (cpu_time() - my_time));
}

void Counter::vsads_readjust() {
  if (stats.decisions % conf.vsads_readjust_every == 0)
    for(auto& a: lit_act) a *= 0.5;
}

// At this point, the problem is either SAT or UNSAT, we only care about 1 or 0,
// because ONLY non-independent variables remain, or (sat_check) the count is
// already known to be zero
bool Counter::run_sat_solver(RetState& state, const bool sat_check) {
  assert(!is_indep);
  assert(order_heap.empty());
  assert(!decisions.empty());
  assert(!sat_mode());
  stats.sat_called++;
  auto conflicts_before = stats.conflicts;

  debug_print("before SAT mode. cnt dec: " << *decisions.top().total_model_count()
      << " left: " << *decisions.top().left_model_count()
      << " right: " << *decisions.top().right_model_count());
  debug_print("Entering SAT mode. Declev: " << dec_level() << " trail follows.");
  VERBOSE_DEBUG_DO(print_trail());
  bool sat = false;
  decisions.push_back(StackLevel(decisions.top().curr_remain_comp(),
        comp_manager->comp_stack_size(), true, tstamp, fg));
  sat_start_dec_level = dec_level();

  if (conf.do_sat_vsids) {
    // Fill up order heap
    all_vars_in_comp(comp_manager->get_super_comp(decisions.top()), it) {
      debug_print("checking var to put in order_heap: " << *it << " val: "
        << val_to_str(val(*it)));
      if (val(*it) != X_TRI) continue;
      if (*it < opt_indep_support_end && !sat_check)
        assert(*it >= indep_support_end && "only optional indep or non-indep remains");
      order_heap.insert(*it);
    }
    debug_print("Order heap size: " << order_heap.size());
  }
  decisions.top().var = 0;
  auto old_sublev = trail.size();

  // the SAT loop
  auto orig_confl = stats.conflicts;
  uint64_t last_restart = 0;
  uint32_t num_rst = 0;
  while(true) {
    uint32_t d;
    if (conf.do_sat_vsids) {
      do {
        if (order_heap.empty()) {d = 0; break;}
        d = order_heap.removeMin();
      } while (val(d) != X_TRI);
    } else d = find_best_branch(false, true);
    if (d == 0) {
      debug_print("SAT mode found a solution. dec lev: " << dec_level());
      SLOW_DEBUG_DO(check_sat_solution());
      sat = true;
      break;
    }
    stats.decisions++;
    vsads_readjust();
    assert(val(d) == X_TRI);
    Lit l;
    if (conf.do_sat_polar_cache) l = Lit(d, var(d).last_polarity);
    else l = Lit(d, get_polarity(d));
    if (decisions.top().var != 0) decisions.push_back(StackLevel(1,2,is_indep,tstamp,fg));
    decisions.back().var = l.var();
    set_lit(l, dec_level());

    while (!propagate()) {
      start1:
      if (chrono_check()) continue;  // will DEFINITELY conflict if TRUE
      state = resolve_conflict();
      if (state == GO_AGAIN) goto start1;
      if (state == BACKTRACK) break;
    }
    if (state == BACKTRACK) goto end;
    state = RESOLVED;
    if (dec_level() < sat_start_dec_level) { goto end; }
    const auto sat_confl = stats.conflicts -orig_confl;
    if (conf.do_sat_restart && sat_confl-last_restart >= luby(2, num_rst)*conf.sat_restart_mult) {
      debug_print("SAT restarting!");
      last_restart = sat_confl;
      go_back_to(sat_start_dec_level);
      decisions.top().reset();
      if (!propagate()) goto start1;
      stats.sat_rst++;
      num_rst++;
      continue;
    }
  }

  if (sat_check) {
    // Only the model's existence mattered. Undo our level while still in SAT
    // mode, so unset_lit() does no weight bookkeeping
    state = RESOLVED;
    go_back_to(sat_start_dec_level);
    decisions.top().var = 0;
    var(0).sublevel = old_sublev;
    reactivate_comps_and_backtrack_trail(false);
    decisions.pop_back();
    decisions.top().next_unproc_comp();
    bool const ret = propagate();
    assert(ret);
    goto end;
  }

  {
    state = RESOLVED;
    auto cnt = fg->one();
    if (weighted()) {
      all_vars_in_comp(comp_manager->get_super_comp(decisions.at(sat_start_dec_level)), it) {
        uint32_t const v = *it;
        if (v >= opt_indep_support_end) continue;
        sat_solution[v] = val(v);
      }
    }
    compiler->sat_witness_capture(sat_start_dec_level);
    go_back_to(sat_start_dec_level);
    bool const ret = propagate();
    assert(ret);
    assert(dec_level() == sat_start_dec_level);

    //  We need to multiply here, because some things may get re-propagated, and that will
    //  be unset, which would affect the weight calculated. Yes, chrono-bt is hard.
    if (weighted()) {
      all_vars_in_comp(comp_manager->get_super_comp(decisions.at(sat_start_dec_level)), it) {
        uint32_t const v = *it;
        if (v >= opt_indep_support_end) continue;
        debug_print(COLYEL "SAT solver -- mult var: " << setw(4) << v << " val: " << setw(3) << sat_solution[v]
          << " weight: " << setw(9) << *get_weight(Lit(v, sat_solution[v] == T_TRI)) << COLDEF
          << " dec_lev: " << setw(5) << var(v).decision_level << " sat_start_dec_level: " << sat_start_dec_level);
        if (var(v).decision_level != INVALID_DL && var(v).decision_level <= sat_start_dec_level) continue;
        *cnt *= *get_weight(Lit(v, sat_solution[v] == T_TRI));
      }
      debug_print(COLYEL "SAT cnt will be: " << *cnt);
    }
    decisions.top().var = 0;
    var(0).sublevel = old_sublev; // hack not to re-propagate everything.
    decisions.top().reset();
    decisions.top().change_to_right_branch();
    decisions.top().include_solution(cnt);
    if (!weighted()) assert(decisions.top().total_model_count()->is_one());
    compiler->sat_witness_apply();
  }

end:
  assert(state != GO_AGAIN);
  order_heap.clear();
  sat_start_dec_level = -1;
  is_indep = true;
  debug_print("Exiting SAT mode. Declev: " << dec_level() << " sat: " << (int)sat
      << " trail below.");
  VERBOSE_DEBUG_DO(print_trail());
  if (sat) stats.sat_found_sat++;
  else stats.sat_found_unsat++;
  if (sat_check) {
    stats.zero_sat_checks++;
    stats.zero_sat_unsat += !sat;
  }
  stats.sat_conflicts += stats.conflicts-conflicts_before;

  debug_print("after SAT mode. cnt dec: " << *decisions.top().total_model_count()
      << " left: " << *decisions.top().left_model_count()
      << " right: " << *decisions.top().right_model_count());
  if (sat) {
    debug_print("after SAT mode. cnt of this comp: " << *decisions.top().total_model_count()
      << " unproc comps end: " << decisions.top().get_unproc_comps_end()
      << " remaining comps: " << decisions.top().remaining_comps_ofs()
      << " has unproc: " << decisions.top().has_unproc_comps());
      assert(is_indep);
  }
  return sat;
}

void Counter::check_sat_solution() const {
  assert(sat_mode());
  bool good = true;

  auto check = [&](const vector<ClauseOfs>& cls) {
    for(const auto& off: cls) {
      Clause const& cl = *alloc->ptr(off);
      if (clause_falsified(cl)) {
        good = false;
        cerr << "ERROR: SAT mode found a solution that falsifies a clause." << endl;
        print_cl(cl);
      }
    }
  };
  check(long_irred_cls);
  check(long_red_cls);

  assert(good);
}

const char* GANAK::get_kahypar_version_sha1() {
  return kahypar_get_version_sha1();
}

bool GANAK::buddy_enabled() {
#ifdef BUDDY_ENABLED
  return true;
#else
  return false;
#endif
}

#ifdef BUDDY_ENABLED
namespace {
int buddy_users = 0;
bool buddy_out_of_nodes = false;
DataAndStatistics* buddy_stats = nullptr;

void buddy_gbc_handler(int pre, bddGbcStat* s) {
  if (pre || !buddy_stats) return;
  buddy_stats->buddy_gc++;
  buddy_stats->buddy_gc_time = (double)s->sumtime / CLOCKS_PER_SEC;
}

void buddy_err_handler(int e) {
  if (e == BDD_NODENUM) {
    buddy_out_of_nodes = true;
    return;
  }
  cerr << "ERROR: BuDDy: " << bdd_errstring(e) << endl;
  exit(EXIT_FAILURE);
}

}
#endif

// Count the cache miss selected by the parent with a BDD instead of branching
// on it. Returns true if the component was counted.
bool Counter::try_buddy() {
  buddy_pending_bucket = -1;
  auto& parent = decisions.top();
  const auto index = parent.curr_remain_comp();
  const Comp& comp = *comp_manager->at(index);
  const uint32_t n = comp.nVars();
  if (n <= 3 || n >= 62 || comp.num_long_cls() > conf.buddy_max_cls) return false;
  if (compiler->active()) return false;
  // no var to count: the SAT oracle path handles it
  if (comp.vars_begin()[0] >= indep_support_end) return false;
#ifdef BUDDY_ENABLED
  if (buddy_field_path < 0)
    buddy_field_path = weighted() || !dynamic_cast<const ArjunNS::FMpz*>(two.get());
  if (conf.buddy_global && bdd_varnum() < (int)nVars()+1) {
    // the var nodes are permanent: keep the budget for the BDDs themselves
    bdd_setmaxnodenum(std::max(conf.buddy_max_nodes, 1000) + 2*((int)nVars()+1) + 2);
    bdd_setvarnum((int)nVars()+1);
  }
  buddy_stats = &stats;
  const int b = DataAndStatistics::buddy_bucket(n);
  auto& bs = stats.buddy_b[b];
  bs.seen++;
  // after a give-up, its children usually give up too: back off per size bucket
  if (buddy_skip[b] > 0) {
    buddy_skip[b]--;
    bs.backoff_skipped++;
    stats.buddy_backoff_skipped++;
    return false;
  }
  if (conf.buddy_cost_model && !buddy_cm_pick(b)) {
    bs.cm_dpll++;
    stats.buddy_cm_dpll++;
    buddy_pending_bucket = b; // decide_lit records where this comp's branching starts
    return false;
  }

  // getrusage() per call was 8% of a BuDDy-heavy run
  const auto start = std::chrono::steady_clock::now();
  bddCacheStat cs;
  bdd_cachestats(&cs);
  const uint64_t op_miss_before = cs.opMiss;
  bddStat ks;
  bdd_stats(&ks);
  const long produced_before = ks.produced;
  const uint64_t work_before = buddy_work_now();
  const auto wv_before = stats.work_vec();
  stats.buddy_called++;
  bs.called++;
  bs.long_cls += comp.num_long_cls();
  FF count;
  bool unsat = false;
  uint32_t nodes = 0;
  uint32_t cut = 0;
  const BuddyOutcome out = buddy_count(comp, count, unsat, nodes, cut);
  bdd_stats(&ks);
  stats.work_bdd_produced += ks.produced - produced_before;
  stats.work_bdd_lits += buddy_lits.size() + n;
  bdd_cachestats(&cs);
  const uint64_t work = cs.opMiss - op_miss_before;
  stats.buddy_op_hit = cs.opHit;
  stats.buddy_op_miss = cs.opMiss;
  stats.buddy_unique_hit = cs.uniqueHit;
  stats.buddy_unique_miss = cs.uniqueMiss;
  stats.buddy_work += work;
  bs.work += work;
  bs.cut_sum += cut;
  const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  stats.buddy_time += t;
  bs.time += t;
  const uint64_t cm_cost = buddy_work_now() - work_before;
  const auto wv_after = stats.work_vec();
  for (int i = 0; i < DataAndStatistics::nwork; i++) bs.buddy_w[i] += wv_after[i] - wv_before[i];
  if (out != BuddyOutcome::cut && out != BuddyOutcome::declined) {
    const int cb = std::min<int>(cut/4, DataAndStatistics::buddy_ncuts-1);
    stats.buddy_cut_calls[cb]++;
    stats.buddy_cut_work[cb] += work;
    if (out == BuddyOutcome::gave_up) stats.buddy_cut_gave_up[cb]++;
  }
  switch (out) {
    case BuddyOutcome::counted:
      stats.buddy_time_counted += t;
      if (buddy_misses[b] > 0) buddy_misses[b]--;
      if (conf.buddy_cost_model) buddy_cm_buddy_sample(b, cm_cost, false);
      break;
    case BuddyOutcome::gave_up:
      stats.buddy_time_gave_up += t;
      stats.buddy_gave_up++;
      bs.gave_up++;
      if (conf.buddy_cost_model) buddy_cm_buddy_sample(b, cm_cost, true);
      if (conf.buddy_backoff) {
        buddy_misses[b] = std::min(12u, buddy_misses[b]+1);
        buddy_skip[b] = (1u << buddy_misses[b]) - 1;
      }
      return false;
    case BuddyOutcome::cut:
      stats.buddy_cut_skipped++;
      bs.cut_skipped++;
      return false;
    case BuddyOutcome::declined:
      stats.buddy_declined++;
      return false;
  }
  stats.buddy_counted++;
  bs.counted++;
  bs.bdd_nodes += nodes;
  stats.buddy_unsat += unsat;
  // the integer path fills buddy_int_count, which the cache copies
  const FF& cnt = buddy_field_path ? count : buddy_int_count;
  if (conf.do_use_cache) comp_manager->save_count(index, cnt);
  // weighted, a zero count need not be UNSAT: count_loop's zero-branch SAT check sorts it out
  if (!unsat) parent.include_solution(cnt);
  else parent.mark_branch_unsat();
  parent.next_unproc_comp();
  return true;
#else
  return false;
#endif
}

#ifdef BUDDY_ENABLED
// The cost model: per size bucket, the expected cost of trying BuDDy (its work,
// plus branching after a give-up) against the measured cost of branching.
// Both in the calibrated work units of buddy_work_now(), so the choice is
// deterministic. Every 32nd pick goes the other way to keep both estimates
// fresh; after a bucket's first 4096 every 256th, or rarer, to keep that
// under --buddyexplorecost per mille of the bucket's work.
static void cm_update(double& avg, const uint64_t n, const double x) {
  avg += (x - avg) / (double)std::min<uint64_t>(n, 16);
}

bool Counter::buddy_cm_pick(const int b) {
  auto& r = buddy_cm[b];
  auto& bs = stats.buddy_b[b];
  r.picks++;
  if (r.buddy_n < 8) return true;
  if (r.dpll_n < 8) return r.picks & 1;
  const double eb = bs.est_buddy + bs.est_giveup * bs.est_dpll;
  bool pick = eb < bs.est_dpll;
  uint64_t every = (r.picks < 4096) ? 32 : 256;
  // exploring the loser costs (ratio-1)/every of the bucket's work: keep that
  // under --buddyexplorecost per mille
  if (r.picks >= 4096 && conf.buddy_explore_cost) {
    const double lo = std::max(std::min(eb, bs.est_dpll), 1.0);
    const double ratio = std::max(eb, bs.est_dpll) / lo;
    every = std::max<uint64_t>(every, (uint64_t)std::min(ratio * 1000.0 / (double)conf.buddy_explore_cost, (double)(1 << 20)));
  }
  if (r.picks % every == 0) pick = !pick;
  return pick;
}

void Counter::buddy_cm_buddy_sample(const int b, const uint64_t work, const bool gave_up) {
  auto& r = buddy_cm[b];
  auto& bs = stats.buddy_b[b];
  r.buddy_n++;
  cm_update(bs.est_buddy, r.buddy_n, (double)work);
  cm_update(bs.est_giveup, r.buddy_n, gave_up ? 1.0 : 0.0);
}

void Counter::buddy_cm_dpll_sample(const StackLevel& lev) {
  const int b = lev.buddy_bucket;
  auto& r = buddy_cm[b];
  auto& bs = stats.buddy_b[b];
  const double cost = (double)(buddy_work_now() - lev.buddy_work_start);
  r.dpll_n++;
  bs.dpll_samples++;
  bs.dpll_work += cost;
  const auto& snap = buddy_snap[decisions.size()-1];
  const auto now = stats.work_vec();
  for (int i = 0; i < DataAndStatistics::nwork; i++) bs.dpll_w[i] += now[i] - snap.w[i];
  bs.dpll_time += std::chrono::duration<double>(std::chrono::steady_clock::now() - snap.t).count();
  cm_update(bs.est_dpll, r.dpll_n, cost);
}
#else
void Counter::buddy_cm_dpll_sample(const StackLevel&) {}
#endif

#ifdef BUDDY_ENABLED
// Levels for the comp's local vars 0..n-1 (the comp's order: indep vars first).
// --buddyorder 2: min-degree elimination order on the primal graph, the first
// eliminated var at the bottom. Non-indep vars are eliminated first, so they
// stay below every indep var, as the projected satcount needs.
void Counter::buddy_order(const uint32_t n, const uint32_t num_indep) {
  buddy_level.resize(n);
  if (conf.buddy_global) {
    // one level per var for the whole run, so BDDs of different comps share
    // nodes and operator cache entries
    const uint32_t* vars = comp_manager->at(decisions.top().curr_remain_comp())->vars_begin();
    if (conf.buddy_global == 2 && buddy_glevel.empty()) buddy_global_gravity();
    for (uint32_t i = 0; i < n; i++)
      buddy_level[i] = (conf.buddy_global == 2) ? buddy_glevel[vars[i]] : (int)vars[i];
    return;
  }
  if (conf.buddy_order < 2) {
    for (uint32_t i = 0; i < n; i++) buddy_level[i] = (int)i;
    return;
  }
  if (conf.buddy_order == 3) {
    buddy_order_gravity(n, num_indep, conf.buddy_gravity_iters);
    return;
  }
  if (conf.buddy_order == 4) {
    buddy_order_select(n, num_indep);
    return;
  }
  std::array<uint64_t, 64> adj{};
  for (size_t c = 0; c+1 < buddy_cl_start.size(); c++) {
    uint64_t mask = 0;
    for (uint32_t k = buddy_cl_start[c]; k < buddy_cl_start[c+1]; k++) mask |= 1ULL << buddy_lits[k].var();
    for (uint32_t k = buddy_cl_start[c]; k < buddy_cl_start[c+1]; k++) adj[buddy_lits[k].var()] |= mask;
  }
  const uint64_t all = (n == 64) ? ~0ULL : ((1ULL << n) - 1);
  const uint64_t indep_mask = (num_indep == 64) ? ~0ULL : ((1ULL << num_indep) - 1);
  uint64_t alive = all;
  for (uint32_t pos = 0; pos < n; pos++) {
    const uint64_t cands = (alive & ~indep_mask) ? (alive & ~indep_mask) : alive;
    uint32_t best = 64;
    int best_deg = INT_MAX;
    for (uint64_t m = cands; m; m &= m-1) {
      const uint32_t v = std::countr_zero(m);
      const int deg = std::popcount(adj[v] & alive);
      if (deg < best_deg) { best_deg = deg; best = v; }
    }
    const uint64_t nb = adj[best] & alive & ~(1ULL << best);
    for (uint64_t m = nb; m; m &= m-1) adj[std::countr_zero(m)] |= nb;
    alive &= ~(1ULL << best);
    buddy_level[best] = (int)(n-1-pos);
  }
}

// The gravity order over the whole formula, once: the global levels of --buddyglobal 2.
// Indep vars stay above non-indep ones, as the projected satcount needs.
void Counter::buddy_global_gravity() {
  const uint32_t nv = nVars()+1;
  vector<uint32_t> lits;
  vector<uint32_t> start{0};
  const auto& ana = comp_manager->get_ana();
  for (uint32_t id = 1; id < ana.get_max_clid(); id++) {
    for (const Lit l : ana.long_cl_lits(id)) lits.push_back(l.var());
    start.push_back(lits.size());
  }
  for (uint32_t v = 1; v < nv; v++) {
    const Lit l(v, false);
    for (const Lit lit : {l, l.neg()})
      for (const auto& w : watches[lit].binaries) {
        if (!w.irred() || w.lit() < lit) continue;
        lits.push_back(v);
        lits.push_back(w.lit().var());
        start.push_back(lits.size());
      }
  }
  const uint32_t num_cls = start.size()-1;
  vector<double> pos(nv), sum(nv);
  vector<uint32_t> nocc(nv), ord(nv-1);
  vector<int> rank(nv);
  for (uint32_t v = 0; v < nv; v++) { pos[v] = v; rank[v] = (int)v; }
  auto span = [&]() {
    uint64_t tot = 0;
    for (uint32_t c = 0; c < num_cls; c++) {
      int lo = INT_MAX, hi = 0;
      for (uint32_t k = start[c]; k < start[c+1]; k++) {
        lo = std::min(lo, rank[lits[k]]);
        hi = std::max(hi, rank[lits[k]]);
      }
      tot += hi-lo;
    }
    return tot;
  };
  buddy_glevel.assign(nv, 0);
  auto take = [&]() { for (uint32_t v = 1; v < nv; v++) buddy_glevel[v] = rank[v]-1; };
  std::iota(ord.begin(), ord.end(), 1);
  // var ids already put the indep vars first
  take();
  uint64_t best = span();
  const uint64_t span0 = best;
  uint32_t no_gain = 0;
  uint32_t iters = 0;
  for (; iters < conf.buddy_gravity_iters && no_gain < 2; iters++) {
    std::fill(sum.begin(), sum.end(), 0.0);
    std::fill(nocc.begin(), nocc.end(), 0);
    for (uint32_t c = 0; c < num_cls; c++) {
      double cog = 0;
      for (uint32_t k = start[c]; k < start[c+1]; k++) cog += pos[lits[k]];
      cog /= (start[c+1]-start[c]);
      for (uint32_t k = start[c]; k < start[c+1]; k++) { sum[lits[k]] += cog; nocc[lits[k]]++; }
    }
    for (uint32_t v = 1; v < nv; v++) if (nocc[v]) pos[v] = sum[v]/nocc[v];
    std::stable_sort(ord.begin(), ord.end(), [&](uint32_t a, uint32_t b) {
      const bool pa = a >= opt_indep_support_end, pb = b >= opt_indep_support_end;
      if (pa != pb) return pb;
      return pos[a] < pos[b];
    });
    for (uint32_t r = 0; r < nv-1; r++) { rank[ord[r]] = (int)r+1; pos[ord[r]] = r+1; }
    const uint64_t s = span();
    if (s < best) { best = s; no_gain = 0; take(); }
    else no_gain++;
  }
  verb_print(1, "[buddy] global gravity order over " << nv-1 << " vars, " << num_cls
    << " cls: span " << span0 << " -> " << best << " in " << iters << " iters");
}

// The gravity order (FORCE, Aloul, Markov, Sakallah 2003): move every var to
// the mean position (center of gravity) of the clauses it is in, starting from
// the var id order; keep the order with the smallest total clause span. Indep
// vars stay above non-indep ones.
void Counter::buddy_order_gravity(const uint32_t n, const uint32_t num_indep, const uint32_t max_iters) {
  const uint32_t num_cls = buddy_cl_start.size()-1;
  std::array<double, 64> pos;
  std::array<double, 64> sum;
  std::array<uint32_t, 64> nocc;
  std::array<uint32_t, 64> ord;
  std::array<int, 64> rank;
  for (uint32_t i = 0; i < n; i++) { pos[i] = i; rank[i] = (int)i; }
  for (uint32_t i = 0; i < n; i++) buddy_level[i] = (int)i;
  uint64_t best = std::numeric_limits<uint64_t>::max();
  uint32_t no_gain = 0;
  // Each pass measures the span of the current order (pos is its rank) and
  // gathers the clauses' centres of gravity for the next one
  for (uint32_t iter = 0; ; iter++) {
    uint64_t span = 0;
    for (uint32_t i = 0; i < n; i++) { sum[i] = 0; nocc[i] = 0; }
    for (uint32_t c = 0; c < num_cls; c++) {
      double cog = 0;
      int lo = INT_MAX, hi = 0;
      for (uint32_t k = buddy_cl_start[c]; k < buddy_cl_start[c+1]; k++) {
        const uint32_t v = buddy_lits[k].var();
        cog += pos[v];
        lo = std::min(lo, rank[v]);
        hi = std::max(hi, rank[v]);
      }
      span += hi-lo;
      cog /= (buddy_cl_start[c+1]-buddy_cl_start[c]);
      for (uint32_t k = buddy_cl_start[c]; k < buddy_cl_start[c+1]; k++) {
        sum[buddy_lits[k].var()] += cog;
        nocc[buddy_lits[k].var()]++;
      }
    }
    if (span < best) {
      best = span;
      no_gain = 0;
      for (uint32_t i = 0; i < n; i++) buddy_level[i] = rank[i];
    } else no_gain++;
    if (iter == max_iters || no_gain >= 2) break;
    for (uint32_t i = 0; i < n; i++) {
      if (nocc[i]) pos[i] = sum[i]/nocc[i];
      ord[i] = i;
    }
    // stable_sort's merge allocated a buffer every call: the index tie-break
    // gives the same order
    std::sort(ord.begin(), ord.begin()+n, [&](uint32_t a, uint32_t b) {
      const bool pa = a >= num_indep, pb = b >= num_indep;
      if (pa != pb) return pb;
      if (pos[a] != pos[b]) return pos[a] < pos[b];
      return a < b;
    });
    for (uint32_t r = 0; r < n; r++) { rank[ord[r]] = (int)r; pos[ord[r]] = r; }
  }
}

double Counter::buddy_order_score(const uint32_t n, const std::array<int, 64>& lev) const {
  // BDD width at a level is at most 2^(vars above with a binary clause
  // reaching below + long clauses crossing it): a long clause needs one bit
  std::array<int, 66> diff{};
  std::array<int, 64> lastb;
  for (uint32_t v = 0; v < n; v++) lastb[v] = lev[v];
  for (uint32_t c = 0; c+1 < buddy_cl_start.size(); c++) {
    const uint32_t b = buddy_cl_start[c], e = buddy_cl_start[c+1];
    if (e-b == 2) {
      const uint32_t x = buddy_lits[b].var(), y = buddy_lits[b+1].var();
      lastb[x] = std::max(lastb[x], lev[y]);
      lastb[y] = std::max(lastb[y], lev[x]);
      continue;
    }
    int lo = INT_MAX, hi = 0;
    for (uint32_t k = b; k < e; k++) {
      lo = std::min(lo, lev[buddy_lits[k].var()]);
      hi = std::max(hi, lev[buddy_lits[k].var()]);
    }
    diff[lo+1]++;
    diff[hi+1]--;
  }
  for (uint32_t v = 0; v < n; v++)
    if (lastb[v] > lev[v]) { diff[lev[v]+1]++; diff[lastb[v]+1]--; }
  double score = 0;
  int h = diff[0];
  for (uint32_t i = 1; i < n; i++) { h += diff[i]; score += std::ldexp(1.0, h); }
  return score;
}

uint64_t Counter::buddy_order_span(const uint32_t) const {
  uint64_t span = 0;
  for (uint32_t c = 0; c+1 < buddy_cl_start.size(); c++) {
    int lo = INT_MAX, hi = 0;
    for (uint32_t k = buddy_cl_start[c]; k < buddy_cl_start[c+1]; k++) {
      lo = std::min(lo, buddy_level[buddy_lits[k].var()]);
      hi = std::max(hi, buddy_level[buddy_lits[k].var()]);
    }
    span += hi-lo;
  }
  return span;
}

// --buddyorder 4: the gravity order, and, unless long clauses dominate, a greedy
// top-down order that keeps the frontier small: the vars above a level with a
// binary clause reaching below, plus the long clauses crossing it (one bit
// each); the BDD's width grows like 2 to that. The order with the smaller
// buddy_order_score wins. The gravity levels break the greedy's ties; indep vars
// stay on top.
void Counter::buddy_order_select(const uint32_t n, const uint32_t num_indep) {
  buddy_order_gravity(n, num_indep, conf.buddy_gravity_iters);
  const uint32_t num_cls = buddy_cl_start.size()-1;
  uint32_t long_lits = 0, num_long = 0;
  for (uint32_t c = 0; c < num_cls; c++) {
    const uint32_t len = buddy_cl_start[c+1]-buddy_cl_start[c];
    if (len > 2) { long_lits += len; num_long++; }
  }
  if (n < conf.buddy_order_min_vars || long_lits > n || num_long > 64) return;

  std::array<int, 64> gravity_lev, gh;
  for (uint32_t v = 0; v < n; v++) gravity_lev[v] = buddy_level[v];
  std::array<uint64_t, 64> bnb{}, lmem{};
  std::array<int, 64> unb{}, lleft{}, lsize{};
  uint32_t li = 0;
  for (uint32_t c = 0; c < num_cls; c++) {
    const uint32_t b = buddy_cl_start[c], e = buddy_cl_start[c+1];
    if (e-b == 2) {
      const uint32_t x = buddy_lits[b].var(), y = buddy_lits[b+1].var();
      bnb[x] |= 1ULL << y;
      bnb[y] |= 1ULL << x;
      continue;
    }
    for (uint32_t k = b; k < e; k++) lmem[buddy_lits[k].var()] |= 1ULL << li;
    lsize[li] = lleft[li] = (int)(e-b);
    li++;
  }
  for (uint32_t v = 0; v < n; v++) unb[v] = std::popcount(bnb[v]);
  const uint64_t all = (1ULL << n) - 1;
  const uint64_t indep = (num_indep >= 64) ? ~0ULL : ((1ULL << num_indep) - 1);
  uint64_t placed = 0, one_left = 0;
  for (uint32_t step = 0; step < n; step++) {
    const uint64_t unpl = all & ~placed;
    const uint64_t cands = (unpl & indep) ? (unpl & indep) : unpl;
    uint32_t best = 64;
    int bd = INT_MAX, bt = INT_MAX, bl = INT_MAX;
    for (uint64_t x = cands; x; x &= x-1) {
      const uint32_t u = std::countr_zero(x);
      int d = (unb[u] > 0) - std::popcount(bnb[u] & one_left);
      for (uint64_t m = lmem[u]; m; m &= m-1) {
        const int l = std::countr_zero(m);
        d += (lleft[l] == lsize[l]) - (lleft[l] == 1);
      }
      const int tie = -std::popcount(bnb[u] & placed);
      if (d < bd || (d == bd && (tie < bt || (tie == bt && gravity_lev[u] < bl)))) {
        bd = d; bt = tie; bl = gravity_lev[u]; best = u;
      }
    }
    placed |= 1ULL << best;
    gh[best] = (int)step;
    if (unb[best] == 1) one_left |= 1ULL << best;
    for (uint64_t m = bnb[best]; m; m &= m-1) {
      const uint32_t w = std::countr_zero(m);
      unb[w]--;
      if ((placed >> w) & 1) {
        if (unb[w] == 1) one_left |= 1ULL << w;
        else one_left &= ~(1ULL << w);
      }
    }
    for (uint64_t m = lmem[best]; m; m &= m-1) lleft[std::countr_zero(m)]--;
  }
  stats.work_bdd_lits += n*n/8;

  const double fs = buddy_order_score(n, gravity_lev);
  const double gs = buddy_order_score(n, gh);
  if (gs > fs) return;
  const uint64_t gravity_span = buddy_order_span(n);
  for (uint32_t v = 0; v < n; v++) buddy_level[v] = gh[v];
  if (gs == fs && buddy_order_span(n) >= gravity_span)
    for (uint32_t v = 0; v < n; v++) buddy_level[v] = gravity_lev[v];
}

// The comp's count in the field, for weighted counting or any field but the
// integers. Over the vars of the first `counted` ranks, each with its literal
// weights (1 if unweighted); a var a path skips counts w(v)+w(-v). The vars
// below are projected away: every node of a reduced BDD but bddfalse is
// satisfiable, so they count 1. Ranks: buddy_rank (by level, the terminals'
// level ranked n) and buddy_var_of_rank, as buddy_count sets them.
FF Counter::buddy_field_count(const int root, const uint32_t counted) {
  buddy_fcounted = counted;
  if (buddy_fone == nullptr) { buddy_fone = fg->one(); buddy_fzero = fg->zero(); }
  const size_t table = bdd_getallocnum();
  if (buddy_fmemo.size() < table) {
    buddy_fmemo.resize(table);
    buddy_fstamp.resize(table, 0);
  }
  if (++buddy_fcur == 0) {
    std::fill(buddy_fstamp.begin(), buddy_fstamp.end(), 0);
    std::fill(buddy_skipw_stamp.begin(), buddy_skipw_stamp.end(), 0);
    buddy_fcur = 1;
  }
  for (uint32_t r = 0; r < counted; r++) {
    FF& sw = buddy_sw[r];
    if (weighted()) {
      const uint32_t v = buddy_var_of_rank[r];
      if (sw == nullptr) sw = get_weight(Lit(v, false))->dup();
      else *sw = *get_weight(Lit(v, false));
      *sw += *get_weight(Lit(v, true));
    } else if (sw == nullptr) sw = two->dup();
  }
  FF ret = buddy_skip_prod(0, std::min<uint32_t>(buddy_frank(root), counted))->dup();
  if (root == 0) ret->set_zero();
  else *ret *= *buddy_frec(root, 0);
  return ret;
}

int Counter::buddy_frank(const int node) const {
  if (node < 2) return (int)buddy_var_of_rank.size();
  return buddy_rank[bdd_var(node)];
}

// The product of w(v)+w(-v) over the vars of ranks [a, b)
const CMSat::Field* Counter::buddy_skip_prod(const uint32_t a, const uint32_t b) {
  if (a >= b) return buddy_fone.get();
  const size_t at = a*65 + b;
  if (buddy_skipw_stamp[at] == buddy_fcur) return buddy_skipw[at].get();
  const CMSat::Field* prev = buddy_skip_prod(a, b-1);
  FF& slot = buddy_skipw[at];
  if (slot == nullptr) slot = prev->dup();
  else *slot = *prev;
  *slot *= *buddy_sw[b-1];
  stats.work_bdd_fops += 2;
  buddy_skipw_stamp[at] = buddy_fcur;
  return slot.get();
}

const CMSat::Field* Counter::buddy_frec(const int node, const uint32_t depth) {
  if (node == 0) return buddy_fzero.get();
  if (node == 1) return buddy_fone.get();
  const int r = buddy_rank[bdd_var(node)];
  if (r >= (int)buddy_fcounted) return buddy_fone.get();
  if (buddy_fstamp[node] == buddy_fcur) return buddy_fmemo[node].get();
  FF& scratch = buddy_fscratch[depth];
  if (scratch == nullptr) scratch = fg->zero();
  FF& slot = buddy_fmemo[node];
  if (slot == nullptr) slot = fg->zero();
  else slot->set_zero();
  const uint32_t v = buddy_var_of_rank[r];
  for (const bool sign : {false, true}) {
    const int child = sign ? bdd_high(node) : bdd_low(node);
    if (child == 0) continue;
    const CMSat::Field* c = buddy_frec(child, depth+1);
    *scratch = *c;
    *scratch *= *buddy_skip_prod(r+1, std::min<uint32_t>(buddy_frank(child), buddy_fcounted));
    if (weighted()) *scratch *= *get_weight(Lit(v, sign));
    *slot += *scratch;
    stats.work_bdd_fops += 4;
  }
  buddy_fstamp[node] = buddy_fcur;
  return slot.get();
}

// The order's cut width: the most vars above a cut that share a clause with a
// var below it. A BDD level has at most 2^cut nodes, so it predicts blow-ups
// before anything is built.
uint32_t Counter::buddy_cut_width(const uint32_t n) {
  std::array<int, 64> rank;
  if (conf.buddy_global) {
    buddy_by_level.resize(n);
    std::iota(buddy_by_level.begin(), buddy_by_level.end(), 0);
    std::sort(buddy_by_level.begin(), buddy_by_level.end(),
        [&](uint32_t a, uint32_t b) { return buddy_level[a] < buddy_level[b]; });
    for (uint32_t r = 0; r < n; r++) rank[buddy_by_level[r]] = (int)r;
  } else for (uint32_t i = 0; i < n; i++) rank[i] = buddy_level[i];
  std::array<int, 64> reach;
  for (uint32_t i = 0; i < n; i++) reach[i] = rank[i];
  for (size_t c = 0; c+1 < buddy_cl_start.size(); c++) {
    int hi = 0;
    for (uint32_t k = buddy_cl_start[c]; k < buddy_cl_start[c+1]; k++) hi = std::max(hi, rank[buddy_lits[k].var()]);
    for (uint32_t k = buddy_cl_start[c]; k < buddy_cl_start[c+1]; k++) {
      int& r = reach[buddy_lits[k].var()];
      r = std::max(r, hi);
    }
  }
  std::array<int, 65> diff{};
  for (uint32_t i = 0; i < n; i++) if (reach[i] > rank[i]) { diff[rank[i]]++; diff[reach[i]]--; }
  int run = 0, best = 0;
  for (uint32_t r = 0; r < n; r++) { run += diff[r]; best = std::max(best, run); }
  return (uint32_t)best;
}

Counter::BuddyOutcome Counter::buddy_count(const Comp& comp, FF& count, bool& unsat, uint32_t& nodes, uint32_t& cut) {
  const uint32_t n = comp.nVars();
  const uint32_t* vars = comp.vars_begin();
  vmap_rev.resize(nVars()+1);
  uint32_t num_indep = n;
  for (uint32_t i = 0; i < n; i++) {
    if (val(vars[i]) != X_TRI) {
      return BuddyOutcome::declined;
    }
    if (vars[i] >= opt_indep_support_end && num_indep == n) num_indep = i;
    vmap_rev[vars[i]] = i;
  }
  auto local = [&](const uint32_t v) {
    const uint32_t i = vmap_rev[v];
    return (i < n && vars[i] == v) ? (int)i : -1;
  };

  // The comp's clauses over local vars. Unassigned lits only.
  buddy_lits.clear();
  buddy_cl_start.clear();
  buddy_cl_start.push_back(0);
  uint32_t num_long = 0;
  uint32_t num_bin = 0;
  const auto& ana = comp_manager->get_ana();
  for (auto it = comp.cls_begin(); *it != sentinel; ++it) {
    for (const Lit l : ana.long_cl_lits(*it)) {
      if (val(l) == F_TRI) continue;
      const int i = local(l.var());
      if (val(l) == T_TRI || i < 0) {
        return BuddyOutcome::declined;
      }
      buddy_lits.emplace_back((uint32_t)i, l.sign());
    }
    buddy_cl_start.push_back(buddy_lits.size());
    num_long++;
  }
  for (uint32_t i = 0; i < n; i++) {
    for (const bool sign : {false, true}) {
      const Lit l(vars[i], sign);
      for (const auto& w : watches[l].binaries) {
        if (!w.irred() || w.lit() < l || val(w.lit()) == T_TRI) continue;
        if (val(w.lit()) == F_TRI) {
          return BuddyOutcome::declined;
        }
        // An unassigned partner outside the comp: BCE removed the clause, and
        // the analyzer left it out of the comp, so skip it too. A blocked
        // binary inside the comp does not change its projected count.
        const int j = local(w.lit().var());
        if (j < 0) {
          stats.buddy_bce_skipped++;
          continue;
        }
        buddy_lits.emplace_back(i, sign);
        buddy_lits.emplace_back((uint32_t)j, w.lit().sign());
        buddy_cl_start.push_back(buddy_lits.size());
        num_bin++;
      }
    }
  }
  // num_bin_cls() counts var pairs, not clauses, so only the long ones can be checked
  if (num_long != comp.num_long_cls()) {
    return BuddyOutcome::declined;
  }

  buddy_order(n, num_indep);
  // only for --buddymaxcut and the verb 2 histogram
  if (conf.buddy_max_cut < 64 || conf.verb >= 2) {
    cut = buddy_cut_width(n);
    if (cut > conf.buddy_max_cut) return BuddyOutcome::cut;
  }
  const uint32_t num_cls = buddy_cl_start.size()-1;
  buddy_cl_order.resize(num_cls);
  std::iota(buddy_cl_order.begin(), buddy_cl_order.end(), 0);
  if (conf.buddy_order >= 1 || conf.buddy_global) {
    // bottom-up: clauses whose topmost var is deepest first
    buddy_cl_top.resize(num_cls);
    for (uint32_t c = 0; c < num_cls; c++) {
      int top = INT_MAX;
      for (uint32_t k = buddy_cl_start[c]; k < buddy_cl_start[c+1]; k++)
        top = std::min(top, buddy_level[buddy_lits[k].var()]);
      buddy_cl_top[c] = top;
    }
    std::sort(buddy_cl_order.begin(), buddy_cl_order.end(), [&](uint32_t a, uint32_t b) {
      if (buddy_cl_top[a] != buddy_cl_top[b]) return buddy_cl_top[a] > buddy_cl_top[b];
      return a < b;
    });
  }

  // Early quantification: a non-indep var is existentially quantified (in
  // the same pass as the AND, bdd_appex) by the last clause that has it.
  const bool quant = conf.buddy_quant && num_indep < n;
  if (quant) {
    buddy_last.assign(n, -1);
    for (uint32_t p = 0; p < num_cls; p++) {
      const uint32_t c = buddy_cl_order[p];
      for (uint32_t k = buddy_cl_start[c]; k < buddy_cl_start[c+1]; k++)
        buddy_last[buddy_lits[k].var()] = (int)p;
    }
    stats.buddy_proj_comps++;
  }
  // The C API, with a reference only on what must survive the next
  // operation: the C++ wrapper's temporaries were 4% of a BuDDy-heavy run
  buddy_out_of_nodes = false;
  // the node cap bounds memory, not work: near it, a small op cache recomputes
  if (conf.buddy_max_work) {
    bddCacheStat cs;
    bdd_cachestats(&cs);
    bdd_setopmisslimit(cs.opMiss + conf.buddy_max_work);
  }
  BDD fin_root = 1; // bddtrue: terminals need no reference
  for (uint32_t p = 0; p < num_cls; p++) {
    const uint32_t c = buddy_cl_order[p];
    buddy_qlevels.clear();
    buddy_cl_lv.clear();
    for (uint32_t k = buddy_cl_start[c]; k < buddy_cl_start[c+1]; k++) {
      const uint32_t v = buddy_lits[k].var();
      buddy_cl_lv.emplace_back(buddy_level[v], buddy_lits[k].sign());
      if (quant && v >= num_indep && buddy_last[v] == (int)p) {
        buddy_qlevels.push_back(buddy_level[v]);
        buddy_last[v] = -1;
      }
    }
    std::sort(buddy_cl_lv.begin(), buddy_cl_lv.end());
    buddy_cl_levels.clear();
    buddy_cl_pos.clear();
    for (const auto& [lev, sign] : buddy_cl_lv) {
      buddy_cl_levels.push_back(lev);
      buddy_cl_pos.push_back(sign);
    }
    const BDD cl = bdd_addref(bdd_clause(buddy_cl_levels.data(), buddy_cl_pos.data(), (int)buddy_cl_lv.size()));
    BDD next;
    if (buddy_qlevels.empty()) next = bdd_apply(fin_root, cl, bddop_and);
    else {
      const bdd vs = bdd_makeset(buddy_qlevels.data(), (int)buddy_qlevels.size());
      next = bdd_appex(fin_root, cl, bddop_and, vs.id());
      stats.buddy_quantified += buddy_qlevels.size();
    }
    bdd_addref(next);
    bdd_delref(cl);
    bdd_delref(fin_root);
    fin_root = next;
    if (buddy_out_of_nodes) break;
  }
  bdd_setopmisslimit(0);
  bdd fin = bdd_true();
  if (!buddy_out_of_nodes) fin = bdd_fromroot(fin_root);
  bdd_delref(fin_root);
  stats.buddy_max_table_used = std::max<uint64_t>(stats.buddy_max_table_used, bdd_getnodenum());
  stats.buddy_max_table_alloc = std::max<uint64_t>(stats.buddy_max_table_alloc, bdd_getallocnum());
  if (buddy_out_of_nodes) {
    fin = bddfalse;
    // also resets the operator caches, which may hold results computed without nodes
    bdd_clear_error();
    return BuddyOutcome::gave_up;
  }

  // Non-projected: count over all 63 levels and shift, so the satcount cache
  // is shared between comps of different sizes
  // bdd_nodecount was 7% of a BuDDy-heavy run
  nodes = (conf.verb >= 2) ? bdd_nodecount(fin) : 0;
  stats.buddy_bdd_nodes += nodes;
  stats.buddy_max_bdd_nodes = std::max<uint64_t>(stats.buddy_max_bdd_nodes, nodes);
  unsat = (fin == bddfalse);
  if (buddy_field_path || conf.buddy_global) {
    const int varnum = bdd_varnum();
    buddy_rank.resize(varnum+1);
    // ranks by level; the order keeps the vars below opt_indep_support_end
    // above the others, so they are the first num_indep ranks
    buddy_by_level.resize(n);
    std::iota(buddy_by_level.begin(), buddy_by_level.end(), 0);
    std::sort(buddy_by_level.begin(), buddy_by_level.end(),
        [&](uint32_t a, uint32_t b) { return buddy_level[a] < buddy_level[b]; });
    buddy_var_of_rank.resize(n);
    for (uint32_t r = 0; r < n; r++) {
      buddy_rank[buddy_level[buddy_by_level[r]]] = (int)r;
      buddy_var_of_rank[r] = vars[buddy_by_level[r]];
    }
    buddy_rank[varnum] = (int)n;
  }
  if (buddy_field_path) {
    count = unsat ? fg->zero() : buddy_field_count(fin.id(), num_indep);
  } else {
    uint64_t cnt;
    if (conf.buddy_global) cnt = bdd_satcount_i64_rank(fin, buddy_rank.data(), (int)num_indep);
    else {
      const uint32_t proj_end = (num_indep == n) ? 63 : num_indep;
      const uint64_t c = bdd_satcount_i64(fin, proj_end);
      cnt = (proj_end == 63) ? c >> (63-n) : c;
    }
    if (buddy_int_count == nullptr) buddy_int_count = std::make_unique<ArjunNS::FMpz>(0);
    mpz_import(static_cast<ArjunNS::FMpz&>(*buddy_int_count).val.get_mpz_t(), 1, 1, sizeof(cnt), 0, 0, &cnt);
  }

  stats.buddy_num_bin_cls += num_bin;
  stats.buddy_num_long_cls += num_long;
  stats.buddy_num_vars += n;
  stats.buddy_max_bin_cls = std::max<uint64_t>(num_bin, stats.buddy_max_bin_cls);
  stats.buddy_max_long_cls = std::max<uint64_t>(num_long, stats.buddy_max_long_cls);
  stats.buddy_max_num_vars = std::max<uint64_t>(n, stats.buddy_max_num_vars);
  return BuddyOutcome::counted;
}
#endif

template<typename T2>
void Counter::check_cl_propagated_conflicted(T2& cl, uint32_t off) const {
  Lit unk = NOT_A_LIT;
  uint32_t num_unknown = 0;
  bool satisfied = false;
  for(const auto& l: cl) {
    if (is_true(l)) {satisfied = true; break;}
    if (is_unknown(l)) {num_unknown++; unk = l;}
    if (num_unknown > 1) break;
  }

  if (!satisfied && num_unknown == 1) {
    cerr << "ERROR! Clause offs: " << off << " should have propagated: " << unk << endl;
    print_cl(cl);
    assert(false);
  }
  if (!satisfied && num_unknown == 0) {
    cerr << "ERROR! Clause offs: " << off << " should have conflicted" << endl;
    print_cl(cl);
    assert(false);
  }
}

void Counter::check_all_propagated_conflicted() const {
  // Everything that should have propagated, propagated
  for(const auto& t: unit_cls) {
    if (val(t) != T_TRI) {
      cout << "Unit clause: " << t << " is set wrongly on the trail." << endl;
      assert(false);
    }
  }
  auto check_offs = [&](const vector<ClauseOfs>& cls) {
    for(const auto& off: cls) check_cl_propagated_conflicted(*alloc->ptr(off), off);
  };
  check_offs(long_irred_cls);
  check_offs(long_red_cls);

  all_lits(i) {
    Lit const lit(i/2, i%2);
    if (val(lit) == T_TRI) continue;
    for(const auto& ws: watches[lit].binaries) {
      if (val(ws.lit()) == T_TRI) continue;
      if (val(lit) == F_TRI) {
        if (val(ws.lit()) == X_TRI) {
          cout << "Should have propagated lit: " << ws.lit() << " due to binary clause " << lit << " " << ws.lit() << endl;
          assert(false);
        }
        if (val(ws.lit()) == F_TRI) {
          cout << "Falsified binary clause: " << lit << " " << ws.lit() << endl;
          assert(false);
        }
      }
      if (val(ws.lit()) == F_TRI) {
        if (val(lit) == X_TRI) {
          cout << "Should have propagated lit: " << lit << " due to binary clause " << lit << " " << ws.lit() << endl;
          assert(false);
        }
        if (val(lit) == F_TRI) {
          cout << "Falsified binary clause: " << lit << " " << ws.lit() << endl;
          assert(false);
        }
      }
    }
  }

#ifdef SLOW_DEBUG
  for(const auto& cl: debug_irred_cls) check_cl_propagated_conflicted(cl);
#endif
}

void Counter::v_backup() {
  auto backup_offs = [&](const vector<ClauseOfs>& cls) {
    for(const auto& off: cls) {
      const Clause& cl = *alloc->ptr(off);
      v_backup_cls.emplace_back(cl.begin(), cl.end());
    }
  };
  backup_offs(long_irred_cls);
  backup_offs(long_red_cls);
  for(const auto& ws: watches) {
    v_backup_watches.emplace_back(ws.watch_list_.begin(), ws.watch_list_.end());
  }
}

void Counter::v_restore() {
  uint32_t at = 0;
  auto restore_offs = [&](const vector<ClauseOfs>& cls) {
    for(const auto& off: cls) {
      Clause& cl = *alloc->ptr(off);
      const auto& lits = v_backup_cls[at++];
      std::copy(lits.begin(), lits.end(), cl.begin());
    }
  };
  restore_offs(long_irred_cls);
  restore_offs(long_red_cls);

  auto bk_it = v_backup_watches.cbegin();
  for(auto& ws: watches) {
    ws.watch_list_.clear();
    ws.watch_list_ = *bk_it++;
  }
  v_backup_watches.clear();
  v_backup_watches.shrink_to_fit();
  v_backup_cls.clear();
  v_backup_cls.shrink_to_fit();
}

void Counter::set_lit(const Lit lit, int32_t dec_lev, Antecedent ant) {
  bump_stamp();
  assert(val(lit) == X_TRI);
  if (ant.isNull()) {
    debug_print("set_lit called with a decision. Lit: " << lit << " lev: " << dec_lev << " cur dec lev: " << dec_level());
  }
  else debug_print("-> lit propagated: " << lit << " trail pos will be: " << trail.size() << " cur dec lev: " << dec_level());

  debug_print("setting lit: " << lit << " to lev: " << dec_lev << " cur val: " << lit_val_str(lit) << " ante: " << ant << " sublev: " << trail.size());
  var(lit).decision_level = dec_lev;
  var(lit).ante = ant;
  if (!ant.isNull()) var(lit).last_polarity = lit.sign();
  var(lit).sublevel = trail.size();
  qhead = std::min<uint32_t>(qhead, trail.size());
  trail.push_back(lit);
  __builtin_prefetch(watches[lit.neg()].binaries.data());
  __builtin_prefetch(watches[lit.neg()].watch_list_.data());
  if (weighted() && dec_lev <= dec_level() && lit.var() < opt_indep_support_end && !get_weight(lit)->is_one()) {
    int32_t until = decisions.size();
    if (sat_mode()) until = std::min((int)decisions.size(), sat_start_dec_level);
    for(int32_t i = dec_lev; i < until; i++) {
      debug_print("set_lit, compensating weight. i: " << i << " dec_lev: " << dec_lev);
      if (vars_act_dec.size() <= (size_t)i*(nVars()+1)) break;
      uint64_t const* at = vars_act_dec.data()+(size_t)i*(nVars()+1);
      bool const in_comp = (at[0] == at[lit.var()]);
      /* debug_print("dec val compare: " << at[0]); */
      // Not in parent, so not in any children for sure
      if (!in_comp) {
        debug_print("Var not found in parent, so not in children for sure. Exiting");
        break;
      }
      debug_print("Var found in parent.");
      if (i > dec_lev) decisions[i].div_solution_left_side(get_weight(lit));

      bool in_children = false;
      const auto& d = decisions.at(i);
      debug_print("d.get_unproc_comps_end(): " << d.get_unproc_comps_end()
          << " d.remaining_comps_ofs(): " << d.remaining_comps_ofs()
          << " comp_manager->size: " << comp_manager->get_comp_stack().size());
      for(int comp_at = d.get_unproc_comps_end()-1; comp_at >= (int)d.remaining_comps_ofs() &&
          comp_at < (int)comp_manager->get_comp_stack().size(); comp_at--) {
        const auto& comp = comp_manager->at(comp_at);
        VERBOSE_DEBUG_DO(cout << "vars in side comp: ";
          all_vars_in_comp(*comp, v) VERBOSE_DEBUG_DO(cout << *v << " ");
          cout << endl;);
        all_vars_in_comp(*comp, v) if (*v == lit.var()) {in_children = true;break;}
      }
      debug_print("found in children: " << in_children);
      if (!in_children) {
        // Not found in children, so it must have been already processed and multiplied in. Compensate.
        assert((int)decisions.size() > i);
        const auto& bsol = decisions[i].get_branch_sols();
        if (bsol != nullptr && !bsol->is_zero()) {
          FF tmp = fg->one();
          *tmp /= *get_weight(lit);
          decisions[i].include_solution(tmp);
        }
      }
    }
  }
  values[lit] = T_TRI;
  values[lit.neg()] = F_TRI;
}

template<class T2>
bool Counter::clause_falsified(const T2& cl) const {
  return std::all_of(cl.begin(), cl.end(), [this](Lit l){ return val(l) == F_TRI; });
}

void Counter::dump_current_state(const std::string fname) const {
  std::ofstream out(fname);
  vector<array<Lit, 2>> bin_cls;
  all_lits(i) {
    Lit const lit(i/2, i%2);
    for(const auto& ws: watches[lit].binaries) {
      if (ws.red() || ws.lit() < lit) continue;
      bin_cls.push_back({lit, ws.lit()});
    }
  }

  out << "p cnf " << nVars() << " "
    << long_irred_cls.size() + unit_cls.size() + bin_cls.size()+trail.size()
    << endl;
  out << "c p show ";
  for(uint32_t i = 1; i < indep_support_end; i++) out << i << " ";
  out << "0" << endl;
  out << "c p optshow ";
  for(uint32_t i = 1; i < opt_indep_support_end; i++) out << i << " ";
  out << "0" << endl;

  if (weighted()) {
    for(uint32_t i = 1; i < opt_indep_support_end; i++) {
      auto l = Lit(i, true);
      out << "c p weight " << l << " " << *get_weight(l) << " 0" << endl;
      l = l.neg();
      out << "c p weight " << l << " " << *get_weight(l) << " 0" << endl;
    }
  }

  for(const auto& t: unit_cls) {
    out << t << " 0" << endl;
  }
  for(const auto& bin: bin_cls) {
    out << bin[0] << " " << bin[1] << " 0" << endl;
  }
  for(const auto& off: long_irred_cls) {
    const Clause& cl = *alloc->ptr(off);
    for(const auto& l: cl) out << l << " ";
    out << "0" << endl;
  }
  out << "c trail below" << endl;
  for(const auto& t: trail) out << t << " 0" << endl;
  debug_print("Dumped current state to file, with trail: " << fname);
}

void Counter::check_current_state_unsat() const {
  auto debug_sat = std::make_unique<CMSat::SATSolver>();
  debug_sat->set_prefix("c o ");
  debug_sat->new_vars(nVars());

  for(const auto& off: long_irred_cls) {
    const Clause& cl = *alloc->ptr(off);
    debug_sat->add_clause(ganak_to_cms_cl(cl));
  }
  all_lits(i) {
    Lit const lit(i/2, i%2);
    for(const auto& ws: watches[lit].binaries) {
      if (ws.red() || ws.lit() < lit) continue;
      debug_sat->add_clause(ganak_to_cms_cl({lit, ws.lit()}));
    }
  }
  for(const auto& t: unit_cls) {
    debug_sat->add_clause(ganak_to_cms_cl({t}));
  }

  vector<CMSat::Lit> assumps;
  assumps.reserve(trail.size());
  std::ranges::transform(trail, std::back_inserter(assumps), ganak_to_cms_lit);

  auto ret = debug_sat->solve(&assumps);
  assert(ret == CMSat::l_False);
  debug_print("[check-unsat] Current state is indeed UNSAT under trail assumptions");
}

void Counter::check_opt_sampling_determined() const {
  ArjunNS::SimplifiedCNF cnf(fg);
  cnf.new_vars(nVars());
  for(const auto& off: long_irred_cls) {
    const Clause& cl = *alloc->ptr(off);
    cnf.add_clause(ganak_to_cms_cl(cl));
  }
  all_lits(i) {
    Lit const lit(i/2, i%2);
    for(const auto& ws: watches[lit].binaries) {
      if (ws.red() || ws.lit() < lit) continue;
      cnf.add_clause(ganak_to_cms_cl({lit, ws.lit()}));
    }
  }
  for(const auto& t: unit_cls) {
    cnf.add_clause(ganak_to_cms_cl({t}));
  }
  set<uint32_t> indep;
  for(uint32_t i = 1; i < indep_support_end; i++) indep.insert(i-1);
  cnf.set_sampl_vars(indep);

  set<uint32_t> opt_indep;
  for(uint32_t i = 1; i < opt_indep_support_end; i++) opt_indep.insert(i-1);
  cnf.set_opt_sampl_vars(opt_indep);

  ArjunNS::Arjun arjun;
  ArjunNS::Arjun::InterpConf iconf;
  VERBOSE_DEBUG_DO(arjun.set_verb(10));
  assert(arjun.standalone_check_extend(cnf, iconf));
  verb_print(2, "[opt-sampling-check] All optimal independent variables are determined");
}

#ifdef SLOW_DEBUG
void Counter::check_cls_deriveable() const {
  auto debug_sat = std::make_unique<CMSat::SATSolver>();
  debug_sat->set_prefix("c o ");
  debug_sat->new_vars(nVars());
  for(const auto& cl: debug_irred_cls) debug_sat->add_clause(ganak_to_cms_cl(cl));

  auto check = [](CMSat::lbool ret, const vector<CMSat::Lit>& cl) {
    assert(ret != CMSat::l_Undef);
    if (ret != CMSat::l_False) {
      cerr << "ERROR: clause: " << cl << " is not deriveable from irredundant clauses!" << endl;
      cout << "       did you inject a redundant clause that is not a consequence of irredundant clauses?" << endl;
      exit(EXIT_FAILURE);
    }
  };

  auto check_derivable = [&](const vector<CMSat::Lit>& cms_cl) {
      vector<CMSat::Lit> assumps;
      assumps.reserve(cms_cl.size());
      std::ranges::transform(cms_cl, std::back_inserter(assumps), [](const CMSat::Lit& l){ return ~l; });
      auto ret = debug_sat->solve(&assumps);
      check(ret, cms_cl);
  };


  // Long irred clauses
  for(const auto& offs: long_irred_cls) {
    const auto& cl = *alloc->ptr(offs);
    check_derivable(ganak_to_cms_cl(cl));
  }

  // binary irred clauses
  all_lits(x) {
    Lit l(x/2, x%2);
    for(const auto& ws: watches[l].binaries) {
      if (ws.red() || ws.lit() < l) continue;
      check_derivable(ganak_to_cms_cl({l, ws.lit()}));
    }
  }

  // Long red clauses
  for(const auto& offs: long_red_cls) {
    const auto& cl = *alloc->ptr(offs);
    check_derivable(ganak_to_cms_cl(cl));
  }

  // binary red clauses
  all_lits(x) {
    Lit l(x/2, x%2);
    for(const auto& ws: watches[l].binaries) {
      if (ws.irred() || ws.lit() < l) continue;
      check_derivable(ganak_to_cms_cl({l, ws.lit()}));
    }
  }
}
#endif

void Counter::collect_bce_stats() {
  if (!bce) return;
  const auto& s = bce->get_stats();
  stats.bce_blocked += s.blocked;
  stats.bce_pops += s.pops;
  stats.bce_reproc += s.reproc;
  stats.bce_moves += s.moves;
  stats.bce_init_time += s.init_time;
}

void Counter::init_and_preproc() {
  VERY_SLOW_DEBUG_DO(
      check_cls_deriveable();
      check_opt_sampling_determined();
  );
  tstamp = 10;
  seen.clear();
  seen.resize(2*(nVars()+2), 0);
  shrink_seen.assign(nVars()+2, 0);
  stats.max_cache_size_bytes = conf.maximum_cache_size_MB*1024*1024;
  collect_bce_stats();
  bce = nullptr;
  comp_manager = std::make_unique<CompManager>(conf, stats, values, this);
  init_decision_stack();
  simple_preprocess();

  // This below will initialize the disjoint component analyzer (ana)
  comp_manager->initialize(watches, alloc.get(), long_irred_cls);
  comp_manager->get_cache_if().set_anchor_source([this](vector<CacheEntryID*>& a) {
    for (auto& lev : decisions) if (lev.kept_from != 0) a.push_back(&lev.kept_from);
  });
  bce = comp_manager->get_ana().get_bce();
  for(const auto& l: unit_cls) {
    if (val(l) == X_TRI) set_lit(l, 0);
    auto ret = propagate();
    assert(ret && "We ran CMS before, so it cannot be UNSAT");
  }
  verb_print(3, "[" << __func__ << "] finished.");
  CHECK_PROPAGATED_DO(check_trail(true));
}

Counter::Counter(const CounterConfiguration& _conf, const FG& _fg) :
    fg(_fg->dup())
    , is_weighted(fg->weighted())
    , conf(_conf)
    , stats(_conf, _fg)
    , mtrand(_conf.seed)
    , order_heap(VarOrderLt(Counter::lit_act)) {
  sat_solver = std::make_unique<CMSat::SATSolver>();
  sat_solver->set_prefix("c o ");
  compiler = make_null_compiler();
  alloc = std::make_unique<ClauseAllocator>(_conf);
  lbd_cutoff = conf.base_lbd_cutoff;
  two = fg->one();
  *two += *fg->one();

  // BuDDy is one global table, shared by Counters that live at the same time
  BUDDY_DO(if (conf.do_buddy && buddy_users++ == 0) {
    const int nodes = std::max(conf.buddy_max_nodes, 1000);
    bdd_init(std::min(10000, nodes/2), conf.buddy_cache);
    bdd_error_hook(buddy_err_handler);
    bdd_gbc_hook(buddy_gbc_handler);
    bdd_setvarnum(63);
    bdd_autoreorder(BDD_REORDER_NONE);
    bdd_setmaxnodenum(nodes);
  });
}

Counter::~Counter() {
  BUDDY_DO(if (conf.do_buddy && --buddy_users == 0) bdd_done());
  if (hc_recut_ctx) kahypar_context_free(hc_recut_ctx);
}

void Counter::simple_preprocess() {
  verb_print(2, "[simple-preproc] Running.");
  for (const auto& lit : unit_cls) {
    assert(!exists_unit_cl_of(lit.neg()) && "Formula is not UNSAT, we ran CMS before");
    if (val(lit) == X_TRI) {
      set_lit(lit, 0);
      verb_print(2, "[simple-preproc] set: " << lit);
    }
    assert(val(lit) == T_TRI);
  }

  verb_print(2, "[simple-preproc] propagating.");
  bool const succeeded = propagate();
  release_assert(succeeded && "We ran CMS before, so it cannot be UNSAT");
  for(const auto& t: trail) if (!exists_unit_cl_of(t)) unit_cls.push_back(t);

  // Remove for reasons for 0-level clauses, these may interfere with
  // deletion of clauses during subsumption
  for(auto& v: var_data) {v.ante = Antecedent();}
  verb_print(2, "[simple-preproc] finished.");
}

// TODO Yash we should do Jeroslow-Wang heuristic, i.e. 1/2 for binary, 1/3 for tertiary, etc.
void Counter::init_activity_scores() {
  if (!conf.do_init_activity_scores) return;
  all_lits(x) {
    Lit const l(x/2, x%2);
    lit_act[l] += std::count_if(watches[l].binaries.begin(), watches[l].binaries.end(),
        [](const BinCl& ws) { return !ws.red(); });
  }
  for(const auto& off: long_irred_cls) {
    const auto& cl = *alloc->ptr(off);
    for(const auto& l: cl) lit_act[l]++;
  }
}

void Counter::check_all_cl_in_watchlists() const {
  auto red_cls2 = long_red_cls;
  // check for duplicates
  std::sort(red_cls2.begin(), red_cls2.end());
  assert(std::adjacent_find(red_cls2.begin(), red_cls2.end()) == red_cls2.end());

  for(const auto& offs: long_red_cls) {
    const auto& cl = *alloc->ptr(offs);
    if (!find_offs_in_watch(watches[cl[0]].watch_list_, offs)) {
      cerr << "ERROR: Did not find watch cl[0]!!" << endl;
      release_assert(false);
    }
    if (!find_offs_in_watch(watches[cl[1]].watch_list_, offs)) {
      cerr << "ERROR: Did not find watch cl[1]!!" << endl;
      release_assert(false);
    }
  }
}

bool Counter::find_offs_in_watch(const vec<ClOffsBlckL>& ws, ClauseOfs off)
{
  return std::any_of(ws.begin(), ws.end(), [off](const ClOffsBlckL& w){ return w.ofs == off; });
}

struct ClSorter {
  ClSorter(std::unique_ptr<ClauseAllocator> const& _alloc, uint32_t _lbd_cutoff) :
    alloc(_alloc), lbd_cutoff(_lbd_cutoff) {}

  bool operator()(ClauseOfs& a, ClauseOfs& b) const {
    const auto& ah = *alloc->ptr(a);
    const auto& bh = *alloc->ptr(b);
    assert(ah.red);
    assert(bh.red);
    if (ah.lbd <= lbd_cutoff || bh.lbd <= lbd_cutoff) return ah.lbd < bh.lbd;
    if (ah.used != bh.used) return ah.used > bh.used;
    return ah.total_used > bh.total_used;
  }
  std::unique_ptr<ClauseAllocator> const& alloc;
  const uint32_t lbd_cutoff;
};

void Counter::reduce_db() {
  stats.reduce_db++;
  const auto cls_before = long_red_cls.size();

  vector<ClauseOfs> tmp_red_cls = long_red_cls;
  long_red_cls.clear();
  num_low_lbd_cls = 0;
  num_used_cls = 0;
  uint32_t cannot_be_del = 0;
  sort(tmp_red_cls.begin(), tmp_red_cls.end(), ClSorter(alloc, lbd_cutoff));
  int64_t const new_decs = stats.decisions - last_reducedb_dec;
  int64_t const new_confls = stats.conflicts - last_reducedb_confl;
  uint32_t target = conf.rdb_cls_target;
  if (new_confls*4 > new_decs) target *= 2;
  else if (new_confls*8 > new_decs) target = static_cast<uint32_t>(target * 1.5);
  else if (new_confls*32 > new_decs) target = static_cast<uint32_t>(target * 0.8);
  else target = static_cast<uint32_t>(target * 0.4);

  // Three-tier clause management (CaDiCaL-style):
  //   Tier 1 (lbd <= lbd_cutoff):       never deleted
  //   Tier 2 (lbd <= lbd_tier2_cutoff): delete only if unused AND over budget
  //   Tier 3 (lbd >  lbd_tier2_cutoff): delete whenever unused
  uint32_t num_tier2_used_cls = 0;
  for(uint32_t i = 0; i < tmp_red_cls.size(); i++){
    const ClauseOfs& off = tmp_red_cls[i];
    auto& h = *alloc->ptr(off);
    if (h.lbd <= lbd_cutoff) num_low_lbd_cls++;
    else if (h.used) num_used_cls++;

    bool const can_be_del = red_cl_can_be_deleted(off);
    cannot_be_del += !can_be_del;
    bool const is_tier2 = (h.lbd > lbd_cutoff && h.lbd <= conf.lbd_tier2_cutoff);
    if (is_tier2 && h.used) num_tier2_used_cls++;
    bool const over_budget = (i > target + num_low_lbd_cls + num_tier2_used_cls);
    if (can_be_del && h.lbd > lbd_cutoff
        && !h.used
        && (!is_tier2 || over_budget)) {
      delete_cl(off);
      stats.cls_deleted_since_compaction++;
      stats.cls_removed++;
    } else {
      long_red_cls.push_back(off);
      h.used = 0;
    }
  }

  // Update LBD cutoff: once we have seen enough conflicts but still have few
  // low-LBD clauses, bump the cutoff to retain slightly larger glue clauses.
  constexpr uint64_t lbd_bump_min_conflicts = 100ULL * 1000ULL;
  constexpr uint32_t lbd_bump_max_low_cls = 50;
  if (stats.conflicts > lbd_bump_min_conflicts && lbd_cutoff == conf.base_lbd_cutoff
      && num_low_lbd_cls < lbd_bump_max_low_cls && conf.do_update_lbd_cutoff) {
    lbd_cutoff++;
    verb_print(1, " [rdb] bumping rdb cutoff to " << lbd_cutoff);
  }

  if (conf.verb >= 2 || stats.reduce_db % 3 == 1) {
    verb_print(1, "[rdb] cls before: " << cls_before << " after: " << long_red_cls.size()
      << " low lbd: " << num_low_lbd_cls
      << " lbd cutoff: " << lbd_cutoff
      << " target computed: " << target
      << " cannot be del : " << cannot_be_del
      << " used: " << num_used_cls << " rdb: " << stats.reduce_db);
    verb_print(2, "Time until now: " << cpu_time());}
}

bool Counter::red_cl_can_be_deleted(ClauseOfs off){
  // only first literal may possibly have cl_ofs as antecedent
  Clause& cl = *alloc->ptr(off);
  return !is_antec_of(off, cl[0]);
}

void Counter::delete_cl(const ClauseOfs off){
  Clause& cl = *alloc->ptr(off);
  watches[cl[0]].del_c(off);
  watches[cl[1]].del_c(off);
  alloc->clause_free(off);
}

void Counter::new_vars(const uint32_t n) {
  if (num_vars_set) {
    cerr << "ERROR: you can only call new_vars() once!" << endl;
    exit(EXIT_FAILURE);
  }
  sat_solver->new_vars(n);

  assert(var_data.empty());
  assert(values.empty());
  assert(watches.empty());
  assert(unit_cls.empty());
  assert(long_red_cls.empty());
  assert(weights.empty());
  assert(sat_solution.empty());

  var_data.resize(n + 1);
  values.resize(n + 1, X_TRI);
  watches.resize(n + 1);
  lit_act.resize(n + 1, 0.0);
  lbd_helper.resize(n+1, 0);
  if (weighted()) {
    sat_solution.resize(n+1);
    weights.resize(2*(n + 1));
    var_weights.resize(n + 1);
  }
  num_vars_set = true;
}

Clause* Counter::add_cl(const vector<Lit> &lits, bool red) {
  if (lits.empty()) {
    ok = false;
    return nullptr;
  }
  if (lits.size() == 1) {
    Lit const l = lits[0];
    assert(!exists_unit_cl_of(l.neg()) && "UNSAT is not dealt with");
    if (!exists_unit_cl_of(l)) {
      assert(val(l) == X_TRI);
      values[l] = T_TRI;
      values[l.neg()] = F_TRI;
      unit_cls.push_back(l);
      trail.push_back(l);
    }
    return nullptr;
  }

  if (lits.size() == 2) {
    add_bin_cl(lits[0], lits[1], red);
    return nullptr;
  }

  Clause* cl = alloc->new_cl(red, lits.size());
  std::copy(lits.begin(), lits.end(), cl->begin());
  attach_cl(alloc->get_offset(cl), lits);
  return cl;
}

bool Counter::filter_lits(const vector<Lit>& lits_orig, vector<Lit>& lits) const {
  for(const auto& l: lits_orig) {
    if (val(l) == T_TRI) return true;
    if (val(l) == X_TRI) lits.push_back(l);
  }
  return false;
}

bool Counter::add_irred_cl(const vector<Lit>& lits_orig) {
  if (!ok) return ok;
  if (!sat_solver->add_clause(ganak_to_cms_cl(lits_orig))) { ok = false; return ok; }

  vector<Lit> lits;
  if (filter_lits(lits_orig, lits)) return ok;
  assert(std::all_of(lits.begin(), lits.end(), [this](Lit l) {
    return l.var() <= nVars() && l.var() > 0;
  }));
  if (!remove_duplicates(lits)) return ok;

  stats.incorporateIrredClauseData(lits);
  Clause const* cl = add_cl(lits, false);
  if (cl) {
    auto off = alloc->get_offset(cl);
    long_irred_cls.push_back(off);
  }
  SLOW_DEBUG_DO(debug_irred_cls.push_back(lits));
  return ok;
}

bool Counter::add_red_cl(const vector<Lit>& lits_orig, int lbd) {
  vector<Lit> lits;
  if (filter_lits(lits_orig, lits)) return ok;
  assert(std::all_of(lits.begin(), lits.end(), [this](Lit l) {
    return l.var() <= nVars();
  }));
  if (!remove_duplicates(lits)) return ok;
  Clause* cl = add_cl(lits, true);
  if (cl) {
    auto off = alloc->get_offset(cl);
    long_red_cls.push_back(off);
    if (lbd == -1) lbd = lits.size();
    cl->lbd = lbd;
    assert(cl->red);
  }
  return ok;
}

void Counter::reactivate_comps_and_backtrack_trail([[maybe_unused]] bool check_ws) {
  debug_print("->reactivate and backtrack. Dec lev: " << dec_level() << " top declevel sublev: " << var(decisions.top().var).sublevel <<  "...");
  auto jt = top_declevel_trail_begin();
  auto it = jt;
  const uint32_t keep_from = jt - trail.begin();
  int32_t off_by = 0;
  for (; it != trail.end(); it++) {
    debug_print("Backing up, checking lit: " << setw(5) << *it << " at: " << it-trail.begin());
    SLOW_DEBUG_DO(assert(it->var() != 0));
    const int32_t dl = var(*it).decision_level;
    assert(dl != -1);
    if (dl < dec_level()) {
      off_by++;
      var(*it).sublevel = jt - trail.begin();
      *jt++ = *it;
      debug_print("Backing up, setting: " << setw(5) << *it << " at lev: " << setw(4) << dl
          << " to sublev: " << var(*it).sublevel);
    } else {
      debug_print("Backing up, unsetting: " << std::right << setw(8) << *it
          << " lev: " << setw(4) << var(*it).decision_level
          << " ante was: " << var(*it).ante);
      if (sat_mode() && !order_heap.in_heap(it->var())) order_heap.insert(it->var());
      if (bce) bce->note_unset(it->var());
      unset_lit(*it);
    }
  }
  VERY_SLOW_DEBUG_DO(if (check_ws && !check_watchlists()) {
      print_trail(false, false);assert(false);});
  if (!sat_mode()) comp_manager->clean_remain_comps_of(decisions.top());
  stats.work_bt += trail.size() - keep_from;
  trail.resize(jt - trail.begin());
  if (bce) bce->backtrack(keep_from);
  if (dec_level() == 0) qhead = 0;
  else qhead = std::min<int32_t>(trail.size()-off_by, qhead);
  if (!sat_mode()) decisions.top().reset_remain_comps();
}

void Counter::set_lit_weight(Lit l, const FF& w) {
  if (l.var() >= opt_indep_support_end) {
    cerr << "ERROR: Trying to set weight of a variable that is not in the "
            "(optional) independent support. Var: "
         << l << " opt_indep_support_end: " << opt_indep_support_end << endl
         << "If you KNOW that ALL variables are fully determined by the projection set,"
         " you can give '--allindep 1', and then you can give weights to anything." << endl;
    exit(EXIT_FAILURE);
  }
  verb_print(2, "Setting weight of " << l << " to " << *w);
  weights[l.raw()] = w->dup();
  // --compile: the circuit must not depend on the weights, so a zero weight
  // must not strengthen the formula; unset_lit() multiplies the zero in instead.
  if (w->is_zero() && conf.compile_fname.empty()) {
    add_irred_cl({l.neg()});
    verb_print(3, "Weight is zero, adding clause: " << l.neg());
  }
}

void Counter::init_decision_stack() {
  decisions.clear();
  trail.clear();
  for(auto& val: values) val = X_TRI;
  qhead = 0;
  // initialize the stack to contain at least level zero
  decisions.push_back(StackLevel(
        1, // super comp
        2, //comp stack offset
        true, tstamp, fg)); // root level 0 is always indep: it accumulates the final total count

  // This is needed so the system later knows it's fully counted
  // since this is only a dummy.
  decisions.back().change_to_right_branch();
}

string Counter::lit_val_str(Lit lit) const {
  if (values[lit] == F_TRI) return "FALSE";
  if (values[lit] == T_TRI) return "TRUE";
  return "UNKN";
}

string Counter::val_to_str(const TriValue& tri) {
  if (tri == F_TRI) return "FALSE";
  if (tri == T_TRI) return "TRUE";
  return "UNKN";
}

void Counter::print_cls_stats() const {
  auto count_tri = [this](const vector<ClauseOfs>& offs) {
    return std::count_if(offs.begin(), offs.end(),
        [this](ClauseOfs off){ return alloc->ptr(off)->size() == 3; });
  };
  const uint32_t num_tri_irred_cls = count_tri(long_irred_cls);
  const uint32_t num_tri_red_cls   = count_tri(long_red_cls);
  uint32_t num_bin_red_cls = 0;
  uint32_t num_bin_rred_cls = 0;
  for(const auto& ws: watches) {
    for(const auto& ws2: ws.binaries) {
      if (ws2.red()) num_bin_red_cls++;
      else num_bin_rred_cls++;
    }
  }

  verb_print(1, "Bin irred/red      " << setw(10) << num_bin_rred_cls/2 << " " << setw(10) << num_bin_red_cls/2);
  verb_print(1, "Long irred cls/tri " << setw(10) << long_irred_cls.size()-num_tri_irred_cls << " " << setw(10) << num_tri_irred_cls);
  verb_print(1, "Long red cls/tri   " << setw(10) << long_red_cls.size()-num_tri_red_cls << " " << setw(10) << num_tri_red_cls);

  // Cheap structure metrics of the formula the counter starts from, for
  // telling instance families apart
  vector<uint32_t> vocc(nVars()+1, 0);
  uint64_t long_lits = 0;
  uint32_t max_len = 0;
  for (const auto& off: long_irred_cls) {
    const Clause& cl = *alloc->ptr(off);
    long_lits += cl.sz;
    max_len = std::max(max_len, cl.sz);
    for (const Lit l : cl) vocc[l.var()]++;
  }
  for (uint32_t v = 1; v <= nVars(); v++) for (const bool sign : {false, true}) {
    const Lit l(v, sign);
    for (const auto& w : watches[l].binaries) if (!w.red() && l < w.lit()) { vocc[v]++; vocc[w.lit().var()]++; }
  }
  double sum = 0, sq = 0;
  uint32_t max_occ = 0, used = 0;
  for (uint32_t v = 1; v <= nVars(); v++) {
    if (vocc[v] == 0) continue;
    used++;
    sum += vocc[v];
    sq += (double)vocc[v]*vocc[v];
    max_occ = std::max(max_occ, vocc[v]);
  }
  const double mean = used ? sum/used : 0;
  const double cv = (used && mean > 0) ? std::sqrt(std::max(0.0, sq/used - mean*mean))/mean : 0;
  uint32_t nonunit_w = 0;
  if (weighted()) for (uint32_t v = 1; v < opt_indep_support_end; v++)
    if (!get_weight(Lit(v, false))->is_one() || !get_weight(Lit(v, true))->is_one()) nonunit_w++;
  const uint64_t nbin = num_bin_rred_cls/2;
  verb_print(1, "[formula] vars " << nVars() << " used " << used
    << " indep " << ((indep_support_end > 0) ? indep_support_end-1 : 0)
    << " optindep " << ((opt_indep_support_end > 0) ? opt_indep_support_end-1 : 0)
    << " | bin " << nbin << " long " << long_irred_cls.size() << " tri " << num_tri_irred_cls
    << " | avglong " << std::fixed << setprecision(2) << safe_div(long_lits, long_irred_cls.size())
    << " maxlong " << max_len
    << " | cls/var " << safe_div(nbin + long_irred_cls.size(), used)
    << " long/var " << safe_div(long_irred_cls.size(), used)
    << " binfrac " << safe_div(nbin, nbin + long_irred_cls.size())
    << " | occ avg " << mean << " max " << max_occ << " cv " << cv
    << " | weighted " << weighted() << " nonunitw " << nonunit_w);

  // Shape: lengths, Horn, polarity, binary-only vars, id locality, sampled
  // clustering of the primal graph, weight sizes
  std::map<uint32_t, uint64_t> len_hist;
  vector<uint32_t> npos(nVars()+1, 0), nneg(nVars()+1, 0);
  vector<uint8_t> in_long(nVars()+1, 0);
  vector<vector<uint32_t>> adj(nVars()+1);
  uint64_t horn = 0, ncls = 0, pairs = 0;
  double span = 0;
  constexpr uint64_t max_pairs = 2000000;
  auto add_cl = [&](const auto& lits) {
    ncls++;
    uint32_t p = 0, lo = UINT32_MAX, hi = 0;
    for (const Lit l : lits) {
      p += l.sign();
      (l.sign() ? npos : nneg)[l.var()]++;
      lo = std::min(lo, l.var());
      hi = std::max(hi, l.var());
    }
    horn += p <= 1;
    span += safe_div(hi - lo, used);
    if (lits.size() <= 32 && pairs < max_pairs)
      for (uint32_t i = 0; i < lits.size(); i++) for (uint32_t j = i+1; j < lits.size(); j++) {
        adj[lits[i].var()].push_back(lits[j].var());
        adj[lits[j].var()].push_back(lits[i].var());
        pairs++;
      }
  };
  for (const auto& off: long_irred_cls) {
    const Clause& cl = *alloc->ptr(off);
    len_hist[cl.sz]++;
    for (const Lit l : cl) in_long[l.var()] = 1;
    add_cl(vector<Lit>(cl.begin(), cl.end()));
  }
  for (uint32_t v = 1; v <= nVars(); v++) for (const bool sign : {false, true}) {
    const Lit l(v, sign);
    for (const auto& w : watches[l].binaries) if (!w.red() && l < w.lit()) add_cl(std::array<Lit, 2>{l, w.lit()});
  }
  uint64_t modal = 0;
  for (const auto& [len, cnt] : len_hist) modal = std::max(modal, cnt);
  double pol = 0;
  uint32_t bin_only = 0;
  for (uint32_t v = 1; v <= nVars(); v++) {
    if (vocc[v] == 0) continue;
    pol += safe_div(std::abs((int)npos[v] - (int)nneg[v]), npos[v] + nneg[v]);
    bin_only += !in_long[v];
  }
  uint64_t tri_tried = 0, tri_found = 0;
  if (pairs < max_pairs) {
    for (auto& a2 : adj) { std::sort(a2.begin(), a2.end()); a2.erase(std::unique(a2.begin(), a2.end()), a2.end()); }
    const uint32_t step = std::max<uint32_t>(1, nVars()/2000);
    for (uint32_t v = 1; v <= nVars(); v += step) {
      const auto& nb = adj[v];
      const uint32_t k = std::min<uint32_t>(nb.size(), 8);
      for (uint32_t i = 0; i < k; i++) for (uint32_t j = i+1; j < k; j++) {
        tri_tried++;
        tri_found += std::binary_search(adj[nb[i]].begin(), adj[nb[i]].end(), nb[j]);
      }
    }
  }
  double wbits = 0;
  uint32_t wn = 0, wnorm = 0;
  if (weighted()) for (uint32_t v = 1; v < opt_indep_support_end; v++) {
    const auto* a0 = dynamic_cast<const ArjunNS::FMpq*>(get_weight(Lit(v, false)).get());
    const auto* a1 = dynamic_cast<const ArjunNS::FMpq*>(get_weight(Lit(v, true)).get());
    if (!a0 || !a1) break;
    for (const auto* x : {a0, a1}) {
      wbits += (double)mpz_sizeinbase(x->val.get_num_mpz_t(), 2) + (double)mpz_sizeinbase(x->val.get_den_mpz_t(), 2);
      wn++;
    }
    wnorm += (a0->val + a1->val == 1);
  }
  verb_print(1, "[formula] shape modal-len-frac " << std::fixed << setprecision(2) << safe_div(modal, long_irred_cls.size())
    << " horn " << safe_div(horn, ncls)
    << " polarity " << safe_div(pol, used)
    << " bin-only-vars " << safe_div(bin_only, used)
    << " span " << safe_div(span, ncls)
    << " randomness " << cv*std::sqrt(mean)
    << " clustering " << (tri_tried ? std::to_string(safe_div(tri_found, tri_tried)).substr(0, 4) : std::string("-"))
    << " | weight bits " << (wn ? safe_div(wbits, wn) : 0.0)
    << " normalized " << (weighted() ? safe_div(wnorm, wn/2) : 0.0));
}


