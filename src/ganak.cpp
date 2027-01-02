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

#include "ganak.hpp"
#include "common.hpp"
#include "outer_counter.hpp"
#include "compiler.hpp"
#include "proof/unicert.hpp"
#include <algorithm>
#include <numeric>
#include <set>
#include <utility>

using namespace GanakInt;

struct CDat {
  CounterConfiguration conf;
  std::unique_ptr<CMSat::FieldGen> fg;
  set<uint32_t> indeps;
  set<uint32_t> opt_indeps;
  map<GanakInt::Lit, FF> lit_weights;
  uint32_t nvars = 0;
  vector<vector<GanakInt::Lit>> irred_cls;
  vector<std::pair<vector<GanakInt::Lit>, uint32_t>> red_cls;
  bool print_indep_distrib = false;
  bool is_approximate = false;
  uint64_t max_num_cache_lookups = 0;
  uint64_t max_cache_elems = 0;
};

static vector<vector<uint32_t>> find_disconnected(const CDat& dat);

DLL_PUBLIC Ganak::Ganak(CounterConfiguration& conf, FG& fg) :
    cdat(std::make_unique<CDat>()) {
  cdat->conf = conf;
  cdat->fg = fg->dup();
}

DLL_PUBLIC Ganak::~Ganak() = default;

DLL_PUBLIC FF Ganak::count(uint8_t bits_jobs, int num_threads, bool debug_threads) {
  auto cnt = cdat->fg->one();

  // d-DNNF: run one counter over the whole formula (original var numbering) so the
  // circuit is one self-contained file. The bag-splitting path below would renumber
  // vars per bag and overwrite the file each bag. Internal component analysis still
  // decomposes disconnected parts, so the count is unchanged.
  // --unicert counts the bags as without it. Each bag's counter logs in the numbering of the certificate's problem (through its own
  // compile_lit_map and lrat_input_ids), and the root of the certificate is their product, see unicert_root_of_bags(). That needs the
  // ID of each clause; with an empty clause the count is 0 anyway
  UniCert* const uni = cdat->conf.unicert;
  const bool has_empty = std::any_of(cdat->irred_cls.begin(), cdat->irred_cls.end(), [](const auto& cl) { return cl.empty(); });
  const bool uni_bags = uni && !has_empty && cdat->conf.lrat_input_ids.size() == cdat->irred_cls.size()
    && cdat->conf.compile_lit_map.size() == cdat->nvars;
  if (uni && !uni_bags && !has_empty && cdat->conf.verb)
    cout << "c o [unicert] the clauses or variables of the search are not known one by one: no bags" << endl;
  if (cdat->conf.compiling() && !uni_bags) {
    OuterCounter out_cnt(cdat->conf, cdat->fg->dup());
    out_cnt.new_vars(cdat->nvars);
    out_cnt.set_indep_support(cdat->indeps);
    out_cnt.set_optional_indep_support(cdat->opt_indeps);
    for (const auto& w : cdat->lit_weights) out_cnt.set_lit_weight(w.first, w.second);
    for (const auto& cl : cdat->irred_cls) out_cnt.add_irred_cl(cl);
    for (const auto& p : cdat->red_cls) out_cnt.add_red_cl(p.first, p.second);
    auto ret = out_cnt.count(bits_jobs, 1, debug_threads);
    cdat->is_approximate |= out_cnt.get_is_approximate();
    cdat->max_num_cache_lookups = std::max(cdat->max_num_cache_lookups, out_cnt.get_num_cache_lookups());
    cdat->max_cache_elems = std::max(cdat->max_cache_elems, out_cnt.get_max_cache_elems());
    return ret;
  }

  // Check for empty clause
  if (has_empty) {
    if (cdat->conf.verb) cout << "c o empty clause in formula, count = 0" << endl;
    if (cdat->conf.verb) cout << "c o intermediate count: " << *cdat->fg->zero() << endl;
    return cdat->fg->zero();
  }

  auto bags = find_disconnected(*cdat);
  vector<int32_t> var_to_bag(cdat->nvars+1, -1);
  for(uint32_t i = 0; i < bags.size(); i++) {
    for(const auto& v: bags[i]) {
      assert(v < cdat->nvars+1);
      assert(v > 0);
      assert(var_to_bag[v] == -1);
      var_to_bag[v] = i;
    }
  }
  vector<vector<vector<GanakInt::Lit>>> bag_to_irred_cls(bags.size());
  vector<vector<std::pair<vector<GanakInt::Lit>, uint32_t>>> bag_to_red_cls(bags.size());
  vector<vector<uint32_t>> bag_to_irred_idx(uni_bags ? bags.size() : 0);  // --unicert: their places in irred_cls
  for(uint32_t k = 0; k < cdat->irred_cls.size(); k++) {
    const auto& cl = cdat->irred_cls[k];
    assert(!cl.empty() && "We filtered out empty clauses above");
    const int b = var_to_bag[cl[0].var()];
    bag_to_irred_cls[b].push_back(cl);
    if (uni_bags) bag_to_irred_idx[b].push_back(k);
  }
  for(const auto& cl_p: cdat->red_cls) {
    assert(!cl_p.first.empty());
    const int b = var_to_bag[cl_p.first[0].var()];
    // Check all literals belong to the same bag (red clause doesn't bridge components)
    const bool ok = std::all_of(cl_p.first.begin(), cl_p.first.end(),
      [&](const auto& l) { return var_to_bag[l.var()] == b; });
    if (ok) bag_to_red_cls[b].push_back(cl_p);
  }

  // --unicert: what is in the numbering of the whole search stays here, so that each bag's conf is small
  CounterConfiguration whole;
  auto keep_whole = [&](CounterConfiguration& from, CounterConfiguration& to) {
    to.compile_lit_map = std::move(from.compile_lit_map);
    to.compile_proj = std::move(from.compile_proj);
    to.lrat_input_ids = std::move(from.lrat_input_ids);
    to.lrat_unit_ids = std::move(from.lrat_unit_ids);
    to.lrat_equiv_ids = std::move(from.lrat_equiv_ids);
    to.compile_defs = std::move(from.compile_defs);
    to.compile_def_nodes = std::move(from.compile_def_nodes);
    to.compile_root_units = std::move(from.compile_root_units);
    to.compile_root_free = std::move(from.compile_root_free);
    to.compile_meta = std::move(from.compile_meta);
  };
  if (uni_bags) keep_whole(cdat->conf, whole);
  vector<GanakInt::Lit> uni_chosen;  // --unicert: how the bags that are not counted are set

  uint32_t cls_added = 0;
  uint64_t work = 0; // all components share the work limit
  for(uint32_t i = 0; i < bags.size(); i++) {
    const auto& bag = bags[i];
    CDat sub_c;
    sub_c.conf = cdat->conf;
    if (cdat->conf.work_limit) {
      if (work >= cdat->conf.work_limit) throw GanakInt::WorkLimitReached{};
      sub_c.conf.work_limit = cdat->conf.work_limit - work;
    }
    sub_c.fg = cdat->fg->dup();
    assert(std::is_sorted(bag.begin(), bag.end()));

    // Assign var numbers: indeps first (1..k), then opt_indeps (k+1..k+m), then rest
    vector<int> var_map(cdat->nvars+1, -1);
    sub_c.nvars = bag.size();
    uint32_t next_num = 1;
    for(const auto& v: bag) if (cdat->indeps.count(v)) var_map[v] = next_num++;
    for(const auto& v: bag) if (!cdat->indeps.count(v) && cdat->opt_indeps.count(v)) var_map[v] = next_num++;
    for(const auto& v: bag) if (!cdat->indeps.count(v) && !cdat->opt_indeps.count(v)) var_map[v] = next_num++;
    for(const auto& v: bag) {
      if (cdat->indeps.count(v)) sub_c.indeps.insert(var_map[v]);
      if (cdat->opt_indeps.count(v)) sub_c.opt_indeps.insert(var_map[v]);
      if (auto it = cdat->lit_weights.find(GanakInt::Lit(v, false)); it != cdat->lit_weights.end())
        sub_c.lit_weights[GanakInt::Lit(var_map[v], false)] = it->second->dup();
      if (auto it = cdat->lit_weights.find(GanakInt::Lit(v, true)); it != cdat->lit_weights.end())
        sub_c.lit_weights[GanakInt::Lit(var_map[v], true)] = it->second->dup();
    }

    // remap clauses
    auto remap_clause = [&](const vector<GanakInt::Lit>& cl) {
      vector<GanakInt::Lit> new_cl;
      new_cl.reserve(cl.size());
      std::ranges::transform(cl, std::back_inserter(new_cl), [&](const auto& l) {
        assert(var_map[l.var()] != -1);
        assert(var_map[l.var()] < (int)sub_c.nvars + 1);
        return GanakInt::Lit(var_map[l.var()], l.sign());
      });
      return new_cl;
    };
    for(const auto& cl: bag_to_irred_cls[i]) sub_c.irred_cls.emplace_back(remap_clause(cl));
    for(const auto& cl: bag_to_red_cls[i]) sub_c.red_cls.emplace_back(remap_clause(cl.first), cl.second);
    cls_added += sub_c.irred_cls.size();

    // set up counter
    if (cdat->conf.verb >= 2)
      cout << "c o Counting component with " << sub_c.nvars << " vars, "
        << sub_c.irred_cls.size() << " irredundant clauses, "
        << sub_c.red_cls.size() << " redundant clauses, "
        << sub_c.indeps.size() << " independent vars, "
        << sub_c.opt_indeps.size() << " optional independent vars" << endl;

    if (sub_c.indeps.empty()) sub_c.conf.verb = 0;
    if (sub_c.indeps.empty() && sub_c.irred_cls.empty()) {
      if (uni_bags) for (const auto v : bag) uni_chosen.emplace_back(v, true);
      continue;
    }
    if (sub_c.indeps.empty() && sub_c.irred_cls.size() < 10) {
      assert(!sub_c.irred_cls.empty());
      const auto& one = sub_c.irred_cls[0];
      assert(!one.empty());
      if (std::all_of(sub_c.irred_cls.begin() + 1, sub_c.irred_cls.end(),
          [&](const auto& cl) { return cl == one; })) {
        // Its first literal makes the clause true
        if (uni_bags) {
          const GanakInt::Lit t = bag_to_irred_cls[i][0][0];
          uni_chosen.push_back(t);
          for (const auto v : bag) if (v != t.var()) uni_chosen.emplace_back(v, true);
        }
        continue;
      }
    }
    if (uni_bags) {
      // Its counter logs in the numbering of the whole search
      auto& c = sub_c.conf;
      c.unicert_bag = true;
      c.compile_lit_map.assign(sub_c.nvars, {});
      for (const auto v : bag) {
        const auto& m = whole.compile_lit_map.at(v - 1);
        c.compile_lit_map[var_map[v] - 1] = m;
        for (size_t k = 1; k < m.size(); k++) for (const int x : {m[k], -m[k]})
          if (const auto it = whole.lrat_equiv_ids.find(x); it != whole.lrat_equiv_ids.end()) c.lrat_equiv_ids.insert(*it);
      }
      for (const auto k : bag_to_irred_idx[i]) c.lrat_input_ids.push_back(whole.lrat_input_ids[k]);
    }

    // run counter
    OuterCounter out_cnt(sub_c.conf, sub_c.fg->dup());
    out_cnt.new_vars(sub_c.nvars);
    out_cnt.set_indep_support(sub_c.indeps);
    out_cnt.set_optional_indep_support(sub_c.opt_indeps);
    for(const auto& w: sub_c.lit_weights) out_cnt.set_lit_weight(w.first, w.second);
    for(const auto& cl: sub_c.irred_cls) out_cnt.add_irred_cl(cl);
    for(const auto& p: sub_c.red_cls) out_cnt.add_red_cl(p.first, p.second);
    if (sub_c.conf.verb && cdat->print_indep_distrib) out_cnt.print_indep_distrib();
    auto ret = out_cnt.count(bits_jobs, num_threads, debug_threads);
    work += out_cnt.get_search_work();
    *cnt *= *ret;
    if (sub_c.conf.verb) cout << "c o intermediate count: " << *ret << endl;
    cdat->is_approximate |= out_cnt.get_is_approximate();
    cdat->max_num_cache_lookups = std::max(cdat->max_num_cache_lookups, out_cnt.get_num_cache_lookups());
    cdat->max_cache_elems = std::max(cdat->max_cache_elems, out_cnt.get_max_cache_elems());
    if (cnt->is_zero()) break;
  }
  assert(cls_added == cdat->irred_cls.size()  || cnt->is_zero()); // either early-exit or we went through all components
  if (uni_bags) {
    keep_whole(whole, cdat->conf);
    // A bag without models has written the certificate: the empty clause
    if (!cnt->is_zero()) unicert_root_of_bags(cdat->conf, uni_chosen);
  }
  return cnt;
}

/* DLL_PUBLIC void Ganak::set_generators(const std::vector<std::map<GanakInt::Lit, GanakInt::Lit>>& _gens) { */
/*   CDat* c = (CDat*)cdat; */
/*   cdat->set_generators(_gens); */
/* } */
DLL_PUBLIC void Ganak::set_indep_support(const std::set<uint32_t>& indeps) {
  for(const auto& v: indeps) {
    if (v > cdat->nvars) {
      cerr << "ERROR: setting independent support variable " << v
           << " larger than number of variables: " << cdat->nvars << endl;
      release_assert(false);
    }
  }
  cdat->indeps = indeps;
}
DLL_PUBLIC bool Ganak::add_red_cl(const std::vector<GanakInt::Lit>& lits, int lbd) {
  cdat->red_cls.emplace_back(lits, (uint32_t)lbd);
  return true;
}
DLL_PUBLIC bool Ganak::get_is_approximate() const {
  return cdat->is_approximate;
}
DLL_PUBLIC bool Ganak::add_irred_cl(const std::vector<GanakInt::Lit>& lits) {
  cdat->irred_cls.push_back(lits);
  return true;
}
DLL_PUBLIC void Ganak::set_optional_indep_support(const std::set<uint32_t>& indeps) {
  for(const auto& v: indeps) {
    if (v > cdat->nvars) {
      cerr << "ERROR: setting optional independent support variable " << v
           << " larger than number of variables: " << cdat->nvars << endl;
      release_assert(false);
    }
  }
  cdat->opt_indeps = indeps;
}
DLL_PUBLIC void Ganak::set_lit_weight(const GanakInt::Lit l, const FF& w) {
  if (cdat->opt_indeps.count(l.var()) == 0 && cdat->indeps.count(l.var()) == 0) {
    cerr << "ERROR: setting weight for literal " << (l.sign() ? "" : "-") << l.var()
         << " which is not in independent or optional independent support" << endl;
    release_assert(false);
  }
  cdat->lit_weights[l] = w->dup();
}
DLL_PUBLIC void Ganak::new_vars(const uint32_t n) {
  assert(cdat->nvars == 0);
  cdat->nvars = n;
}
DLL_PUBLIC void Ganak::print_indep_distrib() const {
  cdat->print_indep_distrib = true;
}

DLL_PUBLIC uint64_t Ganak::get_num_cache_lookups() const {
  return cdat->max_num_cache_lookups;
}

DLL_PUBLIC uint64_t Ganak::get_max_cache_elems() const {
  return cdat->max_cache_elems;
}

vector<vector<uint32_t>> find_disconnected(const CDat& dat) {
  vector<int> var_to_bag(dat.nvars+1, -1);
  map<int, vector<int>> bag_to_vars;
  int bag_id = 0;
  set<int> bags;

  auto move_to_bag = [&](int bid, int v) {
    if (var_to_bag[v] == bid) return;
    if (var_to_bag[v] == -1) {
      var_to_bag[v] = bid;
      bag_to_vars[bid].push_back(v);
      return;
    }
    assert (var_to_bag[v] != bid);
    int const old_bid = var_to_bag[v];
    for(const auto& vv: bag_to_vars[old_bid]) var_to_bag[vv] = bid;
    bag_to_vars[bid].insert(bag_to_vars[bid].end(), bag_to_vars[old_bid].begin(), bag_to_vars[old_bid].end());
    bag_to_vars.erase(old_bid);
    bags.erase(old_bid);
  };

  for(const auto& cl: dat.irred_cls) {
    assert(!cl.empty() && "We filtered out empty clauses above");
    set<int> vars_in_cl;
    for(const auto& l: cl) vars_in_cl.insert(l.var());

    auto it = std::find_if(vars_in_cl.begin(), vars_in_cl.end(),
        [&](int v) { return var_to_bag[v] != -1; });
    if (it != vars_in_cl.end()) {
      int const bid = var_to_bag[*it];
      for(const auto& vv: vars_in_cl) move_to_bag(bid, vv);
    } else {
      bag_to_vars[bag_id] = {};
      for(const auto& v: vars_in_cl) {
        var_to_bag[v] = bag_id;
        bag_to_vars[bag_id].push_back(v);
      }
      bags.insert(bag_id);
      bag_id++;
    }
  }
  for(uint32_t i = 1; i <= dat.nvars; i++) {
    if (var_to_bag[i] == -1) {
      bag_to_vars[bag_id] = {(int)i};
      var_to_bag[i] = bag_id;
      bags.insert(bag_id);
      bag_id++;
    }
  }

  vector<vector<uint32_t>> res;
  res.reserve(bags.size());
  for(const auto& b: bags) {
    /* cout << "c Found bag " << b << " with vars: "; */
    /* for(const auto& v: bag_to_vars[b]) cout << v << " "; */
    /* cout << endl; */
    const auto& bvars = bag_to_vars[b];
    res.emplace_back(bvars.begin(), bvars.end());
  }

  // Check
  uint32_t const total_vars = std::accumulate(bags.begin(), bags.end(), 0u,
      [&](uint32_t acc, const auto& b) { return acc + bag_to_vars[b].size(); });
  /* cout << "c Found " << bags.size() << " bags with total vars: " << total_vars << endl; */
  /* cout << "c Total vars in formula: " << dat.nvars << endl; */
  vector<int> count_vars(dat.nvars+1, 0);
  for(const auto& b: bags) {
    assert(!bag_to_vars[b].empty());
    for(const auto& v: bag_to_vars[b]) count_vars[v]++;
  }
  for(uint32_t i = 1; i <= dat.nvars; i++) {
    if (count_vars[i] != 1) {
      cout << "c ERROR: var " << i << " occurs in " << count_vars[i] << " bags" << endl;
      cout << "var_to_bag[" << i << "] = " << var_to_bag[i] << endl;
      assert(false);
    }
  }
  assert(total_vars == dat.nvars);

  if (dat.conf.verb >= 1) cout << "c o Found " << bags.size() << " disconnected component(s)" << endl;
  for(auto& b: res) std::sort(b.begin(), b.end());
  return res;
}

/* auto run_breakid(const ArjunNS::SimplifiedCNF& cnf) { */
/*   double my_time = cpu_time(); */
/*   vector<map<Lit, Lit>> generators; */
/*   BID::BreakID breakid; */
/*   /1* breakid.set_useMatrixDetection(conf.useMatrixDetection); *1/ */
/*   /1* breakid.set_useFullTranslation(conf.useFullTranslation); *1/ */
/*   breakid.set_verbosity(0); */
/*   breakid.start_dynamic_cnf(cnf.nVars()); */
/*   for(const auto& cl: cnf.clauses) { */
/*     breakid.add_clause((BID::BLit*)cl.data(), cl.size()); */
/*   } */
/*   breakid.set_steps_lim(4000); */
/*   breakid.end_dynamic_cnf(); */
/*   verb_print(1, "[breakid] Num generators: " << breakid.get_num_generators()); */
/*   breakid.detect_subgroups(); */
/*   if (conf.verb >= 1) breakid.print_generators(std::cout, "c o "); */
/*   vector<unordered_map<BID::BLit, BID::BLit> > orig_gen; */
/*   breakid.get_perms(&orig_gen); */
/*   for(const auto& m: orig_gen) { */
/*     map<Lit, Lit> gen; */
/*     for(const auto& gp: m) { */
/*       gen[Lit(gp.first.var()+1, gp.first.sign())] = Lit(gp.second.var()+1, gp.second.sign()); */
/*       if (conf.verb >= 2) cout << "c o " << gp.first << " -> " << gp.second << endl; */
/*     } */
/*     generators.push_back(gen); */
/*   } */
/*   verb_print(1, "[breakid] T: " << (cpu_time()-my_time)); */
/*   return generators; */
/* } */

