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

#include "comp_analyzer.hpp"
#include "common.hpp"
#include "counter.hpp"
#include "clauseallocator.hpp"
#include "cryptominisat5/solvertypesmini.h"
#include "structures.hpp"
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <iomanip>
#include <unordered_map>
#include <unordered_set>

using namespace GanakInt;

// Build occurrence lists for the irredundant input after preprocessing.
void CompAnalyzer::initialize(
    const LiteralIndexedVector<LitWatchList> & watches, // binary clauses
    ClauseAllocator const* alloc, const vector<ClauseOfs>& _long_irred_cls) // longer-than-2-long clauses
{
  max_var = watches.end_lit().var() - 1;
  comp_vars.reserve(max_var + 1);
  var_freq_scores.resize(max_var + 1, 0);
  const uint32_t n = max_var+1;

  debug_print(COLBLBACK "Building occ list in CompAnalyzer::initialize...");

  auto mysorter = [&] (ClauseOfs a1, ClauseOfs b1) {
    const Clause& a = *alloc->ptr(a1);
    const Clause& b = *alloc->ptr(b1);
    return a.size() < b.size();
  };
  auto long_irred_cls = _long_irred_cls;
  std::sort(long_irred_cls.begin(), long_irred_cls.end(), mysorter);
  if (conf.certifying()) cls_by_id = long_irred_cls;

  const bool keep_literals = conf.frontier_states > 0 || conf.grouped_sweep || conf.do_buddy
    || conf.compile_states > 0;
  // --unicert writes the blocked clauses back with the library bce, d-DNNF compilation cannot
  const bool bce_enabled = conf.do_bce && (!conf.compiling() || conf.unicert);
  // Only a variable outside both support sets can block a clause.
  // With no such variables BCE would build all its tables then discard them.
  const bool use_bce = bce_enabled && counter->get_opt_indep_support_end() <= max_var;
  BCE::Clauses bce_cls;
  if (use_bce) {
    bce_cls.reserve(long_irred_cls.size() + 1);
    bce_cls.emplace_back(); // clause IDs start at one
  }
  max_clid = 1;
  max_tri_clid = 1;
  vector<vector<ClData>> unif_occ_long(n);
  long_clauses_data.clear();
  long_clauses_data.push_back(SENTINEL_LIT);
  ternaries.clear();
  long_offsets.clear();
  for (const auto& off : long_irred_cls) {
    const Clause& cl = *alloc->ptr(off);
    assert(cl.size() > 2);
    // The allocator is stable until init_bce returns.
    if (use_bce) bce_cls.emplace_back(cl.begin(), cl.size());
    if (cl.size() > 3) {
      const uint32_t long_cl_off = long_clauses_data.size();
      if (keep_literals) long_offsets.push_back(long_cl_off);
      Lit const blk_lit = cl[cl.size()/2];
      for(const auto&l: cl) long_clauses_data.push_back(l);
      long_clauses_data.push_back(SENTINEL_LIT);

      for(const auto& l: cl) {
        const uint32_t var = l.var();
        assert(var < n);
        ClData d;
        d.id = max_clid;
        d.blk_lit = blk_lit;
        d.off = long_cl_off;
        unif_occ_long[var].push_back(d);
      }
    } else {
      assert(cl.size() == 3);
      if (keep_literals) ternaries.push_back({cl[0], cl[1], cl[2]});
      for(const auto& l: cl) {
        uint32_t at = 0;
        Lit lits[2];
        for(const auto&l2: cl) if (l.var() != l2.var()) lits[at++] = l2;
        assert(at == 2);
        ClData d;
        d.id = max_clid;
        d.blk_lit = lits[0];
        d.off = lits[1].raw();
        unif_occ_long[l.var()].push_back(d);
      }
      assert(max_tri_clid == max_clid && "it's sorted by clause size!");
      max_tri_clid++;
    }
    max_clid++;
  }
  if (keep_literals) long_offsets.push_back(long_clauses_data.size());
  debug_print(COLBLBACK "Built occ list in CompAnalyzer::initialize.");

  archetype.init_data(max_var, max_clid);
  debug_print(COLBLBACK "Building unified link list in CompAnalyzer::initialize...");


  // data for binary clauses
  vector<vector<uint32_t>> unif_occ_bin(n);
  size_t binary_occurrences = 0;
  for (uint32_t v = 1; v < n; v++) {
    auto& neighbors = unif_occ_bin[v];
    for(bool const sign : {false, true}) {
      for (const auto& bincl: watches[Lit(v, sign)].binaries) {
        if (bincl.irred()) neighbors.push_back(bincl.lit().var());
      }
    }
    // Opposite signs on the same variable give the same graph neighbor.
    binary_occurrences += neighbors.size();
    std::sort(neighbors.begin(), neighbors.end());
    neighbors.erase(std::unique(neighbors.begin(), neighbors.end()), neighbors.end());
  }

  if (bce_enabled) {
    const auto s = use_bce ? init_bce(watches, unif_occ_bin, bce_cls) : BCEStats{};
    verb_print(1, "[bce] blk vars from: " << counter->get_opt_indep_support_end()
        << " cls: " << long_irred_cls.size() + binary_occurrences / 2
        << " bins: " << binary_occurrences / 2
        << " triples: " << s.triples << " cand entries: " << s.cand_entries
        << " tracked cls: " << s.rel_cls
        << " skipped lits: " << s.skipped_lits << " T: " << s.init_time);
  }

  // fill holder
  assert(unif_occ_bin.size() == unif_occ_long.size());
  assert(unif_occ_bin.size() == n);

  using Lists = OccurrenceLists;
  const size_t header_size = size_t(Lists::Stride) * n;
  size_t const total_sz = header_size
    + std::accumulate(unif_occ_long.begin(), unif_occ_long.end(), size_t{0},
        [](size_t acc, const auto& u) { return acc + u.size() * (sizeof(ClData)/sizeof(uint32_t)); })
    + std::accumulate(unif_occ_bin.begin(), unif_occ_bin.end(), size_t{0},
        [](size_t acc, const auto& u) { return acc + u.size(); });
  holder.data = std::make_unique<uint32_t[]>(total_sz);
  uint32_t* const data = holder.data.get();
  uint32_t* data_start = data + header_size;

  for(uint32_t v = 0; v < n; v++) {
    // fill bins
    const auto& u_bins = unif_occ_bin[v];
    holder.slot(v, Lists::BinSize) = u_bins.size();
    uint32_t offs = data_start - data;
    holder.slot(v, Lists::BinStart) = offs;
    assert(offs <= total_sz);
    if (!u_bins.empty()) {
      memcpy(data_start, u_bins.data(), u_bins.size()*sizeof(uint32_t));
      data_start += u_bins.size();
    }

    // fill longs
    const auto& u_longs = unif_occ_long[v];
    holder.slot(v, Lists::OriginalLongSize) = u_longs.size();
    holder.size_long(v) = u_longs.size();
    offs = data_start - data;
    holder.slot(v, Lists::LongStart) = offs;
    assert(offs <= total_sz);
    if (!u_longs.empty()) {
      memcpy(data_start, u_longs.data(), u_longs.size()*sizeof(ClData));
      data_start += u_longs.size()*(sizeof(ClData)/sizeof(uint32_t));
    }
    holder.set_tstamp(v, 0);
    holder.set_lev(v, 0);
  }
  assert(data_start == data + total_sz);

  // check bins
  for(uint32_t v = 0; v < unif_occ_bin.size(); v++) {
    assert(unif_occ_bin[v].size() == holder.size_bin(v));
    assert(std::equal(unif_occ_bin[v].begin(), unif_occ_bin[v].end(), holder.begin_bin(v)));
  }

  // check longs
  for(uint32_t v = 0; v < unif_occ_long.size(); v++) {
    assert(unif_occ_long[v].size() == holder.size_long(v));
    assert(std::equal(unif_occ_long[v].begin(), unif_occ_long[v].end(), holder.begin_long(v)));
  }

  debug_print(COLBLBACK "Built unified link list in CompAnalyzer::initialize.");
}

// returns true, iff the comp found is non-trivial
bool CompAnalyzer::explore_comp(const uint32_t v, const uint32_t sup_comp_long_cls, const uint32_t sup_comp_bin_cls) {
  SLOW_DEBUG_DO(assert(archetype.var_unvisited_in_sup_comp(v)));
  record_comp(v, sup_comp_long_cls, sup_comp_bin_cls); // sets up the component that "v" is in

  if (comp_vars.size() == 1) {
    debug_print("in " <<  __FUNCTION__ << " with single var: " <<  v);
    if (v >= counter->get_indep_support_end()) {
      SLOW_DEBUG_DO(
        if (v < counter->get_opt_indep_support_end()) {
            counter->check_trail(true, true);
            counter->check_opt_sampling_determined();
            debug_print("This is a VERY interesting phenomenon."
               << " We MUST be in a situation where we are UNSAT, but the solver hasn't yet determined this"
               << " We simply multiply by one. It'll be all undone anyway, as unsat MUST be detected later");
            counter->check_current_state_unsat();
        }
      );
      archetype.stack_level().include_solution(counter->get_fg()->one());
      counter->get_compiler().free_proj_var(v);
    } else {
      if (counter->weighted()) archetype.stack_level().include_solution(counter->get_weight(v));
      else archetype.stack_level().include_solution(counter->get_two());
      counter->get_compiler().free_var(v);
    }
    archetype.set_var_clear(v);
    return false;
  }
  return true;
}

BCEStats CompAnalyzer::init_bce(const LiteralIndexedVector<LitWatchList>& watches,
    const vector<vector<uint32_t>>& unif_occ_bin, BCE::Clauses& bce_cls) {
  const uint32_t n = max_var+1;
  std::unordered_map<uint64_t, uint32_t> pair_of;
  auto pkey = [](uint32_t a, uint32_t b) {
    if (a > b) std::swap(a, b);
    return ((uint64_t)a << 32) | b;
  };
  bin_pair_start.assign(n+1, 0);
  bin_pair_ids.clear();
  for (uint32_t v = 0; v < n; v++) {
    bin_pair_start[v] = bin_pair_ids.size();
    for (const auto& v2 : unif_occ_bin[v]) {
      auto it = pair_of.find(pkey(v, v2));
      uint32_t p;
      if (it == pair_of.end()) { p = pair_of.size(); pair_of[pkey(v, v2)] = p; }
      else p = it->second;
      bin_pair_ids.push_back(p);
    }
  }
  bin_pair_start[n] = bin_pair_ids.size();
  bin_pair_total.assign(pair_of.size(), 0);

  const uint32_t first_bin = bce_cls.size();
  vector<uint32_t> bin_pair;
  vector<std::array<Lit, 2>> binaries;
  for (uint32_t v = 1; v < n; v++) for (const bool sign : {false, true}) {
    const Lit l(v, sign);
    for (const auto& bincl : watches[l].binaries) {
      if (!bincl.irred() || !(l < bincl.lit())) continue;
      const uint32_t p = pair_of.at(pkey(v, bincl.lit().var()));
      bin_pair_total[p]++;
      bin_pair.push_back(p);
      binaries.push_back({l, bincl.lit()});
    }
  }

  // Form the binary views only after the backing vector stops growing.
  bce_cls.reserve(first_bin + binaries.size());
  for (const auto& pair : binaries) bce_cls.emplace_back(pair);
  // --unicert: each BCE clause is what is left of one clause of the certificate's problem
  std::vector<char> keep;
  if (conf.unicert) {
    bce_fid.assign(bce_cls.size(), 0);
    for (uint32_t id = 1; id < first_bin; id++) {
      const auto it = counter->uc_long_fid.find(cls_by_id.at(id - 1));
      if (it != counter->uc_long_fid.end()) bce_fid[id] = it->second;
    }
    std::unordered_map<uint64_t, size_t> used;
    for (size_t i = 0; i < binaries.size(); i++) {
      const uint64_t k = Counter::uc_bin_key(binaries[i][0], binaries[i][1]);
      const auto it = counter->uc_bin_fid.find(k);
      const size_t j = used[k]++;
      if (it != counter->uc_bin_fid.end() && j < it->second.size()) bce_fid[first_bin + i] = it->second[j];
    }
    if (!conf.bce_keep.empty()) {
      std::unordered_set<int64_t> no(conf.bce_keep.begin(), conf.bce_keep.end());
      keep.assign(bce_cls.size(), 0);
      for (size_t id = 1; id < bce_fid.size(); id++) keep[id] = bce_fid[id] != 0 && no.count(bce_fid[id] - 1);
    }
  }
  bce = std::make_unique<BCE>();
  bce->init(&values, max_var, counter->get_opt_indep_support_end(), bce_cls, first_bin,
      bin_pair, pair_of.size(), conf.bce_occ_lim, conf.bce_cand_lim, keep.empty() ? nullptr : &keep);
  const auto summary = bce->get_stats();
  if (bce->useless()) {
    bce.reset();
    bin_pair_ids.clear();
    bin_pair_start.clear();
    bin_pair_total.clear();
  } else {
    bce_st = bce->state();
    bce_pair_blocked = bce->pair_blocked_data();
    if (conf.unicert) bce->track(bce_cls);
  }
  return summary;
}

// Each variable knows the level it was visited at, and the stimestamp at the time
// Each level knows the HIGHEST stamp it has been seen
// When checking a var, we go to the level, see the stamp, if it's larger than the stamp of the var,
// we need to reset the size

// Create a component based on variable provided
void CompAnalyzer::record_comp(const uint32_t var, const uint32_t sup_comp_long_cls, const uint32_t sup_comp_bin_cls) {
  SLOW_DEBUG_DO(assert(is_unknown(var)));
  comp_vars.clear();
  comp_vars.push_back(var);
  archetype.set_var_visited(var);

  debug_print(COLWHT "We are NOW going through all binary/tri/long clauses "
      "recursively and put into search_stack_ all the variables that are connected to var: " << var);
  stats.comps_recorded++;

  uint64_t work = 0;
  for (uint32_t i = 0; i < comp_vars.size(); i++) {
    const auto v = comp_vars[i];
    SLOW_DEBUG_DO(assert(is_unknown(v)));
    analyze_verb(
      debug_print("-----------------------");
      debug_print("record v: " << v << " start");
      debug_print("holder.lev(v): " << holder.lev(v));
      debug_print("holder.tstamp(v): " << holder.tstamp(v));
      debug_print("counter->dec_level(): " << counter->dec_level());
      debug_print("counter->get_tstamp(holder.lev(v)): " << counter->get_tstamp(holder.lev(v)));
      counter->print_trail());

    bool reset = false;
    analyze_verb(debug_print("v: " << v << " holder.lev(v): " << holder.lev(v)
      << " holder.tstamp(v): " << holder.tstamp(v)
      << " counter->dec_lev(): " << counter->dec_level()
      << " counter->get_tstamp(holder.lev(v))): " << counter->get_tstamp(holder.lev(v))));
    if (holder.tstamp(v) < counter->get_tstamp(holder.lev(v))) {
      holder.size_long(v) = holder.orig_size_long(v);
      stats.comps_reset++;
      reset = true;
      analyze_verb(debug_print("analyze RESET"));
    } else {
      analyze_verb(debug_print("analyze NORESET"));
      stats.comps_non_reset++;
    }
    bool const update = (counter->last_dec_candidates > conf.analyze_cand_update) || reset;
    if (update) {
      holder.set_tstamp(v, counter->get_tstamp());
      holder.set_lev(v, counter->dec_level());
      analyze_verb(debug_print("analyze tstamp UPDATED. v: " << v << " holder.lev(v): " << holder.lev(v)
          << " holder.tstamp(v): " << holder.tstamp(v)));
    } else {
      analyze_verb(debug_print("analyze tstamp REMAIN. v: " << v << " holder.lev(v): " << holder.lev(v)
          << " holder.tstamp(v): " << holder.tstamp(v)));
    }

    // Stopping at the super comp's bin count is fine with BCE too: nothing blocked when the
    // super comp was analysed can be unblocked while we are inside it. SLOW_DEBUG traverses
    // all bins so the assert below checks exactly that.
#ifdef SLOW_DEBUG
    const bool all_bins = bce_st != nullptr;
#else
    constexpr bool all_bins = false;
#endif
    work++;
    if (all_bins || sup_comp_bin_cls != archetype.num_bin_cls) {
      const uint32_t* bins = holder.begin_bin(v);
      const uint32_t count = holder.size_bin(v);
      work += count;
      for (uint32_t j = 0; j < count; ++j) {
        const uint32_t v2 = bins[j];
        if (!is_unknown(v2) || (bce_st && !bin_pair_alive(v, j))) continue;
        manage_occ_of(v2);
        archetype.num_bin_cls++;
        bump_freq_score(v2);
        bump_freq_score(v);
      }
    }
    SLOW_DEBUG_DO(assert(archetype.num_bin_cls <= sup_comp_bin_cls));

    if (sup_comp_long_cls == archetype.num_long_cls) {
      // we have seen all long clauses
      continue;
    }

#ifdef SLOW_DEBUG
    {
      // Inactive occurrences must be satisfied. For ternaries, d.off
      // encodes a literal rather than an offset in the long clause pool.
      const ClData* longs = holder.begin_long(v);
      for (uint32_t j = holder.size_long(v); j < holder.orig_size_long(v); ++j) {
        const auto& d = longs[j];
        if (d.id < max_tri_clid) {
          assert(is_true(d.get_lit1()) || is_true(d.get_lit2()));
        } else {
          const Lit* lit = long_clauses_data.data() + d.off;
          while (*lit != SENTINEL_LIT && !is_true(*lit)) ++lit;
          assert(*lit != SENTINEL_LIT);
        }
      }
    }
#endif
    const uint32_t cls_before = archetype.num_long_cls;
    ClData* longs = holder.begin_long(v);
    ClData* longs_end = longs+holder.size_long(v);
    work += holder.size_long(v);
    while (longs != longs_end) {
      SLOW_DEBUG_DO(assert(archetype.num_long_cls <= sup_comp_long_cls));
      const ClData& d = *longs;
      if ((bce_st && (bce_st[d.id] & BCE::BLOCKED)) ||
          !archetype.clause_unvisited_in_sup_comp(d.id)) {
        ++longs;
        continue;
      }

      bool sat;
      if (d.id < max_tri_clid) {
        const Lit l1 = d.get_lit1(), l2 = d.get_lit2();
        sat = is_true(l1) || is_true(l2);
        if (!sat) {
          bump_freq_score(v);
          manage_occ_and_score_of(l1);
          manage_occ_and_score_of(l2);
        }
      } else {
        sat = is_true(d.blk_lit) || search_clause(d);
      }

      if (!sat) {
        archetype.set_clause_visited(d.id);
        archetype.num_long_cls++;
      } else {
        archetype.set_cl_clear(d.id);
        if (update) {
          analyze_verb(cout << "analyze remove SAT clause id: " << d.id << endl);
          std::swap(*longs, *--longs_end);
          holder.size_long(v)--;
          continue; // inspect the occurrence swapped into this position
        }
      }
      ++longs;
    }
    if (!update) drop_dead(v, archetype.num_long_cls - cls_before);
  }
  stats.work_ana += work;
  debug_print(COLWHT "-> Went through all bin/tri/long and now comp_vars is "
      << comp_vars.size() << " long");
}

// Without `update` satisfied clauses stay on the lists, and with it they only leave that of the var that is first to
// see them. If they are most of a list, drop them all: they stay satisfied until we go back below this level.
// Doing this for every list costs more than it saves.
void CompAnalyzer::drop_dead(const uint32_t v, const uint32_t num_new) {
  uint32_t size = holder.size_long(v);
  if (size < 16 || 4 * num_new > size) return;
  ClData* const longs = holder.begin_long(v);
  auto alive = [&](const ClData& d) {
    return archetype.clause_visited(d.id) || (bce_st && (bce_st[d.id] & BCE::BLOCKED));
  };
  if (2 * std::count_if(longs, longs + size, alive) > size) return;
  for (uint32_t i = 0; i < size;) {
    if (alive(longs[i])) i++;
    else std::swap(longs[i], longs[--size]);
  }
  holder.size_long(v) = size;
  holder.set_tstamp(v, counter->get_tstamp());
  holder.set_lev(v, counter->dec_level());
}

// There is exactly ONE of these
CompAnalyzer::CompAnalyzer(
    const LiteralIndexedVector<TriValue> & lit_values,
    Counter* _counter) :
      stats(_counter->get_stats()),
      values(lit_values),
      conf(_counter->get_conf()),
      counter(_counter)
{}
