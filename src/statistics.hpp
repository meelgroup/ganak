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

#include <cstdint>
#include <vector>
#include <gmpxx.h>

#include "counter_config.hpp"
#include <array>
#include <string>
#include "components/comp_cache_if.hpp"
#include "common.hpp"
#include "lit.hpp"

using std::vector;
using std::cout;
using std::endl;

namespace GanakInt {

class Counter;
class CompCacheIF;

class DataAndStatistics {
public:
  DataAndStatistics (const CounterConfiguration& _conf, const FG& _fg): conf(_conf), fg(_fg->dup()) {}
  const CounterConfiguration& conf;
  FG fg;
  uint64_t num_bin_red_cls = 0;

  // Cubes
  uint64_t num_cubes_orig = 0;
  uint64_t num_cubes_final = 0;
  uint64_t num_cubes_symm = 0;
  uint64_t cube_lit_extend = 0;
  uint64_t cube_lit_rem = 0;
  uint64_t cube_lit_flp = 0;
  uint64_t num_cubes_resolved = 0;

  // Clause db management
  uint64_t reduce_db = 0;
  uint32_t cls_deleted_since_compaction = 0;
  uint32_t cls_removed = 0;

  /// number of all decisions made
  uint64_t decisions = 0;

  // number of all conflicts occurred
  uint64_t conflicts = 0;
  uint64_t learnt_cls_added = 0;

  // number of clauses overall learned
  uint64_t uip_cls = 0;
  uint64_t final_cl_sz = 0;
  uint64_t uip_lits_ccmin = 0;
  uint64_t rem_lits_with_bins = 0;
  uint32_t rem_lits_tried = 0;

  uint64_t orig_uip_lits = 0;
  uint64_t last_restart_num_conflicts = 0;
  uint64_t last_restart_num_decisions = 0;
  uint32_t num_restarts = 0;
  uint64_t rst_unsat = 0; // the trail's decisions had no model: its UNSAT branch is cut instead
  uint64_t rst_skip_sat = 0; // the SAT call ran out of budget: no restart
  uint64_t rst_levels_undone = 0;
  double rst_time = 0;
  uint64_t bj_deferred = 0;
  uint64_t guard_calls = 0, guard_sat = 0, guard_undef = 0, guard_confl = 0, guard_dec = 0;
  uint64_t guard_on_windows = 0, guard_windows = 0, guard_switch_on = 0, guard_backoff = 0;
  // Decisions of the counting search (those of the SAT search are not in it),
  // and how many of them were made inside a branch later found UNSAT: the work
  // a SAT check of the branch would have saved. See Counter::guard_adapt()
  uint64_t count_dec = 0, unsat_dec = 0;

  // Vivification
  uint64_t vivif_tried = 0;
  uint64_t vivif_tried_cl = 0;
  uint64_t vivif_cl_minim = 0;
  uint64_t vivif_lit_rem = 0;
  uint64_t vivif_cl_rejected = 0;
  uint64_t vivif_unit_dropped = 0;
  uint64_t vivif_subs_red = 0;
  uint64_t vivif_subs_irred = 0;
  uint64_t vivif_subs_promoted = 0;

  // Toplevel probing
  uint64_t toplevel_probe_runs = 0;
  uint64_t toplevel_probe_fail = 0;
  uint64_t toplevel_bothprop_fail = 0;

  // On-the-fly strengthening (OTFS) and block-wise shrinking

  uint64_t shrink_tried = 0;
  uint64_t shrink_success = 0;
  uint64_t shrink_shrunken = 0;

  // Subsumption
  uint64_t subsume_runs = 0;
  uint64_t subsumed_bin_irred_cls = 0;
  uint64_t subsumed_bin_red_cls = 0;
  uint64_t subsumed_long_irred_cls = 0;
  uint64_t subsumed_long_red_cls = 0;

  // SAT solver stats
  uint64_t sat_called = 0;
  uint64_t sat_found_sat = 0;
  uint64_t sat_found_unsat = 0;
  uint64_t sat_conflicts = 0;
  uint64_t zero_sat_checks = 0;
  uint64_t zero_sat_unsat = 0;
  uint64_t sat_rst = 0;

  uint64_t buddy_called = 0;
  uint64_t buddy_counted = 0;
  uint64_t buddy_gave_up = 0;
  uint64_t buddy_declined = 0;
  uint64_t buddy_unsat = 0;
  uint64_t buddy_num_vars = 0;
  uint64_t buddy_num_bin_cls = 0;
  uint64_t buddy_num_long_cls = 0;
  uint64_t buddy_max_bin_cls = 0;
  uint64_t buddy_max_long_cls = 0;
  uint64_t buddy_max_num_vars = 0;
  double buddy_time = 0;
  double buddy_time_counted = 0;
  double buddy_time_gave_up = 0;
  uint64_t buddy_gc = 0;
  uint64_t buddy_proj_comps = 0;
  uint64_t buddy_quantified = 0;
  uint64_t buddy_bce_skipped = 0;
  uint64_t buddy_op_hit = 0;
  uint64_t buddy_op_miss = 0;
  uint64_t buddy_unique_hit = 0;
  uint64_t buddy_unique_miss = 0;
  double buddy_gc_time = 0;
  uint64_t buddy_bdd_nodes = 0; // final BDD sizes, counted comps only
  uint64_t buddy_max_bdd_nodes = 0;
  uint64_t buddy_max_table_used = 0; // nodes in use (live + garbage) right after a build
  uint64_t buddy_max_table_alloc = 0;
  // BuDDy work: operator cache misses, i.e. apply recursion steps that did work
  uint64_t buddy_work = 0;
  // Deterministic work counters, the BuDDy cost model's units
  uint64_t work_prop = 0;      // lits propagated
  uint64_t work_prop_cl = 0;   // long clauses dereferenced in propagation
  uint64_t work_ana = 0;       // vars, bin and long occurrences scanned by record_comp
  uint64_t work_comp = 0;      // vars + long cls of the comps made (packing, hashing)
  uint64_t work_setup = 0;     // vars + long cls of the super comps analysed
  uint64_t work_bt = 0;        // trail entries walked in backtracking
  uint64_t work_branch = 0;    // vars scanned by find_best_branch
  uint64_t work_bdd_produced = 0; // BuDDy nodes made
  uint64_t work_bdd_lits = 0;  // lits + vars collected for BuDDy (clause collection, gravity order)
  uint64_t work_bdd_fops = 0;  // field ops of BuDDy's field-valued count
  // field ops of branching: about one per cache lookup and two per decision
  uint64_t work_fops() const { return num_cache_look_ups + 2*decisions; }
  static constexpr int nwork = 13;
  using WorkVec = std::array<uint64_t, nwork>;
  static const char* work_name(int i) {
    static const char* n[nwork] = {"prop", "propcl", "ana", "comp", "setup", "bt", "branch",
      "confl", "bddop", "bddnode", "bddlits", "fops", "bddfops"};
    return n[i];
  }
  WorkVec work_vec() const {
    return {work_prop, work_prop_cl, work_ana, work_comp, work_setup, work_bt, work_branch,
      conflicts, buddy_work, work_bdd_produced, work_bdd_lits, work_fops(), work_bdd_fops};
  }
  uint64_t buddy_cut_skipped = 0;
  uint64_t buddy_cm_dpll = 0;
  uint64_t buddy_backoff_skipped = 0;

  // by size
  static constexpr int buddy_nbuckets = 8;
  static int buddy_bucket(uint32_t n) {
    return n < 6 ? 0 : n < 8 ? 1 : n < 12 ? 2 : n < 16 ? 3 : n < 24 ? 4 : n < 32 ? 5 : n < 48 ? 6 : 7;
  }
  static std::string buddy_bucket_name(int b) {
    static const char* names[8] = {"4-5", "6-7", "8-11", "12-15", "16-23", "24-31", "32-47", "48-61"};
    return names[b];
  }
  struct BuddyBucket {
    uint64_t seen = 0;            // comps of this size that reached the route choice
    uint64_t cm_dpll = 0;      // the cost model sent them to branching
    uint64_t called = 0;          // BuDDy tried
    uint64_t cut_skipped = 0;     // the order's cut width was too wide
    uint64_t counted = 0;
    uint64_t gave_up = 0;
    uint64_t long_cls = 0;        // of the called ones
    uint64_t cut_sum = 0;         // of the called ones
    uint64_t work = 0;            // BuDDy work, all calls
    uint64_t bdd_nodes = 0;
    double time = 0;
    uint64_t dpll_samples = 0;    // branched comps whose cost the cost model measured
    double dpll_work = 0;         // their total cost, in BuDDy work units
    double est_buddy = 0;        // the cost model's current estimates
    double est_dpll = 0;
    double est_giveup = 0;
    // for calibrating the costs offline: the work counters' deltas and the
    // time, summed over the branched comps sampled and over the BuDDy calls
    WorkVec dpll_w{}, buddy_w{};
    double dpll_time = 0;
  };
  std::array<BuddyBucket, buddy_nbuckets> buddy_b{};
  // counted comps by the order's cut width: 0-3, 4-7, ... 28+
  static constexpr int buddy_ncuts = 8;
  std::array<uint64_t, buddy_ncuts> buddy_cut_calls{};
  std::array<uint64_t, buddy_ncuts> buddy_cut_gave_up{};
  std::array<uint64_t, buddy_ncuts> buddy_cut_work{};
  void print_buddy() const;
  // 3 significant digits with K/M/G/T
  static std::string human(double x);
  static std::string human_time(double secs);

  /* cache statistics */
  uint64_t max_cache_size_bytes = 0;
  uint64_t lemma_bytes = 0; // --certify: of the cached circuit nodes
  uint64_t num_cache_hits = 0;
  uint64_t num_cache_dels = 0;
  uint64_t cache_inline_cnts = 0;
  uint64_t num_cache_look_ups = 0;
  uint64_t last_restart_num_cache_look_ups = 0;
  uint64_t sum_cache_hit_sizes = 0;
  uint64_t sum_cache_store_sizes = 0;

  // Components
  uint64_t comp_sorts = 0;
  uint64_t comp_sizes = 0;
  uint64_t comps_reset = 0;
  uint64_t comps_non_reset = 0;
  uint32_t comps_recorded = 0;
  uint64_t bce_blocked = 0;
  uint64_t bce_pops = 0;
  uint64_t bce_reproc = 0;
  uint64_t bce_moves = 0;
  double bce_init_time = 0;

  // Branching: how well does a decision (plus its propagation) cut the
  // component it was made in. One "split" is one component analysis of a
  // super-component, i.e. one side of a branch.
  uint64_t br_splits = 0; // component analyses
  uint64_t br_split_multi = 0; // ... that yielded >= 2 components
  uint64_t br_split_none = 0; // ... that yielded no component at all (all set/free)
  uint64_t br_split_comps = 0; // total components found (cache hit or miss)
  uint64_t br_split_sup_vars = 0; // sum of unknown vars in super comp before the decision
  uint64_t br_split_child_vars = 0; // sum of vars in all components found
  uint64_t br_split_largest_vars = 0; // sum of vars of the largest component found
  uint64_t br_split_hit_vars = 0; // sum of vars of the components that were cache hits
  // Same, but only for the splits near the top of the search (dec level <= 3)
  uint64_t br_top_splits = 0;
  uint64_t br_top_sup_vars = 0;
  uint64_t br_top_largest_vars = 0;

  // Branching: what picked the decision variable
  uint64_t br_decisions = 0; // decisions that went through score_parts_of()
  uint64_t br_cands = 0; // sum of candidate vars
  uint64_t br_td_decisions = 0; // decisions where the TD score was in use
  uint64_t br_td_ties = 0; // sum of candidates sharing the best TD score
  uint64_t br_td_obeyed = 0; // chosen var had the best TD score of the candidates
  uint64_t br_td_flat = 0; // all candidates had the same TD score: TD had no say
  uint64_t br_hc_decisions = 0; // same for the hyper-cut score
  uint64_t br_hc_obeyed = 0;
  uint64_t br_hc_flat = 0;
  double br_share_td = 0; // sum of the chosen var's score shares
  double br_share_hc = 0;
  double br_share_act = 0;
  double br_share_freq = 0;
  // decider: the score part that put the chosen var furthest ahead of the
  // runner-up, 0-3 = td/hc/act/freq, 4 = equal scores (the tie-breaker decided).
  // Bands by decision level: < 10, 10-49, >= 50. Only decisions with >= 2 candidates.
  uint64_t br_decider[3][5] = {};
  double br_decider_w[5] = {}; // weighted by the number of candidates
  uint64_t br_dec_band[3] = {};
  double br_margin[3] = {}; // sum of (best - runner-up)/best
  uint64_t br_dec_level_sum = 0; // sum of the decision levels of decisions

  uint64_t num_cached_comps = 0;
  uint64_t total_num_cached_comps = 0;
  uint64_t cache_pollutions_removed = 0;
  uint64_t cache_pollutions_called = 0;

  // Lookahead
  uint64_t lookaheads = 0;
  uint64_t lookahead_computes = 0;

  // the number of bytes occupied by all comps
  uint64_t sum_extra_bytes = 0;
  uint64_t cache_infra_bytes_mem_usage = 0;

  [[nodiscard]] bool cache_full(const uint64_t empty_size, uint64_t extra_will_be_added) const {
    return (cache_bytes_memory_usage() - empty_size + extra_will_be_added)
      >= max_cache_size_bytes;
  }

  [[nodiscard]] uint64_t cache_bytes_memory_usage() const {
    return cache_infra_bytes_mem_usage
           + sum_extra_bytes
           + lemma_bytes;
  }

  void incorporate_cache_store(const uint64_t& extra_bytes, const uint32_t comp_nvars) {
    sum_extra_bytes += extra_bytes;
    sum_cache_store_sizes += comp_nvars;
    num_cached_comps++;
    total_num_cached_comps++;
  }

  void incorporate_cache_erase(const uint64_t extra_bytes){
    sum_extra_bytes -= extra_bytes;
    num_cached_comps--;
  }

  void incorporate_cache_hit(const uint32_t comp_nvars){
    num_cache_hits++;
    sum_cache_hit_sizes += comp_nvars;
  }

  void print_short(const Counter* counter, const std::unique_ptr<CompCacheIF>& cache) const;
  static void print_short_formula_info(const Counter* counter);

  [[nodiscard]] double cache_miss_rate() const {
    if(num_cache_look_ups == 0) return 0.0;
    return static_cast<double>(num_cache_look_ups - num_cache_hits)
        / static_cast<double>(num_cache_look_ups);
  }

  [[nodiscard]] long double get_avg_cache_hit_size() const {
    if(num_cache_hits == 0) return 0.0L;
    return sum_cache_hit_sizes / static_cast<long double>(num_cache_hits);
  }

  [[nodiscard]] long double get_avg_cache_store_size() const {
    if(total_num_cached_comps == 0) return 0.0L;
    return sum_cache_store_sizes / static_cast<long double>(total_num_cached_comps);
  }
};

}
