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

#include "statistics.hpp"
#include "common.hpp"
#include "counter.hpp"
#include "time_mem.hpp"

#include <gmpxx.h>
#include <iostream>
#include <iomanip>

using std::setw;
using std::setprecision;

using namespace GanakInt;

void DataAndStatistics::print_buddy() const {
  verb_print(1, "[buddy] called/counted/gave up   "
    << setw(5) << buddy_called << " / " << setw(5) << buddy_counted << " / "
    << setw(5) << buddy_gave_up << " declined: " << buddy_declined
    << " unsat: " << buddy_unsat << " T: " << buddy_time
    << " T-counted: " << buddy_time_counted << " T-gave-up: " << buddy_time_gave_up);
  verb_print(1, "[buddy] avg num bin/long cls/vs  "
    << setw(5) << safe_div(buddy_num_bin_cls,buddy_counted) << " / "
    << setw(5) << safe_div(buddy_num_long_cls,buddy_counted) << " / "
    << setw(5) << safe_div(buddy_num_vars,buddy_counted));
  verb_print(1, "[buddy] max num bin/long cls/vs  "
    << setw(5) << buddy_max_bin_cls << " / "
    << setw(5) << buddy_max_long_cls << " / "
    << setw(5) << buddy_max_num_vars);
  verb_print(1, "[buddy] BDD nodes (verb >= 2) avg/max: " << safe_div(buddy_bdd_nodes, buddy_counted)
    << " / " << buddy_max_bdd_nodes << " table used max: " << buddy_max_table_used
    << " table alloc max: " << buddy_max_table_alloc
    << " GCs: " << buddy_gc << " GC T: " << buddy_gc_time);
  verb_print(1, "[buddy] comps with non-indep vars: " << buddy_proj_comps
    << " non-indep vars quantified early: " << buddy_quantified
    << " BCE-removed binaries skipped: " << buddy_bce_skipped);
  verb_print(1, "[buddy] op cache hit/miss: " << buddy_op_hit << " / " << buddy_op_miss
    << " hit%: " << 100.0*safe_div(buddy_op_hit, buddy_op_hit+buddy_op_miss)
    << " unique table hit/miss: " << buddy_unique_hit << " / " << buddy_unique_miss
    << " hit%: " << 100.0*safe_div(buddy_unique_hit, buddy_unique_hit+buddy_unique_miss));
  const char* names[buddy_nbuckets] = {" 4-7", "8-15", "16-31", "32-61"};
  for (int b = 0; b < buddy_nbuckets; b++) {
    if (buddy_b_called[b] + buddy_b_skipped[b] == 0) continue;
    verb_print(1, "[buddy] vars " << setw(5) << names[b]
      << " called: " << setw(9) << buddy_b_called[b]
      << " counted: " << setw(9) << buddy_b_counted[b]
      << " gave up: " << setw(8) << buddy_b_gave_up[b]
      << " skipped: " << setw(8) << buddy_b_skipped[b]
      << " avg long cls: " << setw(6) << setprecision(3) << safe_div(buddy_b_long_cls[b], buddy_b_called[b])
      << " avg BDD nodes: " << setw(8) << safe_div(buddy_b_bdd_nodes[b], buddy_b_counted[b])
      << " T: " << setw(8) << buddy_b_time[b]
      << " us/call: " << setw(7) << safe_div(1e6*buddy_b_time[b], (double)buddy_b_called[b]));
  }
}

void DataAndStatistics::print_short(const Counter* counter, const std::unique_ptr<CompCacheIF>& cache) const {
  verb_print(1, "total time so far: " << cpu_time());
  verb_print(1, "count time: " << cpu_time() - counter->get_start_time());
  verb_print(1, "decisions K                    "
    << std::left << setw(9) << decisions/1000
    << setw(16) << " -- Kdec/s: "
    << setprecision(2) << setw(9) << std::left << std::fixed
    << safe_div(decisions,(1000.0*(cpu_time()-counter->get_start_time())))
  );
  verb_print(1, "conflicts                      "
    << std::left << setw(9) << conflicts
    << "   " << std::left << setw(9)
    << setw(16) << " -- confl/s: "
    << setprecision(2) << setw(9) << std::left
    << safe_div(conflicts,((cpu_time()-counter->get_start_time())))
  );

  /* verb_print(1, "lits /rem lits ccmin           " */
  /*   << setw(9) << orig_uip_lits/uip_cls << " " */
  /*   << setw(9) << ccmin_uip_lits/uip_cls << " " */
  /* ); */

  verb_print(1, "rem lits triedK/rem lits remK  "
    << setw(9) << rem_lits_tried/1000 << " "
    << setw(9) << rem_lits_with_bins/1000 << " "
  );
  verb_print(1, "shrink tried/useful%/lits rem  "
    << setw(9) << shrink_tried << " "
    << setw(9) << setprecision(4) << safe_div(shrink_success*100.0, shrink_tried) << " "
    << setw(9) << shrink_shrunken << " "
  );

  verb_print(1, "avg clsz/rem lits avg/finalavg "
    << setw(9) << safe_div(orig_uip_lits,uip_cls) << " "
    << setw(9) << safe_div(uip_lits_ccmin,uip_cls) << " "
    << setw(9) << safe_div(final_cl_sz, uip_cls)
  );

  verb_print(1, "rdbs/low lbd/rem               "
    << setw(5) << reduce_db << " "
    << setw(6) << counter->get_num_low_lbds() << " "
    << setw(6) << cls_removed);
  verb_print(1, "looks/look-computes            "
    << lookaheads << "/" << lookahead_computes);

  verb_print(1, "sat call/sat/unsat/confl/rst  "
    << setw(5) << sat_called << " "
    << setw(5) << sat_found_sat << " "
    << setw(5) << sat_found_unsat << " "
    << setw(5) << sat_conflicts << " "
    << setw(5) << sat_rst << " ");
  verb_print(1, "zero branch SAT checks/unsat   "
    << setw(5) << zero_sat_checks << " / " << setw(5) << zero_sat_unsat);
  if (conf.do_buddy) print_buddy();

  verb_print(1, "orig cubes/lit-r avg/exten avg "
    << setw(5) << num_cubes_orig << " / "
    << setw(5) << setprecision(2) << safe_div(cube_lit_rem, num_cubes_orig) << " / "
    << setw(5) << setprecision(2) << safe_div(cube_lit_extend, num_cubes_orig));
  verb_print(1, "cubes orig/symm/final          "
    << setw(5) << num_cubes_orig << " / "
    << setw(5) << num_cubes_symm << " / "
    << setw(5) << num_cubes_final);
  verb_print(1, "cubes resolved/flp-removed     "
    << setw(5) << num_cubes_resolved << " / "
    << setw(5) << cube_lit_flp);

  verb_print(1, "tot restarts                   " << setw(5) << num_restarts);
  verb_print(1, "rst unsat/skip/levs undone/T   " << rst_unsat << " / " << rst_skip_sat
      << " / " << rst_levels_undone << " / " << std::fixed << std::setprecision(2) << rst_time);
  verb_print(1, "bj deferred                    " << setw(5) << bj_deferred);

  verb_print(1, "comp sortsK/avg sz             "
    << setw(5) << comp_sorts/1000 << " / "
    << setw(5) << setprecision(8) << safe_div(comp_sizes, comp_sorts)
    << setprecision(2));
  verb_print(1, "comps recordK/non-reset ratio  " << comps_recorded/1000 << " / "
        << safe_div(comps_non_reset, comps_reset+comps_non_reset));
  if (bce_init_time > 0 || bce_blocked > 0)
    verb_print(1, "bce blockedK/movesK/pops/reproc/T " << bce_blocked/1000 << " / "
      << bce_moves/1000 << " / " << bce_pops << " / " << bce_reproc << " / " << bce_init_time);

  // Branching quality. A good decision cuts its component: low "largest"
  // ratio, many components per split
  verb_print(1, "br splitsK/multi%/none%/comps  "
    << setw(9) << br_splits/1000 << " "
    << setw(9) << setprecision(2) << safe_div(br_split_multi*100, br_splits) << " "
    << setw(9) << safe_div(br_split_none*100, br_splits) << " "
    << setw(9) << safe_div(br_split_comps, br_splits));
  verb_print(1, "br avg sup vars/largest%/kept% "
    << setw(9) << safe_div(br_split_sup_vars, br_splits) << " "
    << setw(9) << safe_div(br_split_largest_vars*100, br_split_sup_vars) << " "
    << setw(9) << safe_div(br_split_child_vars*100, br_split_sup_vars));
  verb_print(1, "br top(lev<=3) splits/sup/lrg% "
    << setw(9) << br_top_splits << " "
    << setw(9) << safe_div(br_top_sup_vars, br_top_splits) << " "
    << setw(9) << safe_div(br_top_largest_vars*100, br_top_sup_vars));
  verb_print(1, "br cache-hit vars % of childr  "
    << setw(9) << safe_div(br_split_hit_vars*100, br_split_child_vars));
  verb_print(1, "br dec avg lev/cands/td-ties   "
    << setw(9) << safe_div(br_dec_level_sum, br_decisions) << " "
    << setw(9) << safe_div(br_cands, br_decisions) << " "
    << setw(9) << safe_div(br_td_ties, br_decisions));
  verb_print(1, "br td obeyed%/td flat%         "
    << setw(9) << safe_div(br_td_obeyed*100, br_decisions) << " "
    << setw(9) << safe_div(br_td_flat*100, br_decisions));
  verb_print(1, "br score share td/act/freq %   "
    << setw(9) << safe_div(br_share_td*100, br_decisions) << " "
    << setw(9) << safe_div(br_share_act*100, br_decisions) << " "
    << setw(9) << safe_div(br_share_freq*100, br_decisions));

  verb_print(1, "vivif: try/cls/clviv/litsravg/rej/unit  "
    << setw(9) << vivif_tried << " "
    << setw(9) << vivif_tried_cl << " "
    << setw(9) << vivif_cl_minim << " "
    << setw(9) << safe_div(vivif_lit_rem, vivif_cl_minim) << " "
    << setw(9) << vivif_cl_rejected << " "
    << setw(9) << vivif_unit_dropped);
  verb_print(1, "vivif subs red/irred/promoted      "
    << setw(9) << vivif_subs_red << " "
    << setw(9) << vivif_subs_irred << " "
    << setw(9) << vivif_subs_promoted);

  verb_print(1, "toplev subs runs/bins/long-cls "
    << setw(9) << subsume_runs << " "
    << setw(9) << subsumed_bin_irred_cls << " "
    << setw(9) << subsumed_bin_red_cls << " "
    << setw(9) << subsumed_long_irred_cls << " "
    << setw(9) << subsumed_long_red_cls << " "
  );
  verb_print(1, "toplevel probes/fail/bprop     "
    << setw(9) << toplevel_probe_runs << " "
    << setw(9) << toplevel_probe_fail << " "
    << setw(9) << toplevel_bothprop_fail << " "
  );

  double vm_usage = 0;
  verb_print(1, "Mem used                       "
    << setprecision(2) << static_cast<double>(mem_used(vm_usage)) / 1e9  << " GB");
  verb_print(1, "cache pollutions call/removed  "
    << cache_pollutions_called << "/"
    << cache_pollutions_removed);
  verb_print(1, "cache entries K                " << (cache->get_num_entries_used()/1000ULL));
  verb_print(1, "MB cache                       " << setprecision(3) << in_mb(cache_bytes_memory_usage()));

  verb_print(1, "cache K (lookup/ stores/ hits/ dels) "
    << std::left
    << setw(6) << (num_cache_look_ups/(1000ULL)) << " "
    << setw(6) << (total_num_cached_comps /(1000ULL)) << " "
    << setw(6) << (num_cache_hits /(1000ULL)) << " "
    << setw(6) << (num_cache_dels /(1000ULL)) << " "
    << setw(16) << " -- Klookup/s: "
    << setprecision(2) << setw(9) << std::left
    << safe_div(num_cache_look_ups,(1000.0*(cpu_time()-counter->get_start_time())))
  );
  verb_print(1, "cache stores w/ inline cnt %   "
    << setprecision(3) << safe_div(100.0*(double)cache_inline_cnts, (double)total_num_cached_comps));
  verb_print(1, "cache miss rate                "
    << setprecision(3) << cache_miss_rate());
  verb_print(1, "avg hit/store num vars "
    << get_avg_cache_store_sz()
    << " / "
    << get_avg_cache_store_size());
  if (conf.verb >= 2) counter->get_cache()->debug_mem_data();
  verb_print(1, "");
}


void DataAndStatistics::print_short_formula_info(const Counter* counter) {
  counter->print_cls_stats();
}
