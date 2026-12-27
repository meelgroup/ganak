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
#include "utils/time_mem.hpp"

#include <gmpxx.h>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <cmath>

using std::setw;
using std::setprecision;

using namespace GanakInt;

// Labels stay as get_data_ganak.py parses them, colours aside
#define stat_line(label, rest) verb_print(1, COLCYN << label << COLDEF rest)
#define stat_head(name) verb_print(1, COLYEL "--- " name " ---" COLDEF)

std::string DataAndStatistics::human(double x) {
  const char* suffix[] = {"", "K", "M", "G", "T"};
  int i = 0;
  while (std::abs(x) >= 1000.0 && i < 4) { x /= 1000.0; i++; }
  std::ostringstream ss;
  if (i == 0 && x == std::floor(x)) ss << (int64_t)x;
  else ss << std::setprecision(x >= 100 ? 0 : x >= 10 ? 1 : 2) << std::fixed << x << suffix[i];
  return ss.str();
}

std::string DataAndStatistics::human_time(double secs) {
  std::ostringstream ss;
  if (secs < 60) ss << std::fixed << std::setprecision(secs < 10 ? 2 : 1) << secs << "s";
  else if (secs < 3600) ss << (int)secs/60 << "m" << std::setw(2) << std::setfill('0') << (int)secs%60 << "s";
  else ss << (int)secs/3600 << "h" << std::setw(2) << std::setfill('0') << ((int)secs%3600)/60 << "m";
  return ss.str();
}

#define buddy_line(x) verb_print(1, COLYEL2 "[buddy] " COLDEF << x)
void DataAndStatistics::print_buddy() const {
  using H = DataAndStatistics;
  verb_print(1, COLYEL "--- BuDDy ---" COLDEF);
  buddy_line("tried " << H::human(buddy_called)
    << ": counted " << H::human(buddy_counted)
    << ", gave up " << H::human(buddy_gave_up)
    << ", too wide (cut > " << conf.buddy_max_cut << ") " << H::human(buddy_cut_skipped)
    << ", declined " << H::human(buddy_declined)
    << " | cost model sent to branching " << H::human(buddy_cm_dpll)
    << " | backoff skipped " << H::human(buddy_backoff_skipped));
  buddy_line("time " << H::human_time(buddy_time)
    << " (counted " << H::human_time(buddy_time_counted)
    << ", gave up " << H::human_time(buddy_time_gave_up) << ")"
    << " | work " << H::human(buddy_work)
    << " | GCs " << H::human(buddy_gc) << " (" << H::human_time(buddy_gc_time) << ")"
    << " | op cache hit " << std::fixed << setprecision(1)
    << 100.0*safe_div(buddy_op_hit, buddy_op_hit+buddy_op_miss) << "%"
    << (buddy_unique_hit+buddy_unique_miss ? " | unique hit " : "")
    << (buddy_unique_hit+buddy_unique_miss ? std::to_string(100.0*safe_div(buddy_unique_hit, buddy_unique_hit+buddy_unique_miss)) + "%" : std::string()));
  buddy_line("counted comps avg vars/long/bin " << setprecision(1)
    << safe_div(buddy_num_vars, buddy_counted) << " / "
    << safe_div(buddy_num_long_cls, buddy_counted) << " / "
    << safe_div(buddy_num_bin_cls, buddy_counted)
    << " | max " << buddy_max_num_vars << " / " << buddy_max_long_cls << " / " << buddy_max_bin_cls
    << " | unsat " << H::human(buddy_unsat)
    << " | BDD nodes avg/max " << (conf.verb >= 2 ? H::human(safe_div(buddy_bdd_nodes, buddy_counted)) : std::string("(verb 2)"))
    << " / " << (conf.verb >= 2 ? H::human(buddy_max_bdd_nodes) : std::string("-"))
    << " | table used/alloc max " << H::human(buddy_max_table_used) << " / " << H::human(buddy_max_table_alloc));
  if (buddy_proj_comps || buddy_bce_skipped)
    buddy_line("projected comps " << H::human(buddy_proj_comps)
      << " | non-indep vars quantified early " << H::human(buddy_quantified)
      << " | BCE-removed bins skipped " << H::human(buddy_bce_skipped));

  buddy_line(COLCYN << std::left << setw(10) << "vars" << std::right
    << setw(8) << "seen" << setw(8) << "->dpll" << setw(8) << "tried" << setw(8) << "counted"
    << setw(8) << "gaveup" << setw(8) << "wide" << setw(6) << "long" << setw(6) << "cut"
    << setw(9) << "us/try" << setw(9) << "work/try" << setw(10) << "dpll/comp"
    << setw(8) << "use" << COLDEF);
  for (int b = 0; b < buddy_nbuckets; b++) {
    const auto& x = buddy_b[b];
    if (x.seen == 0) continue;
    std::string use = "-";
    if (conf.buddy_cost_model && x.dpll_samples >= 8 && x.called >= 8)
      use = (x.est_buddy + x.est_giveup*x.est_dpll < x.est_dpll) ? "bdd" : "branch";
    buddy_line(std::left << setw(10) << buddy_bucket_name(b) << std::right
      << setw(8) << H::human(x.seen) << setw(8) << H::human(x.cm_dpll)
      << setw(8) << H::human(x.called) << setw(8) << H::human(x.counted)
      << setw(8) << H::human(x.gave_up) << setw(8) << H::human(x.cut_skipped)
      << setw(6) << setprecision(1) << safe_div(x.long_cls, x.called)
      << setw(6) << safe_div(x.cut_sum, x.called)
      << setw(9) << setprecision(1) << safe_div(1e6*x.time, (double)x.called)
      << setw(9) << H::human(safe_div(x.work, x.called))
      << setw(10) << (x.dpll_samples ? H::human(x.dpll_work/x.dpll_samples) : std::string("-"))
      << setw(8) << use);
  }
  std::ostringstream cuts;
  for (int c = 0; c < buddy_ncuts; c++) {
    if (!buddy_cut_calls[c]) continue;
    cuts << " " << 4*c << (c == buddy_ncuts-1 ? "+" : "-" + std::to_string(4*c+3)) << ": "
      << H::human(buddy_cut_calls[c]) << " tries, " << setprecision(0)
      << 100.0*safe_div(buddy_cut_gave_up[c], buddy_cut_calls[c]) << "% gave up, "
      << H::human(safe_div(buddy_cut_work[c], buddy_cut_calls[c])) << " work/try |";
  }
  if (!cuts.str().empty()) buddy_line("by cut width:" << cuts.str());

  // Raw sums for calibrating the cost model offline from the logs
  {
    std::ostringstream ws;
    ws << "cycles per unit:";
    for (int i = 0; i < nwork; i++) ws << " " << work_name(i) << "=" << conf.wc_full[i];
    ws << " field fops=" << conf.wc_fop_field;
    verb_print(1, "[buddy-raw] " << ws.str());
  }
  for (int b = 0; b < buddy_nbuckets; b++) {
    const auto& x = buddy_b[b];
    for (const bool dpll : {true, false}) {
      const uint64_t n = dpll ? x.dpll_samples : x.called;
      if (n == 0) continue;
      std::ostringstream l;
      l << buddy_bucket_name(b) << " " << (dpll ? "dpll" : "bdd")
        << " n=" << n << " t=" << std::scientific << setprecision(4) << (dpll ? x.dpll_time : x.time)
        << std::defaultfloat;
      const auto& v = dpll ? x.dpll_w : x.buddy_w;
      for (int i = 0; i < nwork; i++) l << " " << work_name(i) << "=" << v[i];
      verb_print(1, "[buddy-raw] " << l.str());
    }
  }
}


void DataAndStatistics::print_short(const Counter* counter, const std::unique_ptr<CompCacheIF>& cache) const {
  verb_print(1, COLYEL "===== ganak statistics =====" COLDEF);
  stat_head("search");
  stat_line("total time so far: ", << std::fixed << setprecision(3) << cpu_time());
  stat_line("count time: ", << std::fixed << setprecision(3) << cpu_time() - counter->get_start_time());
  stat_line("decisions K                    ",
    << std::left << setw(9) << decisions/1000
    << setw(16) << " -- Kdec/s: "
    << setprecision(2) << setw(9) << std::left << std::fixed
    << safe_div(decisions,(1000.0*(cpu_time()-counter->get_start_time())))
  );
  stat_line("conflicts                      ",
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

  stat_line("rem lits triedK/rem lits remK  ",
    << setw(9) << rem_lits_tried/1000 << " "
    << setw(9) << rem_lits_with_bins/1000 << " "
  );
  stat_line("shrink tried/useful%/lits rem  ",
    << setw(9) << shrink_tried << " "
    << setw(9) << setprecision(4) << safe_div(shrink_success*100.0, shrink_tried) << " "
    << setw(9) << shrink_shrunken << " "
  );

  stat_line("avg clsz/rem lits avg/finalavg ",
    << setw(9) << safe_div(orig_uip_lits,uip_cls) << " "
    << setw(9) << safe_div(uip_lits_ccmin,uip_cls) << " "
    << setw(9) << safe_div(final_cl_sz, uip_cls)
  );

  stat_line("rdbs/low lbd/rem               ",
    << setw(5) << reduce_db << " "
    << setw(6) << counter->get_num_low_lbds() << " "
    << setw(6) << cls_removed);
  stat_line("looks/look-computes            ",
    << lookaheads << "/" << lookahead_computes);

  stat_head("SAT oracle");
  stat_line("sat call/sat/unsat/confl/rst  ",
    << setw(5) << sat_called << " "
    << setw(5) << sat_found_sat << " "
    << setw(5) << sat_found_unsat << " "
    << setw(5) << sat_conflicts << " "
    << setw(5) << sat_rst << " ");
  stat_line("zero branch SAT checks/unsat   ",
    << setw(5) << zero_sat_checks << " / " << setw(5) << zero_sat_unsat);
  if (conf.do_buddy) print_buddy();

  stat_head("cubes and restarts");
  stat_line("orig cubes/lit-r avg/exten avg ",
    << setw(5) << num_cubes_orig << " / "
    << setw(5) << setprecision(2) << safe_div(cube_lit_rem, num_cubes_orig) << " / "
    << setw(5) << setprecision(2) << safe_div(cube_lit_extend, num_cubes_orig));
  stat_line("cubes orig/symm/final          ",
    << setw(5) << num_cubes_orig << " / "
    << setw(5) << num_cubes_symm << " / "
    << setw(5) << num_cubes_final);
  stat_line("cubes resolved/flp-removed     ",
    << setw(5) << num_cubes_resolved << " / "
    << setw(5) << cube_lit_flp);

  stat_line("tot restarts                   ", << setw(5) << num_restarts);
  stat_line("rst unsat/skip/levs undone/T   ", << rst_unsat << " / " << rst_skip_sat
      << " / " << rst_levels_undone << " / " << std::fixed << std::setprecision(2) << rst_time);
  stat_line("bj deferred                    ", << setw(5) << bj_deferred);
  stat_line("guard call/sat/undef/confl/dec ", << guard_calls << " / " << guard_sat << " / " << guard_undef << " / " << guard_confl << " / " << guard_dec);
  stat_line("guard windows/on/switch/backoff", << guard_windows << " / " << guard_on_windows << " / " << guard_switch_on << " / " << guard_backoff);
  stat_line("count dec K/in UNSAT branch %  ", << count_dec/1000 << " / " << std::fixed << std::setprecision(2)
      << (count_dec ? 100.0*(double)unsat_dec/(double)count_dec : 0.0));

  stat_head("components and branching");
  stat_line("comp sortsK/avg sz             ",
    << setw(5) << comp_sorts/1000 << " / "
    << setw(5) << setprecision(8) << safe_div(comp_sizes, comp_sorts)
    << setprecision(2));
  stat_line("comps recordK/non-reset ratio  ", << comps_recorded/1000 << " / "
        << safe_div(comps_non_reset, comps_reset+comps_non_reset));
  verb_print(1, "work K prop/cl/ana/cmp/sup/bt/br " << work_prop/1000 << " / " << work_prop_cl/1000
        << " / " << work_ana/1000 << " / " << work_comp/1000 << " / " << work_setup/1000
        << " / " << work_bt/1000 << " / " << work_branch/1000);
  verb_print(1, "work K field ops                " << work_fops()/1000);
  if (buddy_called > 0)
    verb_print(1, "work K bdd produced/lits/opmiss " << work_bdd_produced/1000 << " / "
        << work_bdd_lits/1000 << " / " << buddy_work/1000);
  if (work_bdd_fops > 0) verb_print(1, "work K bdd field ops            " << work_bdd_fops/1000);
  if (bce_init_time > 0 || bce_blocked > 0)
    stat_line("bce blockedK/movesK/pops/reproc/T ", << bce_blocked/1000 << " / "
      << bce_moves/1000 << " / " << bce_pops << " / " << bce_reproc << " / " << bce_init_time);

  // Branching quality. A good decision cuts its component: low "largest"
  // ratio, many components per split
  stat_line("br splitsK/multi%/none%/comps  ",
    << setw(9) << br_splits/1000 << " "
    << setw(9) << setprecision(2) << safe_div(br_split_multi*100, br_splits) << " "
    << setw(9) << safe_div(br_split_none*100, br_splits) << " "
    << setw(9) << safe_div(br_split_comps, br_splits));
  stat_line("br avg sup vars/largest%/kept% ",
    << setw(9) << safe_div(br_split_sup_vars, br_splits) << " "
    << setw(9) << safe_div(br_split_largest_vars*100, br_split_sup_vars) << " "
    << setw(9) << safe_div(br_split_child_vars*100, br_split_sup_vars));
  stat_line("br top(lev<=3) splits/sup/lrg% ",
    << setw(9) << br_top_splits << " "
    << setw(9) << safe_div(br_top_sup_vars, br_top_splits) << " "
    << setw(9) << safe_div(br_top_largest_vars*100, br_top_sup_vars));
  stat_line("br cache-hit vars % of childr  ",
    << setw(9) << safe_div(br_split_hit_vars*100, br_split_child_vars));
  stat_line("br dec avg lev/cands/td-ties   ",
    << setw(9) << safe_div(br_dec_level_sum, br_decisions) << " "
    << setw(9) << safe_div(br_cands, br_decisions) << " "
    << setw(9) << safe_div(br_td_ties, br_td_decisions));
  stat_line("br td obeyed%/td flat%         ",
    << setw(9) << safe_div(br_td_obeyed*100, br_td_decisions) << " "
    << setw(9) << safe_div(br_td_flat*100, br_td_decisions));
  stat_line("br hc obeyed%/hc flat%/used%   ",
    << setw(9) << safe_div(br_hc_obeyed*100, br_hc_decisions) << " "
    << setw(9) << safe_div(br_hc_flat*100, br_hc_decisions) << " "
    << setw(9) << safe_div(br_hc_decisions*100, br_decisions));
  stat_line("br score share td/act/freq %   ",
    << setw(9) << safe_div(br_share_td*100, br_decisions) << " "
    << setw(9) << safe_div(br_share_act*100, br_decisions) << " "
    << setw(9) << safe_div(br_share_freq*100, br_decisions));
  stat_line("br score share hc %            ",
    << setw(9) << safe_div(br_share_hc*100, br_decisions));
  auto pcts = [](const auto& a, double tot) {
    std::ostringstream o;
    o << std::fixed << setprecision(1);
    for(int d = 0; d < 5; d++) o << " " << setw(6) << safe_div(a[d]*100.0, tot);
    return o.str();
  };
  const char* band_names[3] = {"lev<10  ", "lev10-49", "lev50+  "};
  for(int b = 0; b < 3; b++)
    stat_line("br decider " << band_names[b] << " n td/hc/act/frq/tie %",
      << " " << setw(9) << br_dec_band[b] << pcts(br_decider[b], br_dec_band[b]));
  double w_tot = 0;
  for(int d = 0; d < 5; d++) w_tot += br_decider_w[d];
  stat_line("br decider cand-wgt td/hc/act/frq/tie %",
    << pcts(br_decider_w, w_tot));
  stat_line("br margin % lev<10/10-49/50+   ",
    << setw(9) << setprecision(2) << safe_div(br_margin[0]*100.0, br_dec_band[0]) << " "
    << setw(9) << safe_div(br_margin[1]*100.0, br_dec_band[1]) << " "
    << setw(9) << safe_div(br_margin[2]*100.0, br_dec_band[2]));

  stat_head("simplification");
  stat_line("vivif: try/cls/clviv/litsravg/rej/unit  ",
    << setw(9) << vivif_tried << " "
    << setw(9) << vivif_tried_cl << " "
    << setw(9) << vivif_cl_minim << " "
    << setw(9) << safe_div(vivif_lit_rem, vivif_cl_minim) << " "
    << setw(9) << vivif_cl_rejected << " "
    << setw(9) << vivif_unit_dropped);
  stat_line("vivif subs red/irred/promoted      ",
    << setw(9) << vivif_subs_red << " "
    << setw(9) << vivif_subs_irred << " "
    << setw(9) << vivif_subs_promoted);

  stat_line("toplev subs runs/bins/long-cls ",
    << setw(9) << subsume_runs << " "
    << setw(9) << subsumed_bin_irred_cls << " "
    << setw(9) << subsumed_bin_red_cls << " "
    << setw(9) << subsumed_long_irred_cls << " "
    << setw(9) << subsumed_long_red_cls << " "
  );
  stat_line("toplevel probes/fail/bprop     ",
    << setw(9) << toplevel_probe_runs << " "
    << setw(9) << toplevel_probe_fail << " "
    << setw(9) << toplevel_bothprop_fail << " "
  );

  stat_head("memory and cache");
  double vm_usage = 0;
  stat_line("Mem used                       ",
    << setprecision(2) << static_cast<double>(mem_used(vm_usage)) / 1e9  << " GB");
  stat_line("cache pollutions call/removed  ",
    << cache_pollutions_called << "/"
    << cache_pollutions_removed);
  stat_line("cache entries K                ", << (cache->get_num_entries_used()/1000ULL));
  stat_line("MB cache                       ", << setprecision(3) << in_mb(cache_bytes_memory_usage()));

  stat_line("cache K (lookup/ stores/ hits/ dels) ",
    << std::left
    << setw(6) << (num_cache_look_ups/(1000ULL)) << " "
    << setw(6) << (total_num_cached_comps /(1000ULL)) << " "
    << setw(6) << (num_cache_hits /(1000ULL)) << " "
    << setw(6) << (num_cache_dels /(1000ULL)) << " "
    << setw(16) << " -- Klookup/s: "
    << setprecision(2) << setw(9) << std::left
    << safe_div(num_cache_look_ups,(1000.0*(cpu_time()-counter->get_start_time())))
  );
  if (num_cache_look_ups < 4000) {
    stat_line("cache non-K (lookup/ stores/ hits/ dels) ",
      << std::left
      << setw(6) << (num_cache_look_ups) << " "
      << setw(6) << (total_num_cached_comps) << " "
      << setw(6) << (num_cache_hits) << " "
      << setw(6) << (num_cache_dels) << " "
      << setw(16) << " -- lookup/s: "
      << setprecision(2) << setw(9) << std::left
      << safe_div(num_cache_look_ups,((cpu_time()-counter->get_start_time())))
    );
  }
  stat_line("cache stores w/ inline cnt %   ",
    << setprecision(3) << safe_div(100.0*(double)cache_inline_cnts, (double)total_num_cached_comps));
  stat_line("cache miss rate                ",
    << setprecision(3) << cache_miss_rate());
  stat_line("avg hit/store num vars ",
    << get_avg_cache_hit_size()
    << " / "
    << get_avg_cache_store_size());
  if (conf.verb >= 2) counter->get_cache()->debug_mem_data();
  verb_print(1, "");
}


void DataAndStatistics::print_short_formula_info(const Counter* counter) {
  counter->print_cls_stats();
}
