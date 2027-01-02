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

#include <array>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace GanakInt {

enum class PolarType : int { standard = 0, cache = 1, forced_false = 2, forced_true = 3 };
enum class DecideType : int { td = 0, ignore_td = 1 };

// Thrown by a count that reaches CounterConfiguration::work_limit
struct WorkLimitReached {};

class UniCert;

struct CounterConfiguration {
  int verb = 1;

  // d-DNNF: if non-empty, emit the search trace as a BDNNF d-DNNF circuit to this file.
  std::string compile_fname;
  // d-DNNF, in the input's numbering: the input literals equivalent to each
  // internal var (index = internal 0-based var; empty = identity), units and
  // free vars of the input that are not in the simplified CNF, and the AIG
  // definitions of eliminated vars (refs as in spec-bdnnf.md).
  std::vector<std::vector<int>> compile_lit_map;
  uint32_t compile_nvars = 0;
  std::vector<int> compile_root_units;
  std::vector<int> compile_root_free;
  bool compile_projected = false;
  // extra BDNNF header keys: input file, command line, component versions
  std::vector<std::pair<std::string, std::string>> compile_meta;
  std::vector<uint32_t> compile_proj;  // input projection vars (may be empty)
  std::vector<std::pair<uint64_t, uint64_t>> compile_def_nodes;
  std::vector<std::pair<uint32_t, uint64_t>> compile_defs;
  // With compile_fname: write to this file why no model is missing from the circuit
  std::string certify_fname;
  // Instead of these two: write a certificate of the count during the search. Set once the clauses are known
  std::string unicert_fname;
  UniCert* unicert = nullptr;
  // With unicert: a residual component that the sweeps count gets a proof by a search of its own, of at most this many
  // work units. If it needs more, the search counts it instead. 0 = the sweeps do not run, as with --compile
  uint64_t unicert_sweep_states = 1ULL << 24;
  [[nodiscard]] bool compiling() const { return !compile_fname.empty() || !unicert_fname.empty(); }
  [[nodiscard]] bool certifying() const { return !certify_fname.empty() || !unicert_fname.empty(); }
  std::vector<int64_t> lrat_input_ids;  // of each clause given to the counter: its place in the input file
  int64_t lrat_num_input = 0;
  std::vector<std::vector<int>> lrat_inputs;  // for SLOW_DEBUG: these clauses
  // With Arjun the clauses are those of its output, and an internal var can stand for several projected ones: for each
  // literal of those but the first in compile_lit_map the ID of the clause that gives it from the first one's.
  std::unordered_map<int, int64_t> lrat_equiv_ids;
  std::unordered_map<int, int64_t> lrat_unit_ids;  // of the projected ones of compile_root_units
  // d-DNNF: check every node as it is written, abort at the first wrong one.
  int compile_check = 0;
  int compile_states = 0;  // --compilestates
  bool compile_uncompressed = false;
  uint64_t compile_frame = 128 * 1024;  // bytes of node records per BDNNF frame

  int do_restart = 0;
  int sat_guide = 1; // SAT check of a freshly opened branch before it is counted: 0 off, 1 while it pays, 2 always
  uint64_t guard_confl = 2000; // conflict budget of one such check
  uint64_t guard_window = 4096; // --satguide 1: counting decisions per measuring window
  uint64_t guard_on_pct = 50; // --satguide 1: on when at least this % of a window's decisions were in UNSAT branches
  uint64_t guard_unsat_pct = 5; // --satguide 1: off when fewer than this % of an on phase's finished checks found no model
  uint64_t guard_min_calls = 2000; // ... once the phase has made this many checks
  // The search gives up with WorkLimitReached after this many of its work
  // units (Counter::search_work, about a CPU cycle each). 0 = no limit
  uint64_t work_limit = 0;
  uint64_t rst_sat_confl = 20000; // budget of the SAT call that guards the kept cache at a restart
  int rst_min_tw = 20; // no restarts below this TD width
  int bj_defer = 1; // backjump: keep the target level's finished comps, drop them if it turns out UNSAT
  uint64_t first_restart = 20000U;
  double maximum_cache_size_MB = 2500;
  int restart_type = 7; // conflicts, luby
  int do_readjust_for_restart = 1;
  int max_num_rst = -1;
  uint32_t lbd_cutoff_always_keep_cube = 3;
  uint32_t max_num_cubes_per_restart = 6;
  uint32_t analyze_cand_update = 50;
  int do_probabilistic_hashing = 1;
  std::string td_visualize_dot_file = "";
  int do_extend_cubes = 1;
  int do_cube_resolve = 1;
  int do_cube_flp = 1;
  int do_small_cube_disable = 1;
  double td_weight_restart_decay = 0.5; // multiply td_weight by this after each restart (1.0 = no decay)
  bool disconnected_allowed = true; // allow disconnected components in the input CNF
                                    // normally a BAD idea, but on small instances, it's OK
  int cache_time_update = 2;
  // 0 = evict most-recently-used, 1 = evict least-recently-used,
  // 2 = least-recently-used, but an entry lives longer the more stores its count took
  //     and the more hits it had
  int lru_eviction = 2;

  int decide = 0; // 0 = TD, 1 = ignore TD
  uint32_t rdb_cls_target = 15000;
  int rdb_keep_used = 0; // quite a bit faster on lower time cut-off
                         // but loses the edge after ~2000s

  uint32_t reduce_db_everyN = 10000;
  uint32_t consolidate_every_n = 30000;
  int polar_type = static_cast<int>(PolarType::standard);
  uint32_t base_lbd_cutoff = 2;
  uint32_t lbd_tier2_cutoff = 6; // tier 2: lbd <= this kept if recently used (CaDiCaL-style)
  int do_shrink = 1;             // block-wise secondary UIP shrinking (CaDiCaL-style)
  int do_bump_reason = 1;        // bump literals in reason clauses of learned clause (CaDiCaL bumpreason)
  int do_update_lbd_cutoff = 0;

  int do_vivify = 1;
  int vivif_subs = 1;
  uint32_t vivif_every = 60000;
  double vivif_mult = 1.0;
  uint32_t vivif_outer_every_n = 1;
  int frontier_states = 8192; // 0 disables the bounded residual counters
  int frontier_min_vars = 4;
  int frontier_bucket = 1;
  int frontier_field_states = 8192; // weighted comps: budget, 0 = not counted by the table counters
  double frontier_cost_margin = 2;
  int grouped_sweep = 1;
  int do_buddy = 0;
  int do_bce = 1;
  int backbone_lucky = 0;
  uint64_t bce_occ_lim = 10000;
  uint64_t bce_cand_lim = 20000000;
  uint32_t buddy_max_cls = 16;
  int buddy_max_nodes = 100000;
  uint64_t buddy_max_work = 4000000;
  int buddy_order = 3;
  int buddy_backoff = 1;
  int buddy_global = 0;
  int buddy_quant = 1;
  uint32_t buddy_max_cut = 64;
  int buddy_cost_model = 1;
  uint64_t buddy_explore_cost = 30;
  // The cost model's units: cycles per unit of each work counter (calibrated
  // with perf on track1-4 instances), in DataAndStatistics::work_vec() order;
  // the field-op ones (last two) are for the integers, wc_fop_field replaces
  // them in any other field (e.g. weighted)
  std::array<uint64_t, 13> wc_full {75, 123, 12, 40, 12, 60, 30, 25000, 65, 210, 200, 70, 70};
  uint64_t wc_fop_field = 600;
  uint32_t buddy_gravity_iters = 3;
  uint32_t buddy_order_min_vars = 16;
  int buddy_cache = 2000;
#ifdef CHECK_COUNT
  int do_cube_check_count = 1;
#else
  int do_cube_check_count = 0;
#endif
  int do_use_cache = 1;
  int do_init_activity_scores = 1;
  int vsads_readjust_every = 256;
  double act_score_divisor = 10.0;
  double freq_score_divisor = 25.0;
  uint32_t tot_used_cutoff_vivif = 50;

  int do_hyper = 2; // 2 = when the TD does not guide branching (or did not run), 4 = also on top of a guiding TD
  double hc_weight = 200;
  int hc_conf = 1; // 0 = KaHyPar quality preset, 1 = fast preset
  int hc_max_depth = 2;
  int hc_min_cls = 30;
  double hc_imbalance = 0.1;
  int hc_nonind_w = 1;
  int hc_dual = 1; // 0 = vertex = clause, net = var; 1 = vertex = var, net = clause
  std::string hc_dump_fname;
  int hc_flat_pct = 20; // top cut >= this % of the hyperedges: HC does not guide branching. 0 = off
  uint64_t hc_pin_budget = 20000000;
  uint64_t hc_sq_budget = 100000000;
  int hc_max_net = 2000;
  int do_td = 1;
  uint32_t td_varlim = 150000;
  double td_maxweight = 60;
  double td_minweight = 7;
  double td_divider = 1e3;
  double td_exp_mult = 1.1;
  // TD wider than the indep support: TD weight 0.1. Was on, but a clamp right
  // after it undid it, so every benchmark so far effectively ran with 0. Now
  // that it works: neutral-to-worse when measured, see BRANCHING_NOTES.md
  int64_t td_steps = 1e5;
  int td_iters = 900;
  int td_band_pct = 10;
  int td_dense_pct = 100; // 100: the band never turns on, the narrowest TD wins. See BRANCHING_NOTES.md
  int td_split_weight_pct = 100;
  int td_flat_pct = 50; // TD width >= this % of the TD graph's nodes: TD does not guide branching. 0 = off
  int td_sep_weight_pct = 0; // break TD-level ties by separator efficiency. 100 = up to one full level
  int td_max_edges = 70000;
  int do_td_contract = 1;
  int td_limit = 100000;
  int do_td_use_opt_indep = 1;
  double td_max_density = 0.3;
  int td_max_edge_var_ratio = 30;
  int td_do_use_adj = 1;
  std::string td_read_file = "";
  std::string td_dump_cnf_file = "";

  int sat_restart_mult = 300;
  int do_sat_restart = 1;
  int do_sat_polar_cache = 1;
  int do_sat_vsids = 1;

  uint64_t seed = 0;
  double delta = 0.2;

  double appmc_timeout = -1;
  double appmc_epsilon = 0.8;

  // Over this many decisions the search throws GaveUp, 0 = never. For a
  // caller that has another way to count and will otherwise start again.
  uint64_t give_up_decisions = 0;
};

struct GaveUp {};

}
