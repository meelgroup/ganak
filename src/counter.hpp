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

#include <algorithm>
#include <array>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <ranges>
#include <set>
#include <string>

#include "clauseallocator.hpp"
#include "common.hpp"
#include "counter_config.hpp"
#include "components/comp_management.hpp"
#include "compiler.hpp"
#include "proof/lrat_log.hpp"
#include "cryptominisat5/solvertypesmini.h"
#include "statistics.hpp"
#include <treedecomp/TreeDecomposition.hpp>
#include "structures.hpp"
#include "utils/heap.hpp"
#ifdef BUDDY_ENABLED
#include "bdd.h"
#endif

#include <cryptominisat5/cryptominisat.h>
#include <chrono>

namespace GanakInt {

inline CMSat::Lit ganak_to_cms_lit(const Lit& l) {
  return CMSat::Lit(l.var()-1, !l.sign());
}

template<std::ranges::range T>
inline vector<CMSat::Lit> ganak_to_cms_cl(const T& cl) {
  vector<CMSat::Lit> cms_cl;
  if constexpr (std::ranges::sized_range<T>) cms_cl.reserve(std::ranges::size(cl));
  std::ranges::transform(cl, std::back_inserter(cms_cl), ganak_to_cms_lit);
  return cms_cl;
}

inline vector<CMSat::Lit> ganak_to_cms_cl(const Lit& l) {
  return {ganak_to_cms_lit(l)};
}

// Explicit overload needed for brace-enclosed initializer lists (not deducible by templates)
inline vector<CMSat::Lit> ganak_to_cms_cl(const std::initializer_list<Lit>& cl) {
  return ganak_to_cms_cl<std::initializer_list<Lit>>(cl);
}

enum class RetState {
  EXIT,
  RESOLVED,
  PROCESS_COMPONENT,
  BACKTRACK,
  GO_AGAIN
};

using enum RetState;

inline std::ostream& operator<<(std::ostream& os, const RetState& val) {
  switch (val) {
    case RetState::EXIT : os << "EXIT"; break;
    case RetState::RESOLVED: os << "RESOLVED"; break;
    case RetState::PROCESS_COMPONENT: os << "PROCESS_COMPONENT"; break;
    case RetState::BACKTRACK : os << "BACKTRACK"; break;
    case RetState::GO_AGAIN : os << "GO_AGAIN"; break;
  }
  return os;
}

struct OffAbs {
  OffAbs(ClauseOfs _off, uint32_t _abs) : off(_off), abs(_abs) {}
  ClauseOfs off;
  uint32_t abs;
};

struct BinClSub {
  BinClSub() = default;
  BinClSub (Lit _lit1, Lit _lit2, bool _red) :
    red(_red) {
      lit[0] = _lit1;
      lit[1] = _lit2;
    }

  [[nodiscard]] uint32_t size() const { return 2; }
  [[nodiscard]] const Lit* begin() const {return &lit[0];}
  Lit* begin() {return &lit[0];}
  [[nodiscard]] const Lit* end() const {return begin()+2;}
  Lit* end() {return begin()+2;}
  Lit& operator[](const uint32_t at) {return lit[at];}
  const Lit& operator[](const uint32_t at) const {return lit[at];}
  bool operator<(const BinClSub& other) const {
    if (lit[0] != other.lit[0]) return lit[0]<other.lit[0];
    if (lit[1] != other.lit[1]) return lit[1]<other.lit[1];
    if (red != other.red) return !red;
    return false;
  }
  bool operator==(const BinClSub& other) const {
    return lit[0] == other.lit[0] && lit[1] == other.lit[1] &&
      red == other.red;
  }

  std::array<Lit, 2> lit;
  bool red;
};

inline std::ostream& operator<<(std::ostream& os, const BinClSub& cl) {
  for(const auto& l: cl) os << l << " ";
  os << "0" << " (red: " << (int)cl.red << ")";
  return os;
}

struct VarOrderLt {
  const LiteralIndexedVector<double>& lit_act;
  bool operator () (uint32_t x, uint32_t y) const {
    return lit_act.lit(x, false) + lit_act.lit(x, true) >
           lit_act.lit(y, false) + lit_act.lit(y, true);
  }
  VarOrderLt(const LiteralIndexedVector<double>& _lit_act) : lit_act(_lit_act) { }
};

class ClauseAllocator;

class Counter {
public:
  Counter(const CounterConfiguration& _conf, const FG& _fg);
  ~Counter();
  void new_vars(const uint32_t n);
  void set_indep_support(const std::set<uint32_t>& indeps);
  void set_optional_indep_support(const std::set<uint32_t>& indeps);
  bool add_irred_cl(const vector<Lit>& lits);
  bool add_red_cl(const vector<Lit>& lits, int lbd = -1);
  // Filters out true lits, keeps unknown lits. Returns false if empty (UNSAT).
  bool filter_lits(const vector<Lit>& lits_orig, vector<Lit>& lits) const;
  void init_and_preproc();
  void set_lit_weight(Lit l, const FF& w);
  FF outer_count();
  uint64_t get_tstamp() const { return tstamp; }
  uint64_t get_tstamp(int32_t lev) const {
    if (dec_level() < lev) return std::numeric_limits<uint64_t>::max();
    return decisions[lev].tstamp;
  }

  const CounterConfiguration& get_conf() const { return conf;}
  uint32_t get_num_low_lbds() const { return num_low_lbd_cls; }
  void print_cls_stats() const;
  bool get_is_approximate() const { return is_approximate; }

  uint32_t nVars() const { return var_data.size() - 1; }
  double get_start_time() const { return start_time;}
  const auto& get_cache() const { return comp_manager->get_cache();}
  bool has_comp_manager() const { return comp_manager != nullptr; }
  void set_generators(const vector<std::map<Lit, Lit>>& _gens) { generators = _gens; }

  const FF& get_weight(const Lit& l) const { return weights[l.raw()];}
  const FF& get_weight(const uint32_t v) const { return var_weights[v]; }
  bool weight_larger_than(const FF& fst, const FF& snd) const { //< Returns true if the first weight is larger
    return fg->larger_than(*fst, *snd);
  }
  auto get_indep_support_end() const { return indep_support_end; }
  const vector<Lit>& get_trail() const { return trail; }
  auto get_opt_indep_support_end() const { return opt_indep_support_end; }
  int32_t dec_level() const { return decisions.get_decision_level(); }
  void print_trail(bool check_entail = true, bool check_anything = true) const;
  const FG& get_fg() const { return fg; }
  const FF& get_two() const { return two; }
  bool weighted() const { return is_weighted; }
  DataAndStatistics& get_stats() { return stats; }
  uint32_t last_dec_candidates = 0; // heuristic to force update of comp analyzer timestamps

  // d-DNNF compile observer. Never null (NullCompiler by default). See compiler.hpp.
  Compiler& get_compiler() { return *compiler; }

private:
  // The compilers read private search state (trail, decisions, components).
  friend class SearchCompiler;
  friend class UniCertCompiler;
  friend class DDNNFCompiler;
  friend struct AnalyzerTest;  // tests/comp_analyzer.cpp
  std::unique_ptr<Compiler> compiler;
  std::unique_ptr<LratLog> lrat;  // null without --certify
  void lrat_set_id(const vector<Lit>& cl, Clause* long_cl, int64_t id);

  FG fg;
  bool is_weighted; // fg->weighted() is virtual, and set_lit() asks it on every assignment
  FF two; //stores 1+1
  CounterConfiguration conf;
  DataAndStatistics stats;
  bool num_vars_set = false;
  std::mt19937_64 mtrand;
  SatProof sat_proof;  // before sat_solver, which writes to it until it is gone
  std::unique_ptr<CMSat::SATSolver> sat_solver;
  void refute();
  std::unique_ptr<CompManager> comp_manager;
  BCE* bce = nullptr; // owned by comp_manager's analyzer
  void collect_bce_stats();
  FF enumerate_cms(CMSat::SATSolver& solver) const;

  // ReduceDB
  bool is_antec_of(ClauseOfs ante_cl, Lit lit) const {
    return var(lit).ante.isAClause() && (var(lit).ante.as_cl() == ante_cl);
  }
  void reduce_db();
  template<class T2> void minimize_uip_cl_with_bins(T2& cl);
  vector<Lit> tmp_minim_with_bins;
  void delete_cl(const ClauseOfs cl_ofs);
  bool red_cl_can_be_deleted(ClauseOfs cl_ofs);
  uint32_t lbd_cutoff;
  uint32_t num_low_lbd_cls = 0; // Last time counted low LBD clauses
  uint32_t num_used_cls = 0; // last time counted used clauses
  uint64_t last_reducedb_confl = 0;
  uint64_t last_reducedb_cls_added = 0;
  uint64_t last_reducedb_dec = 0;

  // Computing LBD (lbd == 2 means "glue clause")
  vector<uint64_t> lbd_helper;
  uint64_t lbd_helper_flag = 0;
  template<class T2> uint8_t calc_lbd(const T2& lits);

  // Clause adding
  void simple_preprocess();
  vector<Lit> unit_cls;
  static bool remove_duplicates(vector<Lit>& lits);
  bool exists_unit_cl_of(const Lit l) const {
    return std::ranges::find(unit_cls, l) != unit_cls.end();
  }
  template<typename T2> void attach_cl(ClauseOfs off, const T2& lits);
  Clause* add_cl(const vector<Lit> &literals, bool red);
  inline bool add_bin_cl(Lit a, Lit b, bool red);

  // DNF Cube stuff
  enum class RstRet { none, end, backtrack };
  RstRet restart_if_needed();
  bool restart_due() const;
  void restart_with_cubes();
  RstRet restart_in_search();
  void readjust_for_restart();
  vector<Cube> mini_cubes;
  uint32_t disable_small_cubes(vector<Cube>& cubes) const;
  void disable_smaller_cube_if_overlap(uint32_t i, uint32_t i2, vector<Cube>& cubes);
  void print_and_check_cubes(vector<Cube>& cubes);
  void disable_cubes_if_overlap(vector<Cube>& cubes);
  void extend_cubes(vector<Cube>& cubes);
  void try_resolve_cubes(vector<Cube>& cubes);
  void cube_strengthen_by_flp(vector<Cube>& cubes);
  enum class ExtendResult { CANNOT_EXTEND, REMOVE, REMOVE_AND_DOUBLE };
  ExtendResult cube_try_extend_by_lit(const Lit torem, const Cube& c);
  template<typename Sink> void add_irred_to(Sink& sink) const;
  vector<Cube> one_restart_count();
  bool compute_cube(Cube& cube, const int side);
  vector<std::map<Lit, Lit>> generators;
  void symm_cubes(vector<Cube>& cubes);

  //Debug stuff
public:
  void check_trail(bool check_entail = true, bool force_check_units = false) const;
  void check_opt_sampling_determined() const;
  FF check_count_cms(const Cube& c) const;
  void check_cls_deriveable() const;
  FF check_count(const bool also_incl_curr_and_later_dec = false);
  bool is_implied(const vector<Lit>& cp);
  void check_implied(const vector<Lit>& cl);
  template<class T2> bool clause_falsified(const T2& cl) const;
  void check_sat_solution() const;
  bool check_watchlists() const;
  template<class T2> void check_cl_propagated_conflicted(T2& cl, uint32_t off = 0) const;
  void check_all_propagated_conflicted() const;
  void print_all_levels() const;
  void check_cl_unsat(Lit* c, uint32_t size) const;
  void check_current_state_unsat() const;
#ifdef SLOW_DEBUG
  vector<vector<Lit>> debug_irred_cls;
#endif

  // Weights
  void fix_weights();
  uint64_t vars_act_dec_num = 0;
  vector<FF> weights;
  vector<FF> var_weights;
  /** Needed to know what variables were active in given decision levels
  / It's needed for weighted counting to know what variable was active in
  / that component (learnt clauses can propagate vars that were not active,
  / and on backtrack, we'd multiply by them, wrongly) **/
  vector<uint64_t> vars_act_dec;

  // Temporaries
  mutable vector<Lit> tmp_lit; //used as temporary binary cl
  vector<uint32_t> to_clear;
  vector<uint8_t> seen;

  // Shrink (block-wise secondary UIP search, Sörenson/Biere/Heule SAT'09)
  vector<uint8_t> shrink_seen;    // indexed by var: 1 = open in current block search
  vector<uint32_t> shrinkable_vars; // vars to clear in reset_shrinkable()
  vector<Lit> shrink_work;         // work list of true-form literals, sorted by sublevel DESC

  // Switch to approxmc
  double start_time;
  std::atomic<bool> appmc_timeout_fired = false;
  bool is_approximate = false;
  FF do_appmc_count();

  // SAT solver
  bool ok = true;
  uint32_t qhead = 0;
  vector<VarData> var_data;
  LiteralIndexedVector<TriValue> values;
  int val(Lit lit) const { return values[lit]; }
  int val(uint32_t var) const { return values[Lit(var,1)]; }
  vector<Lit> trail;
  friend class ClauseAllocator;
  std::unique_ptr<ClauseAllocator> alloc;
  vector<ClauseOfs> long_irred_cls;
  vector<ClauseOfs> long_red_cls;
  bool run_sat_solver(RetState& state, int sat_check);
  int32_t sat_start_dec_level = -1;
  // SAT guard, see run_sat_solver()
  vector<char> guide_model; // polarities from the guard's last models
  bool guide_valid = false; // every lit set since the last model agrees with guide_model
  bool guide_fresh = false; // the top level's branch was just opened: nothing counted in it yet
  bool guide_on = false;
  bool guide_due() const {
    return (guide_on || conf.sat_guide == 2) && guide_fresh && !guide_valid && dec_level() > 0
      && !sat_mode() && !compiler->active();
  }
  void guard_undo(uint32_t old_sublev);
  // stats.count_dec and stats.unsat_dec when the current branch of each level was opened
  vector<uint64_t> br_dec_start, br_unsat_start;
  void branch_opened() {
    const auto lev = (size_t)dec_level();
    if (br_dec_start.size() <= lev) { br_dec_start.resize(lev+100); br_unsat_start.resize(lev+100); }
    br_dec_start[lev] = stats.count_dec;
    br_unsat_start[lev] = stats.unsat_dec;
  }
  // The top level's branch is UNSAT: every decision made in it was for nothing.
  // What its sub-branches added is replaced, not added to.
  void branch_unsat() {
    const auto lev = dec_level();
    if (lev <= 0 || (size_t)lev >= br_dec_start.size()) return;
    stats.unsat_dec = br_unsat_start[lev] + (stats.count_dec - br_dec_start[lev]);
    br_dec_start[lev] = stats.count_dec;
    br_unsat_start[lev] = stats.unsat_dec;
  }
  struct GuardAd {
    uint64_t dec_start = 0, unsat_start = 0, calls_start = 0, undef_start = 0;
    uint64_t ph_calls = 0, ph_sat = 0, ph_undef = 0; // stats.guard_* when the on phase began
    uint64_t next = 0;     // stats.count_dec at which the window ends
    uint32_t on_left = 0;  // windows the guard stays on
    uint32_t on_len = 0;   // length of the last on phase, in windows
    uint32_t off_left = 0; // windows it must stay off (after it did not pay)
    uint32_t off_len = 0;
  } guard_ad;
  void guard_adapt();
  inline bool sat_mode() const {
    return sat_start_dec_level != -1 && dec_level() >= sat_start_dec_level;
  }
  vector<int> sat_solution;
  bool propagate(bool out_of_order = false);
  void get_maxlev_maxind(ClauseOfs ofs, int32_t& maxlev, uint32_t& maxind);
  RetState backtrack();
  bool chrono_check();
  int32_t find_lev_to_set(int32_t implied_lit_lev);
  int32_t find_backtrack_level_of_learnt();
  void reduce_db_if_needed();
  void set_lit(const Lit lit, int32_t dec_lev, Antecedent ant = Antecedent());
  void unset_lit(Lit lit);
  LiteralIndexedVector<LitWatchList> watches;
  void go_back_to(int32_t backj, bool may_keep = false);
  void reactivate_comps_and_backtrack_trail([[maybe_unused]] bool check_ws = true);
  inline VarData& var(const Lit lit) { return var_data[lit.var()]; }
  inline VarData& var(const uint32_t v) { return var_data[v]; }
  inline const VarData &var(const uint32_t v) const{ return var_data[v]; }
  inline const VarData &var(const Lit lit) const { return var_data[lit.var()]; }
  inline bool is_true(const Lit &lit) const { return tri_is_true(values[lit]); }
  inline bool is_false(Lit lit) const { return tri_is_false(values[lit]); }
  inline bool is_unknown(Lit lit) const;
  inline bool is_unknown(uint32_t var) const;
  void set_confl_state(Lit a, Lit b);
  void set_confl_state(Clause* cl);

  // Decisions
  void init_decision_stack();
  void init_activity_scores();
  LiteralIndexedVector<double> lit_act;
  double var_act(const uint32_t v) const {
    return lit_act.lit(v, false) + lit_act.lit(v, true); }
  DecisionStack decisions;
  // Bounded residual counters (--frontierstates, --groupedsweep), see try_sweep()
  bool try_sweep();
  void print_sweep_stats() const;
  struct SweepStats {
    uint64_t attempts = 0, finished = 0, peak = 0;
    uint64_t word = 0, bucket = 0, sparse = 0, field = 0;
    uint64_t int_units = 0, field_ops = 0, cost_to_branch = 0; // weighted comps only
    uint32_t grouped_attempts = 0, grouped_finished = 0;
    // --unicert: components proven, and those that the search counts instead
    uint64_t cert_proven = 0, cert_fallback = 0;
    double cpu = 0;
  } sweep_stats;
  int sweep_int_field = -1; // the field is FMpz
  vector<int64_t> sweep_cl_ids; // --certify: the proof's IDs of the analyzer's clauses
  // The cost model for weighted comps, in calibrated cycle units per work counter (field op 600)
  static constexpr int sweep_nbuckets = 60;
  static int sweep_bucket_of(unsigned n, unsigned num_clauses) {
    return int((n-4)/4)*4 + (num_clauses <= 64 ? 0 : num_clauses <= 128 ? 1 : num_clauses <= 256 ? 2 : 3);
  }
  struct SweepCost { uint64_t picks = 0, tab_n = 0, br_n = 0; double tab = 0, giveup = 0, br = 0; };
  std::array<SweepCost, sweep_nbuckets> sweep_cost{};
  int sweep_pending_bucket = -1;
  uint64_t sweep_work_now() const {
    return 75*stats.work_prop + 123*stats.work_prop_cl + 12*stats.work_ana + 40*stats.work_comp
      + 12*stats.work_setup + 60*stats.work_bt + 30*stats.work_branch + 25000*stats.conflicts
      + 600*stats.work_fops() + 6*sweep_stats.int_units + 600*sweep_stats.field_ops;
  }
  bool sweep_cost_pick(int b);
  void sweep_cost_sample(int b, uint64_t work, bool gave_up);
  void sweep_cost_branch_sample(const StackLevel& lev);
  unsigned wide_misses = 0, wide_skip = 0; // backoff for components with more than 64 clauses
  void decide_lit();
  uint32_t find_best_branch(const bool ignore_td = false, const bool also_nonindep = false);
  struct ScoreParts { double td = 0; double hc = 0; double act = 0; double freq = 0;
    double total() const { return td + hc + act + freq; } };
  ScoreParts score_parts_of(const uint32_t v, bool ignore_td) const;
  void vsads_readjust();

  // TD
  const char* hyper_cut(); // what happened, for the [hc] decision line
  void compute_td_score(TWD::TreeDecomposition& tdec, const uint32_t nodes, bool print = true);
  void compute_td_score_using_adj(const uint32_t nodes,
    const std::vector<std::vector<int>>& bags,
    const std::vector<std::vector<int>>& adj, bool print);
  vector<double> compute_td_sep_frac(const uint32_t nodes,
      const std::vector<std::vector<int>>& bags,
      const std::vector<std::vector<int>>& adj, const int centroid,
      const std::vector<int>& ord, bool print) const;
  void compute_td_score_using_raw(const uint32_t nodes,
      const std::vector<int>& dists, const int max_dist);
  void read_td_from_file(const std::string& fname);
  bool td_decompose();
  void dump_td_cnf(const std::string& fname) const;
  int td_width = 10000;
  void inc_act(const Lit lit);
  Heap<VarOrderLt> order_heap; // Only active during SAT solver mode
  bool standard_polarity(const uint32_t var) const;
  bool get_polarity(const uint32_t var) const;
  vector<double> tdscore;
  vector<double> hcscore; // hyper-cut score, weighted by hc_weight
  double hc_weight = 0;
  double td_weight = 1.0;
  bool td_scored = false; // the TD gave some var a non-zero score
  double td_split = -1;
  uint64_t tstamp = 10;
  void bump_stamp() {
    decisions[dec_level()].tstamp = ++tstamp;
    debug_print("updating tstamp, dec_level: " << dec_level() << " tstamp: " << tstamp);
  }
  const Lit &top_dec_lit() const { return *top_declevel_trail_begin(); }
  vector<Lit>::const_iterator top_declevel_trail_begin() const;
  vector<Lit>::iterator top_declevel_trail_begin();
  vector<uint32_t> common_indep_code(const std::set<uint32_t>& indeps) const;

  bool is_indep = true; //< We are currently in indep mode
  // the first variable that's NOT in the indep support
  uint32_t indep_support_end = std::numeric_limits<uint32_t>::max();
  // the first variable that's NOT in the opt indep support
  uint32_t opt_indep_support_end = std::numeric_limits<uint32_t>::max();

  // Printing
  std::string lit_val_str(Lit lit) const;
  static std::string val_to_str(const TriValue& tri);
  void print_dec_info() const;
  template<class T2> void print_cl(const T2& cl) const;
  template<class T2> void v_print_cl(const T2& cl) const;
  void print_cl(const Lit* c, uint32_t size) const;
  void print_conflict_info() const;
  void print_comp_stack_info() const;
  void print_stat_line();
  void print_progress(double t) const;
  uint64_t stat_line_calls = 0;
  double next_progress_t = 2;
  double next_full_t = 60;
  std::chrono::steady_clock::time_point count_wall_start = std::chrono::steady_clock::now();

  bool try_buddy();
  // the cost model measures how much branching a comp of this bucket costs
  int buddy_pending_bucket = -1;
  void buddy_cm_dpll_sample(const StackLevel& lev);
public:
  // All the work counters of the search in one deterministic number
  uint64_t search_work() const {
    return buddy_work_now() + 6*sweep_stats.int_units + 600*sweep_stats.field_ops;
  }
private:
  uint64_t buddy_work_now() const {
    const auto& w = conf.wc_full;
    const auto v = stats.work_vec();
    uint64_t s = 0;
    for (int i = 0; i < DataAndStatistics::nwork-2; i++) s += w[i]*v[i];
    const uint64_t fw = buddy_field_path <= 0 ? w[DataAndStatistics::nwork-1] : conf.wc_fop_field;
    return s + (v[DataAndStatistics::nwork-2] + v[DataAndStatistics::nwork-1])*fw;
  }
  // per decision level: the work counters and the time when the branching of a comp the cost model sent there started
  struct BuddySnap {
    DataAndStatistics::WorkVec w;
    std::chrono::steady_clock::time_point t;
  };
  vector<BuddySnap> buddy_snap;
  // weighted counting, or a field other than the integers: count in the field
  int buddy_field_path = -1;
#ifdef BUDDY_ENABLED
  enum class BuddyOutcome { counted, gave_up, cut, declined };
  BuddyOutcome buddy_count(const Comp& comp, FF& count, bool& unsat, uint32_t& nodes, uint32_t& cut);
  FF buddy_int_count; // the integer path's count, reused
  FF buddy_field_count(int root, uint32_t counted);
  const CMSat::Field* buddy_frec(int node, uint32_t depth);
  const CMSat::Field* buddy_skip_prod(uint32_t a, uint32_t b);
  int buddy_frank(int node) const;
  vector<FF> buddy_fmemo;
  vector<uint32_t> buddy_fstamp;
  uint32_t buddy_fcur = 0;
  uint32_t buddy_fcounted = 0;
  FF buddy_fone;
  FF buddy_fzero;
  std::array<FF, 66> buddy_fscratch{};
  std::array<FF, 64> buddy_sw{};
  std::array<FF, 64*65> buddy_skipw{};
  std::array<uint32_t, 64*65> buddy_skipw_stamp{};
  vector<uint32_t> buddy_var_of_rank;
  uint32_t buddy_cut_width(uint32_t n);
  bool buddy_cm_pick(int b);
  void buddy_cm_buddy_sample(int b, uint64_t work, bool gave_up);
  struct BuddyCm { uint64_t picks = 0, buddy_n = 0, dpll_n = 0; };
  std::array<BuddyCm, DataAndStatistics::buddy_nbuckets> buddy_cm{};
  std::array<uint32_t, DataAndStatistics::buddy_nbuckets> buddy_misses{};
  std::array<uint32_t, DataAndStatistics::buddy_nbuckets> buddy_skip{};
  void buddy_order(uint32_t n, uint32_t num_indep);
  void buddy_order_gravity(uint32_t n, uint32_t num_indep, uint32_t max_iters);
  void buddy_order_select(uint32_t n, uint32_t num_indep);
  uint64_t buddy_order_span(uint32_t n) const;
  double buddy_order_score(uint32_t n, const std::array<int, 64>& lev) const;
  void buddy_global_gravity();
  vector<int> buddy_glevel; // --buddyglobal 2: level of each var
  vector<int> buddy_last;
  vector<int> buddy_qlevels;
  vector<std::pair<int, int>> buddy_cl_lv; // a clause's (level, positive) pairs
  vector<int> buddy_cl_levels;
  vector<int> buddy_cl_pos;
  vector<uint32_t> buddy_by_level;
  vector<uint32_t> vmap_rev;
  vector<Lit> buddy_lits; // clauses over the comp's local var indices
  vector<uint32_t> buddy_cl_start;
  vector<uint32_t> buddy_cl_order;
  vector<int> buddy_cl_top;
  vector<int> buddy_level;
  vector<int> buddy_rank;
#endif

  //  Conflict analysis below
  RetState resolve_conflict();
  struct ConflictData {
    int32_t nHighestLevel = -1;
    bool bOnlyOneLitFromHighest = false;
  };
  ConflictData find_conflict_level(Lit p);
  Lit confl_lit = NOT_A_LIT;
  Antecedent confl;
  vector<Lit> uip_clause;
  void create_uip_cl();

  void shrink_uip_clause();
  void reset_shrinkable();
  int  shrink_literal(Lit false_lit, int32_t blevel);
  Lit  shrink_next();
  uint32_t shrink_along_reason(Lit true_lit, int32_t blevel, bool& failed);
  uint32_t shrink_block(size_t bstart, size_t bend, int32_t blevel, Lit uip0);
  void minimize_uip_cl();
  vector<Lit> tmp_cl_minim; // Used during minimize_uip_cl
  uint32_t abst_level(const uint32_t x) const;
  bool lit_redundant(Lit p, uint32_t abstract_levels);
  vector<Lit> analyze_stack;
  void recursive_cc_min();
  inline Antecedent add_uip_confl_cl(const vector<Lit> &literals);
  void fill_cl(const Antecedent& ante, Lit*& c, uint32_t& size, Lit p) const;

  // Vivification
  void vivif_setup();
  bool v_propagate();
  void v_backtrack();
  void v_unset_lit(const Lit l);
  void v_enqueue(const Lit l, Antecedent ante = Antecedent(), bool red = false);
  void v_analyze_into_tmp(Lit true_lit);
  void v_del_subsumed(ClauseOfs off);
  vector<Antecedent> v_reasons;
  vector<uint8_t> v_reason_red;
  // Level 0 only: the lit is not a permanent consequence of the irred
  // clauses. It came from a red clause or from a trail lit not in unit_cls,
  // which is lost at the next restart.
  vector<uint8_t> v_l0_red;
  bool v_confl_red = false;
  // A clause of the last derivation that is a subset of the candidate, up
  // to lits false at level 0.
  struct VSub {
    bool found = false;
    bool bin = false;
    bool red = false;
    bool l0_red = false;
    ClauseOfs off = 0;
    Lit a, b;
  };
  VSub v_sub;
  vector<ClauseOfs> v_promoted;
  vector<uint8_t> v_seen;
  ClauseOfs v_ignore = std::numeric_limits<ClauseOfs>::max();
  Antecedent v_confl;
  Lit v_confl_lit = NOT_A_LIT;
  TriValue v_val(const Lit l) const { return v_values[l]; }
  void v_new_lev();
  void v_backup();
  void v_restore();
  vector<vector<Lit>> v_backup_cls;
  vector<vector<ClOffsBlckL>> v_backup_watches;
  int64_t v_tout;
  vector<Lit> v_tmp;
  vector<Lit> v_tmp2;
  uint64_t last_confl_vivif = 0;
  struct SavedCl {
    SavedCl (Lit _first, Lit _second, bool _currently_propagating) :
      first(_first), second(_second), currently_propagating(_currently_propagating)
    {
      blk1 = NOT_A_LIT;
      blk2 = NOT_A_LIT;
    }
    SavedCl () = default;

    Lit first;
    Lit second;
    Lit blk1;
    Lit blk2;
    bool currently_propagating = false;
  };
  std::map<ClauseOfs, SavedCl> off_to_lit12;
  void v_cl_toplevel_repair(vector<ClauseOfs>& offs);
  void v_cl_repair(ClauseOfs off);
  void vivify_cls(vector<ClauseOfs>& cls);
  bool vivify_all(bool force = false, bool only_irred = false);
  bool vivify_cl(const ClauseOfs off);
  void v_shrink(Clause& c) const;
  template<class T2> bool v_unsat(const T2& lits);
  template<class T2> bool v_satisfied(const T2& lits);
  template<class T2> bool propagating_cl(T2& cl) const;
  template<class T2> bool conflicting_cl(T2& cl) const;
  template<class T2> bool propagation_correctness_of_vivified(const T2& cl) const;
  template<class T2> bool currently_propagating_cl(T2& cl) const;
  template<class T2> bool v_cl_satisfied(const T2& cl) const;
  void toplevel_vivify_subsume_fullprobe();
#ifdef CHECK_VIVIF
  struct VivifSnap {
    vector<Lit> trail;
    vector<int32_t> levs;
    vector<Antecedent> antes;
    vector<vector<Lit>> irred;
    vector<vector<Lit>> red;
  };
  VivifSnap vivif_snap() const;
  void check_vivif_state(const char* where) const;
  void check_vivif_vs_snap(const VivifSnap& s);
#endif
  vector<Lit> v_trail;
  uint32_t v_qhead;
  uint32_t v_lev;
  vector<int32_t> v_levs;
  uint32_t v_backtrack_to;
  LiteralIndexedVector<TriValue> v_values;

  // Toplevel stuff
  void count_loop();
  void subsume_all();
  void attach_occ(vector<ClauseOfs>& offs, bool sort_and_clear);
  static inline uint32_t abst_var(const uint32_t v) {return 1UL << (v % 29);}
  template <class T2> uint32_t calc_abstr(const T2& ps) {
    if (ps.size() > 50) return ~uint32_t{0};
    return std::accumulate(ps.begin(), ps.end(), 0u,
        [](uint32_t a, auto l) { return a | abst_var(l.var()); });
  }
  static inline bool subset_abstr(const uint32_t a, const uint32_t b) { return ((a & ~b) == 0); }
  template<class T1, class T2> bool subset(const T1& a, const T2& b);
  vector<vector<OffAbs>> occ;
  vector<ClauseOfs> occ_cls;
  void backw_subsume_cl(ClauseOfs off);
  void backw_subsume_cl_with_bin(BinClSub& b);
  void toplevel_full_probe();
  vector<Lit> bothprop_toset;
};

inline void Counter::unset_lit(Lit lit) {
  VERBOSE_DEBUG_DO(cout << "Unsetting lit: " << std::setw(8) << lit << endl);
  SLOW_DEBUG_DO(assert(val(lit) == T_TRI));
  var(lit).ante = Antecedent();
  if (weighted() && !sat_mode() && lit.var() < opt_indep_support_end &&
      (!get_weight(lit)->is_zero() || conf.compiling())) {
    uint64_t* at = vars_act_dec.data()+dec_level()*(nVars()+1);
    bool in_comp = (at[0] == at[lit.var()]);
    if (in_comp) decisions[dec_level()].include_solution(get_weight(lit));
  }
  var(lit).decision_level = INVALID_DL;
  values[lit] = X_TRI;
  values[lit.neg()] = X_TRI;
}

inline void Counter::print_cl(const Lit* c, uint32_t size) const {
  for(uint32_t i = 0; i < size; i++) {
    Lit l = c[i];
    cout << std::setw(5) << l
      << " lev: " << std::setw(3) << var(l).decision_level
      << " ante: " << std::setw(8) << var(l).ante
      << " val: " << std::setw(7) << lit_val_str(l)
      << " sublev: " << std::setw(3) << var(l).sublevel
      << endl;
  }
}

template<class T2>
void Counter::print_cl(const T2& cl) const {
  for (const auto l : cl) {
    cout << std::left << std::setw(5) << l
      << " lev: " << std::setw(4) << var(l).decision_level
      << " ante: " << std::setw(5) << std::left << var(l).ante
      << " val: " << lit_val_str(l)
      << " sublev: " << std::setw(3) << var(l).sublevel
      << endl;
  }
}

template<class T2>
void Counter::v_print_cl(const T2& cl) const {
  for(uint32_t i = 0; i < cl.size(); i ++) {
    const auto l = cl[i];
    cout << std::setw(5) << l
      << " lev: " << std::setw(4) << v_levs[l.var()]
      << " val: " << val_to_str(v_val(l)) << endl;
  }
}

template<class T2> bool Counter::conflicting_cl(T2& cl) const {
  return std::all_of(cl.begin(), cl.end(), [this](Lit l) { return val(l) == F_TRI; });
}

template<class T2> bool Counter::propagating_cl(T2& cl) const {
  uint32_t unk = 0;
  for(const auto& l: cl) {
    if (val(l) == T_TRI) return false;
    if (val(l) == X_TRI) { unk++; if (unk > 1) break; }
  }
  return unk == 1;
}

template<class T2> bool Counter::currently_propagating_cl(T2& cl) const {
  uint32_t tru = 0;
  for(const auto& l: cl) {
    if (val(l) == X_TRI) return false;
    if (val(l) == T_TRI) { tru++; if (tru > 1) return false; }
  }
  return tru == 1;
}

inline void Counter::check_cl_unsat(Lit* c, uint32_t size) const {
  if (std::all_of(c, c + size, [this](Lit l) { return val(l) == F_TRI; })) return;
  cerr << "ERROR: clause is not falsified." << endl;
  print_cl(c, size);
  release_assert(false);
}

// this is ONLY entered, if seen[lit.var()] is false, hence this is ALWAYS a single bump
// to each variable during analysis
inline void Counter::inc_act(const Lit lit) {
  lit_act[lit] += 1.0;
  if (sat_mode() && order_heap.in_heap(lit.var())) order_heap.increase(lit.var());
}

template<class T1, class T2> bool Counter::subset(const T1& a, const T2& b) {
#ifdef VERBOSE_DEBUG
  cout << "A:" << a << endl;
  for(size_t i = 1; i < a.size(); i++) assert(a[i-1] < a[i]);
  cout << "B:" << b << endl;
  for(size_t i = 1; i < b.size(); i++) assert(b[i-1] < b[i]);
#endif
  // Both a and b are sorted; check whether all elements of a appear in b.
  return std::includes(b.begin(), b.end(), a.begin(), a.end());
}

inline Antecedent Counter::add_uip_confl_cl(const vector<Lit> &literals) {
  stats.learnt_cls_added++;
  Antecedent ante;
  Clause* cl = add_cl(literals, true);
  bool bump_again = false;
  if (cl) {
    auto off = alloc->get_offset(cl);
    long_red_cls.push_back(off);
    cl->lbd = calc_lbd(*cl);
    bump_again = cl->lbd <= (lbd_cutoff+1);
    ante = Antecedent(off);
  } else if (literals.size() == 2){
    ante = Antecedent(literals.back());
    bump_again = true;
    stats.num_bin_red_cls++;
  }
  if (bump_again) for(const auto& l: literals) inc_act(l);
  return ante;
}

inline bool Counter::add_bin_cl(Lit a, Lit b, bool red) {
   watches[a].add_bin(b, red);
   watches[b].add_bin(a, red);
   return true;
}

template<class T2>
void Counter::minimize_uip_cl_with_bins(T2& cl) {
  SLOW_DEBUG_DO(for(const auto& s: seen) assert(s == 0););
  uint32_t orig_size = cl.size();
  assert(!cl.empty());
  tmp_minim_with_bins.clear();
  for(const auto& l: cl) { seen[l.raw()] = 1; tmp_minim_with_bins.push_back(l);}
  for(const auto& l: cl) {
  /* { */
    /* Lit l = tmp_minim_with_bins[0]; */
    if (!seen[l.raw()]) continue;
    const auto& w = watches[l].binaries;
    for(const auto& bincl: w) {
      const auto& l2 = bincl.lit();
      assert(l.var() != l2.var());
      if (seen[(l2.neg()).raw()]) seen[(l2.neg()).raw()] = 0;
    }
  }
  cl.clear(); cl.push_back(tmp_minim_with_bins[0]);
  seen[tmp_minim_with_bins[0].raw()] = 0;
  for(uint32_t i = 1; i < tmp_minim_with_bins.size(); i++) {
    Lit l = tmp_minim_with_bins[i];
    if (seen[l.raw()]) {
      cl.push_back(l);
      seen[l.raw()] = 0;
    }
  }
  stats.rem_lits_with_bins += orig_size - cl.size();
  stats.rem_lits_tried++;
}

template<class T2> void Counter::attach_cl(ClauseOfs off, const T2& lits) {
  Lit blck_lit = lits[lits.size()/2];
  watches[lits[0]].add_cl(off, blck_lit);
  watches[lits[1]].add_cl(off, blck_lit);
}

inline bool Counter::is_unknown(Lit lit) const {
    SLOW_DEBUG_DO(assert(lit.var() <= nVars()));
    SLOW_DEBUG_DO(assert(lit.var() != 0));
    return tri_is_unknown(values[lit]);
}

inline bool Counter::is_unknown(uint32_t var) const {
    SLOW_DEBUG_DO(assert(var != 0));
    return is_unknown(Lit(var, false));
}

inline void Counter::set_confl_state(Lit a, Lit b) {
  confl_lit = a;
  confl = Antecedent(b);
}

inline void Counter::set_confl_state(Clause* cl) {
  if (cl->red && cl->lbd > this->lbd_cutoff) {
    cl->set_used();
    /* cl->update_lbd(this->calc_lbd(*cl)); */
  }
  confl = Antecedent(this->alloc->get_offset(cl));
  confl_lit = NOT_A_LIT;
}

inline vector<Lit>::const_iterator Counter::top_declevel_trail_begin() const {
  return trail.begin() + this->var(decisions.top().var).sublevel;
}

inline vector<Lit>::iterator Counter::top_declevel_trail_begin() {
  return trail.begin() + this->var(decisions.top().var).sublevel;
}

template<class T2>
uint8_t Counter::calc_lbd(const T2& lits) {
  lbd_helper_flag++;
  uint8_t nblevels = 0;
  for(const auto& l: lits) {
    if (val(l) == X_TRI) {nblevels++;continue;}
    int lev = var(l).decision_level;
    if (lev != 0 && lbd_helper[lev] != lbd_helper_flag) {
      lbd_helper[lev] = lbd_helper_flag;
      nblevels++;
      if (nblevels >= 100) { return nblevels; }
    }
  }
  return nblevels;
}

}
