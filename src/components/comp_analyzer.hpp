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

#include "common.hpp"
#include "clauseallocator.hpp"
#include "counter_config.hpp"
#include "statistics.hpp"
#include "components/comp.hpp"
#include "components/comp_archetype.hpp"

#include <array>
#include <span>
#include <cstring>
#include <cstdint>
#include <memory>
#include <map>
#include <gmpxx.h>
#include "utils/containers.hpp"
#include "stack.hpp"
#include "structures.hpp"
#include "bce.hpp"

using std::map;
using std::pair;

namespace GanakInt {

class ClauseAllocator;
class Counter;

struct [[gnu::may_alias]] ClData {
  uint32_t id;
  uint32_t off;
  Lit blk_lit;
  bool operator==(const ClData& other) const {
    return id == other.id && off == other.off && blk_lit == other.blk_lit;
  }
  Lit get_lit1() const { return Lit::toLit(off); }
  Lit get_lit2() const { return blk_lit; }
};

// Header offsets and the trailing occurrence lists share one allocation.
// Binary neighbors are fixed because their indices identify BCE pairs.
// Only the long list is shortened and restored during search.
struct OccurrenceLists {
  enum Slot : uint32_t {
    Stamp = 0, Level = 2, BinStart, BinSize, LongStart, LongSize, OriginalLongSize, Stride
  };
  std::unique_ptr<uint32_t[]> data;

  uint32_t& slot(uint32_t v, Slot field) { return data[size_t(v)*Stride + field]; }
  const uint32_t& slot(uint32_t v, Slot field) const { return data[size_t(v)*Stride + field]; }

  // Access the two-word timestamp without aliasing uint32_t as uint64_t.
  uint64_t tstamp(uint32_t v) const {
    uint64_t t;
    memcpy(&t, &slot(v, Stamp), sizeof(t));
    return t;
  }
  void set_tstamp(uint32_t v, uint64_t t) { memcpy(&slot(v, Stamp), &t, sizeof(t)); }
  int32_t lev(uint32_t v) const { return int32_t(slot(v, Level)); }
  void set_lev(uint32_t v, int32_t lev) { slot(v, Level) = lev; }

  const uint32_t* begin_bin(uint32_t v) const { return data.get() + slot(v, BinStart); }
  uint32_t size_bin(uint32_t v) const { return slot(v, BinSize); }
  ClData* begin_long(uint32_t v) {
    return reinterpret_cast<ClData*>(data.get() + slot(v, LongStart));
  }
  uint32_t& size_long(uint32_t v) { return slot(v, LongSize); }
  uint32_t orig_size_long(uint32_t v) const { return slot(v, OriginalLongSize); }
};

// There is exactly ONE of this, inside CompManager, which is inside counter
class CompAnalyzer {
public:
  CompAnalyzer(
        const LiteralIndexedVector<TriValue> & lit_values,
        Counter* _counter);

  auto freq_score_of(uint32_t v) const { return var_freq_scores[v]; }

  inline void bump_freq_score(uint32_t v) { var_freq_scores[v] ++; }

  void initialize(const LiteralIndexedVector<LitWatchList> & literals,
      ClauseAllocator const* alloc, const vector<ClauseOfs>& long_irred_cls);

  bool var_unvisited_in_sup_comp(const uint32_t v) const {
    SLOW_DEBUG_DO(assert(v <= max_var));
    return archetype.var_unvisited_in_sup_comp(v);
  }

  // Queue a variable once when first reached in the current supercomponent.
  void manage_occ_of(const uint32_t v){
    // if unvisited, it MUST be unknown
    if (archetype.var_unvisited_in_sup_comp(v)) {
      __builtin_prefetch(holder.begin_bin(v));
      comp_vars.push_back(v);
      archetype.set_var_visited(v);
    }
  }

  // Sometimes, it's cheaper to look up the lit than the variable,
  // because we have already looked up the literal, so it's in the cache
  void manage_occ_and_score_of(Lit l) {
    if (is_unknown(l)) {
      bump_freq_score(l.var());
      manage_occ_of(l.var());
    }
  }

  void setup_analysis_context(StackLevel& top, const Comp& super_comp){
    archetype.re_initialize(top,super_comp);
    debug_print("Setting VAR/CL_SUP_COMP_unvisited for unset vars");
    all_vars_in_comp(super_comp, vt) if (is_unknown(*vt)) {
      archetype.set_var_in_sup_comp_unvisited(*vt);
      var_freq_scores[*vt] = 0;
    }
    all_cls_in_comp(super_comp, it) archetype.set_clause_in_sup_comp_unvisited(*it);
  }

  bool explore_comp(const uint32_t v, const uint32_t sup_comp_long_cls, const uint32_t sup_comp_bin_cls);

  // explore_comp has been called already
  // which set up search_stack, seen[] etc.
  inline Comp *make_comp_from_archetype(){
    SLOW_DEBUG_DO(for (auto&v: comp_vars) assert(is_unknown(v)));
    return archetype.make_comp(comp_vars.size());
  }

  uint32_t get_max_clid() const { return max_clid; }
  uint32_t get_max_var() const { return max_var; }
  BCE* get_bce() { return bce.get(); }
  // --unicert: of each clause of BCE, its number (from 1) in the certificate's problem, 0: none
  [[nodiscard]] int64_t bce_fid_of(const uint32_t id) const { return id < bce_fid.size() ? bce_fid[id] : 0; }
  [[nodiscard]] uint32_t bce_fid_count() const { return (uint32_t)bce_fid.size(); }

  // The sweep and BuDDy inspect the same immutable clauses. IDs start at
  // one, with all ternaries before the sentinel-delimited longer clauses.
  const vector<ClauseOfs>& get_cls_by_id() const { return cls_by_id; }
  std::span<const Lit> long_cl_lits(uint32_t id) const {
    if (id < max_tri_clid) return ternaries.at(id - 1);
    const auto index = id - max_tri_clid;
    const auto start = long_offsets.at(index);
    return {long_clauses_data.data() + start, long_offsets.at(index + 1) - start - 1};
  }

private:
  // Exclusive upper bound on the clause IDs, independent of pool offsets.
  uint32_t max_clid = 0;
  uint32_t max_tri_clid = 0;
  uint32_t max_var = 0;
  DataAndStatistics& stats;

  OccurrenceLists holder;
  vector<Lit> long_clauses_data;
  // Ternaries normally live only as pairs in the occurrence lists.
  vector<std::array<Lit, 3>> ternaries;
  vector<size_t> long_offsets;
  vector<ClauseOfs> cls_by_id; // clause ID - 1 -> its offset at initialize(), for --certify
  const LiteralIndexedVector<TriValue> & values;

  const CounterConfiguration& conf;
  vector<uint32_t> var_freq_scores;

  CompArchetype archetype;
  Counter* counter = nullptr;

  std::unique_ptr<BCE> bce;
  const uint8_t* bce_st = nullptr;
  const uint32_t* bce_pair_blocked = nullptr;
  vector<int64_t> bce_fid;
  vector<uint32_t> bin_pair_total;
  vector<uint32_t> bin_pair_start; // per var, into bin_pair_ids, parallel to holder's bins
  vector<uint32_t> bin_pair_ids;
  bool bin_pair_alive(uint32_t v, uint32_t i) const {
    const uint32_t p = bin_pair_ids[bin_pair_start[v]+i];
    return bce_pair_blocked[p] < bin_pair_total[p];
  }

  // The traversal queue is also the list of variables in this component.
  vector<uint32_t> comp_vars;

  bool is_false(const Lit lit) const { return tri_is_false(values[lit]); }
  bool is_true(const Lit lit) const { return tri_is_true(values[lit]); }
  bool is_unknown(const Lit lit) const { return tri_is_unknown(values[lit]); }
  bool is_unknown(const uint32_t v) const { return tri_is_unknown(values[Lit(v, true)]); }
  BCEStats init_bce(const LiteralIndexedVector<LitWatchList>& watches,
      const vector<vector<uint32_t>>& unif_occ_bin, BCE::Clauses& bce_cls);

  void drop_dead(uint32_t v, uint32_t num_new);

  // An isolated variable leaves exactly one entry in comp_vars.
  void record_comp(const uint32_t var, const uint32_t sup_comp_cls, const uint32_t sup_comp_bin_cls);

  // Return true for a satisfied clause. Otherwise visit its unassigned variables.
  bool search_clause(const ClData& d) {
    const Lit* cl_start = long_clauses_data.data() + d.off;
    for (auto it_l = cl_start; *it_l != SENTINEL_LIT; it_l++) {
      if (is_true(*it_l)) return true;
    }

    for (auto it_l = cl_start; *it_l != SENTINEL_LIT; it_l++) {
      SLOW_DEBUG_DO(
          const uint32_t v = it_l->var();
          assert(v <= max_var);
          assert(is_false(*it_l) || archetype.var_unvisited_in_sup_comp(v) || archetype.var_visited(v)));
      manage_occ_and_score_of(*it_l);
    }

    return false;
  }
};

}
