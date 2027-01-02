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

#include "comp_management.hpp"
#include "common.hpp"
#include "components/cacheable_comp.hpp"
#include "counter.hpp"

using namespace GanakInt;

CompManager::CompManager(const CounterConfiguration& config,
    DataAndStatistics& statistics,
    const LiteralIndexedVector<TriValue>& lit_values, Counter* _counter) :
    fg(_counter->get_fg()->dup()), conf(config), stats(statistics),
    counter(_counter), ana(lit_values, _counter)
{
}

// Entries are in creation order, and everything created after top's comps is
// their descendant: removing them all is a truncation.
void CompManager::remove_cache_pollutions_of(StackLevel &top, bool skip_missing) {
  // all processed comps are found in [top.remaining_comps_ofs(), comp_stack.size())
  assert(top.remaining_comps_ofs() <= comp_stack.size());
  assert(top.super_comp() != 0);
  if (!skip_missing) assert(cache->exists(get_super_comp(top).id()));

  CacheEntryID from = std::numeric_limits<CacheEntryID>::max();
  for (uint64_t u = top.remaining_comps_ofs(); u < comp_stack.size(); u++) {
    const CacheEntryID id = comp_stack[u]->id();
    if (skip_missing && !cache->exists(id)) continue;
    release_assert(cache->exists(id));
    from = std::min(from, id);
  }
  if (top.kept_from != 0) from = std::min<CacheEntryID>(from, top.kept_from);
  if (from != std::numeric_limits<CacheEntryID>::max()) {
#ifdef SLOW_DEBUG
    vector<CacheEntryID> roots;
    for (uint64_t u = top.remaining_comps_ofs(); u < comp_stack.size(); u++)
      roots.push_back(comp_stack[u]->id());
    cache->check_removal(from, roots, top.kept_from ? get_super_comp(top).id() : 0);
#endif
    stats.cache_pollutions_removed += cache->remove_from(from);
  }
  top.kept_from = 0;
  stats.cache_pollutions_called++;
}

// Where remove_cache_pollutions_of(top) would truncate the cache from, 0 = nowhere
CacheEntryID CompManager::pollution_start_of(const StackLevel &top) const {
  CacheEntryID from = std::numeric_limits<CacheEntryID>::max();
  for (uint64_t u = top.remaining_comps_ofs(); u < comp_stack.size(); u++)
    if (cache->exists(comp_stack[u]->id())) from = std::min(from, comp_stack[u]->id());
  if (from == std::numeric_limits<CacheEntryID>::max()) return 0;
  return from;
}

// This creates potential component, checks if it's already in the
// cache, and if so, uses that, otherwise, it creates it
// and adds it to the component stack
// Runs a LOT of the time, like 40%+
void CompManager::record_remaining_comps_for(StackLevel &top) {
  const Comp& super_comp = get_super_comp(top);
  const uint64_t new_comps_start_ofs = comp_stack.size();
  counter->get_compiler().comps_split();
  if (BCE* bce = ana.get_bce()) bce->propagate(counter->get_trail());

  // This reinitializes archetype, sets up seen[] or all cls&vars unvisited (if unset), etc.
  // Sets all unknown vars in seen[] and sets all clauses in seen[] to unvisited
  // Also zeroes out frequency_scores. Sets num_long_cls and num_bin_cls to 0
  ana.setup_analysis_context(top, super_comp);
  stats.work_setup += super_comp.nVars() + super_comp.num_long_cls();

  // Skip the hit_node store on every cache lookup in the common no-compile path.
  const bool compiling = counter->get_compiler().active();

  // Branching stats, see statistics.hpp
  uint32_t br_comps = 0;
  uint32_t br_child_vars = 0;
  uint32_t br_largest = 0;

  all_vars_in_comp(super_comp, vt) {
    debug_print("Going to NEXT var that's unvisited & set in this component... if it exists. Var: " << *vt);
    if (ana.var_unvisited_in_sup_comp(*vt) &&
        ana.explore_comp(*vt, super_comp.num_long_cls(), super_comp.num_bin_cls())) {
      Comp *p_new_comp = ana.make_comp_from_archetype();
      cache->set_probe(*p_new_comp, hash_seed, bpc);
      const uint32_t br_nvars = p_new_comp->nVars();
      stats.work_comp += br_nvars + p_new_comp->num_long_cls();
      br_comps++;
      br_child_vars += br_nvars;
      br_largest = std::max(br_largest, br_nvars);

      // TODO Yash: count it 1-by-1 in case the number of variables & clauses is small
      //       essentially, brute-forcing the count
      int hit_node = -1;
      if (!cache->find_probe_and_incorporate_cnt(top, p_new_comp->nVars(),
            compiling ? &hit_node : nullptr)) {
        // Cache miss
        comp_stack.push_back(p_new_comp);
        p_new_comp->set_id(cache->add_probe(p_new_comp->nVars(), super_comp));
        if (compiling && ana.get_bce()) counter->get_compiler().bce_comp(*p_new_comp, false);
#ifdef VERBOSE_DEBUG
        cout << COLYEL2 "New comp. ID: " << p_new_comp->id()
            << " num vars: " << p_new_comp->nVars() << " vars: ";
        all_vars_in_comp(*p_new_comp, v) cout << *v << " ";
        cout << endl;
#endif
      } else {
        // Cache hit
        stats.br_split_hit_vars += br_nvars;
#ifdef VERBOSE_DEBUG
        cout << COLYEL2 "Comp already in cache."
            << " num vars: " << p_new_comp->nVars() << " vars: ";
        all_vars_in_comp(*p_new_comp, v) cout << *v << " ";
        cout << endl;
#endif
        if (ana.get_bce()) counter->get_compiler().bce_comp(*p_new_comp, true);
        counter->get_compiler().cache_hit(hit_node, *p_new_comp);
        free_comp(p_new_comp);
      }
    }
  }

  debug_print("We now set the unprocessed_comps_end_ in 'top' to comp_stack.size(): "
      << comp_stack.size() << ", while top.remaining_comps_ofs(): " << top.remaining_comps_ofs());
  top.set_unprocessed_comps_end(comp_stack.size());
  sort_comp_stack_range(new_comps_start_ofs, comp_stack.size());

  stats.br_splits++;
  stats.br_split_multi += br_comps >= 2;
  stats.br_split_none += br_comps == 0;
  stats.br_split_comps += br_comps;
  stats.br_split_sup_vars += super_comp.nVars();
  stats.br_split_child_vars += br_child_vars;
  stats.br_split_largest_vars += br_largest;
  if (counter->dec_level() <= 3) {
    stats.br_top_splits++;
    stats.br_top_sup_vars += super_comp.nVars();
    stats.br_top_largest_vars += br_largest;
  }
}
