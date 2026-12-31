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
#include <iostream>
#include <vector>

#include "compiler.hpp"
#include "counter.hpp"

namespace GanakInt {

// What the compilers read from the state of the search (trail, decisions, components). A friend of Counter
class SearchCompiler : public Compiler {
protected:
  explicit SearchCompiler(Counter& _counter) : counter(_counter) { active_ = true; }

  // Of an arc, the lits that the proof sees: those on the projection
  [[nodiscard]] std::vector<Lit> counted_lits(const std::vector<int>& ls) const {
    std::vector<Lit> r;
    for (int l : ls) if ((uint32_t)std::abs(l) < counter.indep_support_end) r.emplace_back((uint32_t)std::abs(l), l > 0);
    return r;
  }
  // Current top decision level's trail lits, of the vars of its component only.
  // A learnt clause can imply a var y of another component C2 here, but then the
  // assignment so far, being C2's vars disjoint from ours, makes either this
  // branch UNSAT or C2 entail y: C2's own subtree has y, and recording it here
  // too would break decomposability.
  std::vector<int> cur_level_lits() {
    new_mark();
    all_vars_in_comp(counter.comp_manager->get_super_comp(counter.decisions.top()), vp)
      comp_mark[*vp] = mark;
    // Level 0 has no decision var: top_declevel_trail_begin() would read var 0's
    // sublevel, which the SAT oracle overwrites.
    auto begin = counter.dec_level() == 0 ? counter.trail.begin() : counter.top_declevel_trail_begin();
    if (begin > counter.trail.end()) begin = counter.trail.end();
    std::vector<int> r;
    for (auto it = begin; it != counter.trail.end(); ++it) {
      if (comp_mark[it->var()] == mark) r.push_back(it->to_visual_int());
      // Set below this level, the lit outlives it: C2 is searched with it already
      // set, so C2's subtree lacks it too and it is on no arc (issue #132)
      else if (check_lits && counter.var(*it).decision_level < counter.dec_level()) {
        std::cerr << "*** d-DNNF CHECK FAILED: lit " << it->to_visual_int() << " of another comp, set at level "
          << counter.var(*it).decision_level << " while at level " << counter.dec_level()
          << ", is on no arc" << std::endl;
        std::abort();
      }
    }
    return r;
  }
  void new_mark() {
    if (comp_mark.size() <= counter.nVars()) comp_mark.resize(counter.nVars() + 1, 0);
    if (++mark == 0) { std::fill(comp_mark.begin(), comp_mark.end(), 0); mark = 1; }
  }
  // the vars of the comp of the top decision level, DIMACS
  std::vector<int> comp_vars() const {
    std::vector<int> r;
    all_vars_in_comp(counter.comp_manager->get_super_comp(counter.decisions.top()), vp) r.push_back((int)*vp);
    return r;
  }
  // Literals forced at decision level 0.
  std::vector<int> level0_lits() const {
    std::vector<int> r;
    for (const auto& l : counter.trail)
      if (counter.var(l).decision_level == 0) r.push_back(l.to_visual_int());
    return r;
  }

  Counter& counter;
  bool check_lits = false;  // for --compilecheck
  std::vector<uint32_t> comp_mark;
  uint32_t mark = 0;
};

}
