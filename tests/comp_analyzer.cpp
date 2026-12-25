// SPDX-License-Identifier: MIT

// Unit test of the component analyzer: on random CNFs and assignments, over several decision levels and back, it has
// to find the same components as a plain search of the clauses.

#include <algorithm>
#include <iostream>
#include <memory>
#include <random>
#include <set>
#include <vector>

#include "counter.hpp"
#include "components/comp_analyzer.hpp"

namespace GanakInt {

using Cl = std::vector<Lit>;
struct Part {
  std::vector<uint32_t> vars;
  std::vector<Cl> long_cls;
  auto operator<=>(const Part&) const = default;
};

struct CompFree { void operator()(Comp* c) const { free_comp(c); } };
using CompPtr = std::unique_ptr<Comp, CompFree>;

struct AnalyzerTest {
  static CounterConfiguration config() {
    CounterConfiguration c;
    c.verb = 0;
    c.do_bce = 0;         // it drops clauses
    c.grouped_sweep = 1;  // for long_cl_lits()
    return c;
  }

  std::mt19937 rng;
  uint32_t nvars, indep;
  CounterConfiguration conf = config();
  FG fg = std::make_unique<ArjunNS::FGenMpz>();
  Counter counter{conf, fg};
  ClauseAllocator alloc{conf};
  LiteralIndexedVector<LitWatchList> watches;
  LiteralIndexedVector<TriValue> values;
  std::vector<Cl> cls;
  CompAnalyzer ana{values, &counter};
  uint32_t splits = 0;
  bool ok = true;

  uint32_t pick(uint32_t lo, uint32_t hi) { return std::uniform_int_distribution<uint32_t>(lo, hi)(rng); }

  explicit AnalyzerTest(uint32_t seed) : rng(seed), nvars(pick(5, 40)), indep(pick(1, nvars)), watches(nvars + 1), values(nvars + 1, X_TRI) {
    counter.new_vars(nvars);
    std::set<uint32_t> s;
    for (uint32_t v = 1; v <= indep; v++) s.insert(v);
    counter.set_indep_support(s);
    counter.init_decision_stack();

    std::vector<ClauseOfs> long_cls;
    const uint32_t hubs = seed % 2 ? 0 : std::min(3U, nvars / 5);
    for (uint32_t i = pick(nvars / 2, nvars) + 25 * hubs; i > 0; i--) {
      std::set<uint32_t> vars;
      // In half of the CNFs some vars have long lists that a single literal satisfies, see drop_dead()
      const uint32_t hub = (i - 1) / 25 < hubs ? 2 * ((i - 1) / 25) + 1 : 0;
      if (hub) vars = {hub, hub + 1};
      const uint32_t size = pick(hub ? 3 : 2, 5);
      while (vars.size() < size) vars.insert(pick(1, nvars));
      Cl cl;
      for (const uint32_t v : vars) cl.emplace_back(v, (hub && v == hub) || pick(0, 1));
      if (size == 2) {
        watches[cl[0]].add_bin(cl[1], false);
        watches[cl[1]].add_bin(cl[0], false);
      } else {
        Clause* c = alloc.new_cl(false, size);
        std::copy(cl.begin(), cl.end(), c->begin());
        long_cls.push_back(alloc.get_offset(c));
      }
      cls.push_back(cl);
    }
    ana.initialize(watches, &alloc, long_cls);
  }

  void check(bool good, const char* what) {
    if (!good) std::cerr << "FAILED: " << what << "\n";
    ok &= good;
  }

  // The parts of the unassigned ones of vars that are in a clause with another one, and how many counted ones are left
  std::pair<std::vector<Part>, uint32_t> expected(const std::vector<uint32_t>& vars) const {
    std::vector<Cl> open;
    for (const auto& cl : cls)
      if (std::none_of(cl.begin(), cl.end(), [&](Lit l) { return values[l] == T_TRI; })) open.push_back(cl);
    std::set<uint32_t> seen;
    std::vector<Part> parts;
    uint32_t free = 0;
    for (const uint32_t start : vars) {
      if (values[Lit(start, true)] != X_TRI || !seen.insert(start).second) continue;
      Part p{{start}, {}};
      for (size_t i = 0; i < p.vars.size(); i++)
        for (const auto& cl : open) {
          if (std::none_of(cl.begin(), cl.end(), [&](Lit l) { return l.var() == p.vars[i]; })) continue;
          for (const Lit l : cl) if (values[l] == X_TRI && seen.insert(l.var()).second) p.vars.push_back(l.var());
        }
      if (p.vars.size() == 1) {
        free += start <= indep;
        continue;
      }
      std::sort(p.vars.begin(), p.vars.end());
      for (const auto& cl : open)
        if (cl.size() > 2 && std::any_of(cl.begin(), cl.end(), [&](Lit l) { return std::binary_search(p.vars.begin(), p.vars.end(), l.var()); }))
          p.long_cls.push_back(cl);
      std::sort(p.long_cls.begin(), p.long_cls.end());
      parts.push_back(p);
    }
    std::sort(parts.begin(), parts.end());
    return {parts, free};
  }

  std::vector<CompPtr> analyze(const Comp& super) {
    auto& top = counter.decisions.top();
    counter.last_dec_candidates = pick(0, 1) * 1000;  // is what is satisfied dropped from the lists?
    top.reset();
    top.include_solution(fg->one());
    ana.setup_analysis_context(top, super);
    std::vector<CompPtr> comps;
    std::vector<Part> got;
    all_vars_in_comp(super, v)
      if (ana.var_unvisited_in_sup_comp(*v) && ana.explore_comp(*v, super.num_long_cls(), super.num_bin_cls())) {
        const auto& c = comps.emplace_back(ana.make_comp_from_archetype());
        Part p{{c->vars_begin(), c->vars_begin() + c->nVars()}, {}};
        all_cls_in_comp(*c, id) {
          const auto lits = ana.long_cl_lits(*id);
          p.long_cls.emplace_back(lits.begin(), lits.end());
        }
        std::sort(p.long_cls.begin(), p.long_cls.end());
        got.push_back(p);
      }
    std::sort(got.begin(), got.end());
    const auto [want, free] = expected({super.vars_begin(), super.vars_begin() + super.nVars()});
    check(got == want, "the components");
    check(*top.val_or_zero(false) == ArjunNS::FMpz(mpz_class(1) << free), "a factor 2 for each free counted variable");
    splits += want.size() > 1;
    return comps;
  }

  // As the counter does before each analysis. False on a conflict
  bool propagate(std::vector<Lit>& trail) {
    size_t before;
    do {
      before = trail.size();
      for (const auto& cl : cls) {
        if (std::any_of(cl.begin(), cl.end(), [&](Lit l) { return values[l] == T_TRI; })) continue;
        const auto open = [&](Lit l) { return values[l] == X_TRI; };
        const auto num = std::count_if(cl.begin(), cl.end(), open);
        if (num == 0) return false;
        if (num == 1) assign(*std::find_if(cl.begin(), cl.end(), open), trail);
      }
    } while (trail.size() != before);
    return true;
  }
  void assign(Lit l, std::vector<Lit>& trail) {
    values[l] = T_TRI;
    values[l.neg()] = F_TRI;
    trail.push_back(l);
  }

  void search(const Comp& super, uint32_t depth) {
    const auto comps = analyze(super);
    if (depth == 0) return;
    for (const auto& c : comps) for (int branch = 0; branch < 2 && ok; branch++) {
      std::vector<Lit> trail;
      assign(Lit(c->vars_begin()[pick(0, c->nVars() - 1)], pick(0, 1)), trail);
      counter.decisions.push_back(StackLevel(1, 2, true, counter.tstamp, counter.fg));
      counter.bump_stamp();
      if (propagate(trail)) search(*c, depth - 1);
      for (const Lit l : trail) values[l] = values[l.neg()] = X_TRI;
      counter.decisions.pop_back();
    }
  }

  void run() {
    CompPtr all(reserve_comp_space(nvars, ana.get_max_clid()));
    all->create_init_comp(nvars, ana.get_max_clid(), std::numeric_limits<uint32_t>::max());
    search(*all, 5);
  }
};

}

int main() {
  uint32_t splits = 0;
  for (uint32_t seed = 1; seed <= 100; seed++) {
    GanakInt::AnalyzerTest t(seed);
    t.run();
    if (!t.ok) {
      std::cerr << "with seed " << seed << "\n";
      return 1;
    }
    splits += t.splits;
  }
  if (splits < 100) {
    std::cerr << "FAILED: only " << splits << " times more than one component\n";
    return 1;
  }
  std::cout << "OK, " << splits << " splits\n";
  return 0;
}
