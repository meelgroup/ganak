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

// `ganak --unicert`: each component that the search finishes is logged for the certificate, see proof/unicert.hpp

#include "proof/unicert.hpp"
#include "search_compiler.hpp"
#include "bce.hpp"

#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <optional>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace GanakInt {

class UniCertCompiler final : public SearchCompiler {
public:
  explicit UniCertCompiler(Counter& _counter) : SearchCompiler(_counter), cert(*counter.get_conf().unicert), conf(counter.get_conf()), levels(1) {}

  void do_new_decision_level() override {
    const size_t lev = counter.dec_level();
    if (levels.size() <= lev) levels.resize(lev + 1);
    levels[lev].leaf = -1;
    for (auto& b : levels[lev].branches) clear(b);
  }

  // The assignment that the count of the branch is based on. A conflict that backjumps here resets the branch, which re-splits it
  void do_comps_split() override {
    Branch& b = top_branch();
    b.lits = cur_level_lits();
    b.has_split = true;
  }

  void do_save_left_lits() override {
    Branch& b = levels[counter.dec_level()].branches[0];
    if (!b.has_split) b.lits = cur_level_lits();
    close(b);
  }

  void do_build_level_node() override {
    Level& l = levels[counter.dec_level()];
    if (l.leaf != -1) {
      compiled = {l.leaf, {}};
      l.leaf = -1;
    } else {
      Branch& left = l.branches[0];
      Branch& right = l.branches[1];
      // It backjumps on every conflict, so a branch that is left has models
      release_assert(!counter.decisions.top().side_unsat(false) && !counter.decisions.top().side_unsat(true));
      if (!right.has_split) right.lits = cur_level_lits();
      close(right);
      // What one side assumes, the other one can assume, too
      new_mark();
      std::vector<Lit> assumed;
      for (const auto* b : {&left, &right}) for (const Lit x : b->why.lits) if (comp_mark[x.var()] != mark) {
        comp_mark[x.var()] = mark;
        assumed.push_back(x);
      }
      settle(left);
      settle(right);
      compiled.node = cert.split(first_of(assumed), first_of(left.why.dec), side(left), side(right));
      compiled.lits = std::move(assumed);
    }
    // The clauses that were blocked on its hidden variables when it was found (those of its free ones are in its branches)
    std::vector<UniCert::Back> backs;
    if (const auto it = found.find(&counter.comp_manager->get_super_comp(counter.decisions.top())); it != found.end()) {
      backs = std::move(it->second);
      found.erase(it);
    }
    // weaken() needs them, too
    made_blocked.clear();
    if (const auto it = found_touch.find(&counter.comp_manager->get_super_comp(counter.decisions.top())); it != found_touch.end()) {
      made_blocked = std::move(it->second);
      found_touch.erase(it);
    }
    if (!backs.empty()) compiled.node = cert.unblock(compiled.node, latest_first(std::move(backs)));
  }

  void do_record_comp_node() override {
    counter.comp_manager->set_comp_node(counter.decisions.top().super_comp(), compiled.node);
    if (!conf.do_use_cache) return;
    auto& to = cached[compiled.node];
    to = compiled.lits;
    to.shrink_to_fit();
    // Only a component that assumes something can be weakened
    if (!made_blocked.empty() && !compiled.lits.empty()) {
      auto& mb = node_blocked[compiled.node];
      mb = std::move(made_blocked);
      mb.shrink_to_fit();
      made_blocked.clear();
    }
    lits_bytes += bytes_of(to);
    count_bytes();
  }

  void do_attach_to_parent() override {
    levels[counter.dec_level() - 1].branches[(counter.decisions.end() - 2)->is_right_branch()].kids.push_back(compiled);
  }

  void do_branch_reset() override {
    // the SAT oracle's levels are not here
    if (counter.dec_level() < (int)levels.size()) clear(top_branch());
  }

  void do_free_var(const uint32_t v) override {
    const auto& c = same_as(v);
    if (c.empty()) unsupported(v, "is shown and free");
    if (c.size() == 1) top_branch().free.push_back(std::abs(c[0]));
    else top_branch().kids.push_back({free_class(v), {}});
  }
  // It is chosen, or free if clauses are blocked on it: see settle(). A variable that Arjun's autarky set is in no clause:
  // do_finalize_root() has its input variables
  void do_free_proj_var(const uint32_t v) override {
    if (gone(v)) return;
    const BCE* b = tracking_bce();
    if (!b || b->blocked_on(v).empty()) {
      top_branch().chosen.push_back(hidden((int)v));
      return;
    }
    Branch& br = top_branch();
    br.free_hidden.push_back(hidden((int)v));
    for (const uint32_t cl : b->blocked_on(v)) br.backs.push_back(back_of(*b, cl));
  }
  void do_bce_comp(const Comp& c, const bool hit) override {
    const BCE* b = tracking_bce();
    if (!b) return;
    std::vector<UniCert::Back> backs;
    all_vars_in_comp(c, it) {
      if (*it < counter.opt_indep_support_end) continue;
      for (const uint32_t cl : b->blocked_on(*it)) backs.push_back(back_of(*b, cl));
    }
    if (hit) hit_backs = latest_first(std::move(backs));
    else if (backs.empty()) found.erase(&c);
    else found[&c] = std::move(backs);
    if (!hit && holes()) {
      auto t = blocked_touching(c);
      if (t.empty()) found_touch.erase(&c);
      else found_touch[&c] = std::move(t);
    }
  }
  void do_cache_hit(const int node, const Comp& c) override {
    release_assert(node >= 0);
    hits++;
    int n = node;
    std::vector<Lit> lits = cached.at(node);
    if (holes() && !all_false(lits)) n = weaken(node, c, lits);
    if (!hit_backs.empty()) {
      n = cert.unblock(n, hit_backs);
      hit_backs.clear();
    }
    top_branch().kids.push_back({n, std::move(lits)});
  }

  // A learnt clause can make a component depend on literals that are not false at every hit. With --unicertholes 1, such a hit
  // is used as without --unicert: do_cache_hit() weakens it
  bool node_usable(const int node) override {
    if (holes()) return true;
    const bool ok = all_false(cached.at(node));
    if (!ok) refused++;
    return ok;
  }

  void keep_nodes(const std::vector<int>& nodes) override {
    auto live = nodes;
    std::sort(live.begin(), live.end());
    std::erase_if(node_blocked, [&](const auto& kv) { return !std::binary_search(live.begin(), live.end(), kv.first); });
    std::erase_if(cached, [&](const auto& kv) {
      if (std::binary_search(live.begin(), live.end(), kv.first)) return false;
      lits_bytes -= bytes_of(kv.second);
      return true;
    });
    cached.rehash(0);
    count_bytes();
  }

  // The SAT oracle's solution for the variables of this component: all of them are hidden
  void do_sat_witness_capture(const int sat_start_dec_level) override {
    witness.chosen.clear();
    all_vars_in_comp(counter.comp_manager->get_super_comp(counter.decisions.at(sat_start_dec_level)), it)
      if (!gone(*it)) witness.chosen.push_back(hidden(counter.val(*it) == F_TRI ? -(int)*it : (int)*it));
  }
  void do_sat_witness_apply() override {
    // The oracle makes its level itself, do_new_decision_level() does not see it
    if ((int)levels.size() <= counter.dec_level()) levels.resize(counter.dec_level() + 1);
    levels[counter.dec_level()].leaf = cert.imply({}, witness);
  }

  void do_finalize_root() override {
    Branch& b = top_branch();
    settle(b);
    if (!b.has_split) b.lits = level0_lits();
    close(b);
    auto s = side(b);
    // The variables that are not in the search
    std::vector<char> seen(conf.compile_nvars + 1, 0);
    for (const auto& c : conf.compile_lit_map) for (const int l : c) seen[std::abs(l)] = 1;
    for (const auto& [l, id] : conf.lrat_unit_ids) {
      seen[std::abs(l)] = 1;
      s.lits.push_back(l);
      s.hints.push_back(id);
    }
    std::vector<char> shown(conf.compile_nvars + 1, !conf.compile_projected);
    for (const uint32_t v : conf.compile_proj) shown[v] = 1;
    for (int v = 1; v <= (int)conf.compile_nvars; v++) if (!seen[v]) (shown[v] ? s.free : s.chosen).push_back(v);
    cert.root(s);
    done = true;
  }

  void do_finalize_and_write(const bool /*unsat*/) override {
    if (!done) cert.no_model();
    verb_print(1, "[unicert] cache hits: " << hits << " entries refused: " << refused << " weakened: " << weakened);
    if (weakened) verb_print(1, "[unicert] weaken: lines " << cert.holes_written << " witnesses " << cert.witnesses
        << " (reused " << cert.witnesses_reused << ", true variables " << cert.witness_vars << ")"
        << " assumed literals " << weak_lits << " not first " << weak_not_first
        << (cert.holes_failed ? " FAILED: " + cert.holes_why : std::string()));
    if (tracking_bce() || cert.unblock_lines) verb_print(1, "[unicert] bce: unblock lines " << cert.unblock_lines
        << " clauses back " << cert.backs_written << " (partners left out " << cert.backs_dropped << ") already in " << cert.backs_present << " failed " << cert.backs_failed << " (at free variables " << cert.pre_failed << ")"
        << " not back " << cert.missing + cert.unknown);
  }

private:
  [[nodiscard]] bool holes() const { return conf.unicert_holes && cert.knows_problem(); }
  [[nodiscard]] bool all_false(const std::vector<Lit>& ls) const {
    return std::all_of(ls.begin(), ls.end(), [&](Lit l) { return counter.val(l) == F_TRI; });
  }

  // The hit of `node`, whose literals `lits` are not all false now, as a component that assumes only what its clauses need:
  // the false literals outside of it of the clauses of the problem that have a variable of it and are not true now. They are
  // false now, and `lits` becomes them
  int weaken(const int node, const Comp& c, std::vector<Lit>& lits) {
    weakened++;
    const int pn = cert.problem_nvars();
    const std::vector<int> inside = mark_inside(c);
    std::vector<int> assumed;
    std::vector<Lit> now;
    for (const int v : inside) for (const uint32_t k : pocc[v]) {
      if (pcl_mark[k] == pstamp) continue;
      pcl_mark[k] = pstamp;
      const auto& cl = *cert.clause_of(k);
      bool sat = false;
      for (const int q : cl) if (const auto g = search_lit(q); g && counter.is_true(*g)) sat = true;
      if (sat) continue;
      for (const int q : cl) {
        if (pvar_mark[std::abs(q)] == pstamp) continue;
        const auto g = search_lit(q);
        if (!g || !counter.is_false(*g) || plit_mark[pn + q] == pstamp) continue;
        // The certificate has only the first of equivalent literals in assumptions
        if (first_of(*g) != q) { weak_not_first++; continue; }
        plit_mark[pn + q] = pstamp;
        assumed.push_back(q);
        now.push_back(*g);
      }
    }
    weak_lits += assumed.size();
    // The clauses with a variable of it that BCE blocked when it was counted, the earliest first
    std::vector<std::tuple<uint64_t, int, int>> all;
    if (const auto it = node_blocked.find(node); it != node_blocked.end()) all = it->second;
    std::sort(all.begin(), all.end());
    std::vector<int> blocked;
    for (const auto& [seq, cl, l] : all) {
      blocked.push_back(cl);
      blocked.push_back(l);
    }
    const int r = cert.weaken(node, assumed, inside, first_of(lits), blocked);
    lits = std::move(now);
    return r;
  }
  std::vector<uint32_t> bce_of;  // of each clause of the problem: its number in BCE
  std::vector<std::tuple<uint64_t, int, int>> made_blocked;  // of build_level_node(): seq, clause, pivot
  std::unordered_map<int, std::vector<std::tuple<uint64_t, int, int>>> node_blocked;
  std::vector<std::vector<uint32_t>> pocc;  // of each variable of the problem: its clauses
  // Marks the variables of the problem of c with pstamp, and gives them
  std::vector<int> mark_inside(const Comp& c) {
    const int pn = cert.problem_nvars();
    if (pocc.empty()) {
      pocc.assign((size_t)pn + 1, {});
      for (size_t k = 0; k < cert.num_problem_clauses(); k++)
        for (const int q : *cert.clause_of((int64_t)k)) if (std::abs(q) <= pn && (pocc[std::abs(q)].empty() || pocc[std::abs(q)].back() != k)) pocc[std::abs(q)].push_back((uint32_t)k);
      pvar_mark.assign((size_t)pn + 1, 0);
      plit_mark.assign(2 * (size_t)pn + 1, 0);
      pcl_mark.assign(cert.num_problem_clauses(), 0);
    }
    ++pstamp;
    std::vector<int> inside;
    all_vars_in_comp(c, it) {
      if (gone(*it)) continue;
      for (const int l : same_as(*it)) if (std::abs(l) <= pn && pvar_mark[std::abs(l)] != pstamp) {
        pvar_mark[std::abs(l)] = pstamp;
        inside.push_back(std::abs(l));
      }
    }
    return inside;
  }
  // The clauses with a variable of c that BCE blocks now, as seq, clause, pivot: if c is weakened later, they are made true
  // by their pivots
  std::vector<std::tuple<uint64_t, int, int>> blocked_touching(const Comp& c) {
    std::vector<std::tuple<uint64_t, int, int>> r;
    const BCE* bce = tracking_bce();
    if (!bce) return r;
    if (bce_of.empty()) {
      bce_of.assign(cert.num_problem_clauses(), UINT32_MAX);
      const auto& ana = counter.comp_manager->get_ana();
      for (uint32_t id = 0; id < ana.bce_fid_count(); id++) {
        const int64_t f = ana.bce_fid_of(id) - 1;
        if (f >= 0 && f < (int64_t)bce_of.size()) bce_of[f] = id;
      }
    }
    const auto& ana = counter.comp_manager->get_ana();
    std::vector<uint32_t> todo;
    auto add = [&](const uint32_t id) {
      const int64_t k = ana.bce_fid_of(id) - 1;
      if (k < 0 || k >= (int64_t)pcl_mark.size() || pcl_mark[k] == pstamp) return;
      pcl_mark[k] = pstamp;
      // a blocked clause that is true by the trail is left to the witness
      if (!(bce->state()[id] & BCE::BLOCKED) || bce->satisfied(id)) return;
      r.push_back({bce->seq_of(id), (int)k, hidden(bce->pivot_of(id).to_visual_int())});
      todo.push_back(id);
    };
    for (const int v : mark_inside(c)) for (const uint32_t k : pocc[v]) {
      if (pcl_mark[k] == pstamp || bce_of[k] == UINT32_MAX) continue;
      add(bce_of[k]);
    }
    // and the blocked clauses that they were blocked by, and so on
    while (!todo.empty()) {
      const uint32_t id = todo.back();
      todo.pop_back();
      for (const uint32_t d : bce->with_lit(bce->pivot_of(id).neg())) add(d);
    }
    return r;
  }
  std::unordered_map<const Comp*, std::vector<std::tuple<uint64_t, int, int>>> found_touch;
  std::vector<uint64_t> pvar_mark, plit_mark, pcl_mark;
  uint64_t pstamp = 0;
  uint64_t weakened = 0, weak_lits = 0, weak_not_first = 0;

  struct Kid {
    int node = -1;            // the component's number in the log
    std::vector<Lit> lits;    // that have to be false
  };
  struct Branch {
    std::vector<int> lits;    // of its component
    bool has_split = false;
    std::vector<Kid> kids;
    std::vector<int> free;    // in the input's numbering, as the next one
    std::vector<int> chosen;
    std::vector<int> free_hidden;      // with clauses blocked on them
    std::vector<UniCert::Back> backs;  // blocked on them
    std::vector<int> pre_free;         // see settle()
    std::vector<UniCert::Back> pre_backs;
    LratLog::Branch why;      // once it is closed
  };
  struct Level {
    std::array<Branch, 2> branches;
    int leaf = -1;            // the node, if the SAT oracle solved it
  };
  Branch& top_branch() { return levels[counter.dec_level()].branches[counter.decisions.top().is_right_branch()]; }

  static void clear(Branch& b) {
    b.lits.clear();
    b.has_split = false;
    b.kids.clear();
    b.free.clear();
    b.chosen.clear();
    b.backs.clear();
    b.free_hidden.clear();
    b.pre_free.clear();
    b.pre_backs.clear();
    b.why = LratLog::Branch();
  }

  // A branch with clauses blocked on its free hidden variables: first the component of its children with all its free
  // variables, as free ones, so that no clause is true by them; then the blocked clauses go back, the latest first; and then
  // the literals of the branch. No clause that BCE saw as true by the trail is there yet when they go back
  void settle(Branch& b) {
    if (b.backs.empty()) {
      for (const int v : b.free_hidden) b.chosen.push_back(v);
      b.free_hidden.clear();
      return;
    }
    b.pre_free = b.free;
    // free_hidden has literals: a hidden variable can be the negation of its variable in the input
    for (const int l : b.free_hidden) b.pre_free.push_back(std::abs(l));
    for (const int l : b.chosen) b.pre_free.push_back(std::abs(l));
    b.free.clear();
    b.chosen.clear();
    b.free_hidden.clear();
    b.pre_backs = latest_first(std::move(b.backs));
    b.backs.clear();
  }

  [[nodiscard]] const BCE* tracking_bce() const {
    if (!counter.comp_manager) return nullptr;
    const BCE* b = counter.comp_manager->get_ana().get_bce();
    return b && b->tracking() ? b : nullptr;
  }
  mutable std::vector<int> ganak_of;  // of each variable of the certificate's problem: the literal of the search that it is, 0: none
  // The literal of the search that a literal of the certificate's problem is, none if it has none
  [[nodiscard]] std::optional<Lit> search_lit(const int q) const {
    if (ganak_of.empty()) {
      ganak_of.assign((size_t)conf.compile_nvars + 1, 0);
      for (uint32_t v = 1; v <= conf.compile_lit_map.size(); v++)
        for (const int pl : same_as(v)) if ((size_t)std::abs(pl) < ganak_of.size()) ganak_of[std::abs(pl)] = pl > 0 ? (int)v : -(int)v;
    }
    const int g = (size_t)std::abs(q) < ganak_of.size() ? ganak_of[std::abs(q)] : 0;
    if (g == 0) return std::nullopt;
    const int gl = q > 0 ? g : -g;
    return Lit((uint32_t)std::abs(gl), gl > 0);
  }
  // A blocked clause, with what the trail says now about it and the clauses with its negated pivot (see UniCert::Back)
  [[nodiscard]] UniCert::Back back_of(const BCE& b, const uint32_t cl) const {
    UniCert::Back r;
    r.clause = counter.comp_manager->get_ana().bce_fid_of(cl) - 1;
    r.lit = hidden(b.pivot_of(cl).to_visual_int());
    r.seq = b.seq_of(cl);
    r.sat = b.satisfied(cl);
    // The clauses with the negated pivot that are true now: they come back from above
    for (const uint32_t d : b.with_lit(b.pivot_of(cl).neg())) {
      if (d == cl || !b.satisfied(d)) continue;
      const int64_t f = counter.comp_manager->get_ana().bce_fid_of(d) - 1;
      const auto* pd = f >= 0 ? cert.clause_of(f) : nullptr;
      if (!pd) continue;
      // The literal that is true since the lowest level: its variable is outside the most components above
      int best = -1;
      std::pair<int32_t, uint32_t> at_best{INT32_MAX, 0};
      for (size_t k = 0; k < pd->size(); k++) {
        const auto l = search_lit((*pd)[k]);
        if (!l || !counter.is_true(*l)) continue;
        const auto& vd = counter.var(*l);
        const std::pair<int32_t, uint32_t> at{vd.decision_level, vd.sublevel};
        if (best < 0 || at < at_best) { best = (int)k; at_best = at; }
      }
      if (best >= 0) r.sat_partners.push_back({f, best});
    }
    std::sort(r.sat_partners.begin(), r.sat_partners.end());
    // Which of its literals are false now, as the certificate numbers them
    if (const auto* pc = cert.clause_of(r.clause)) {
      for (size_t k = 0; k < pc->size() && k < 64; k++)
        if (const auto l = search_lit((*pc)[k]); l && counter.is_false(*l)) r.falses |= 1ULL << k;
    }
    return r;
  }
  // Clauses go back in the reverse order of their removal
  static std::vector<UniCert::Back> latest_first(std::vector<UniCert::Back> bs) {
    std::sort(bs.begin(), bs.end(), [](const auto& x, const auto& y) { return x.seq > y.seq; });
    bs.erase(std::unique(bs.begin(), bs.end(), [](const auto& x, const auto& y) { return x.seq == y.seq; }), bs.end());
    return bs;
  }

  // As malloc rounds it
  static uint64_t bytes_of(const std::vector<Lit>& ls) { return ls.capacity() == 0 ? 0 : (ls.capacity() * sizeof(Lit) + 8 + 15) / 16 * 16; }
  void count_bytes() {
    constexpr uint64_t map_node = (sizeof(void*) + sizeof(decltype(cached)::value_type) + 8 + 15) / 16 * 16;
    counter.stats.lemma_bytes = lits_bytes + cached.size() * map_node + cached.bucket_count() * sizeof(void*);
  }

  // The reasons of the branch, while it is on the trail
  void close(Branch& b) {
    std::vector<LratLog::Lemma> kids;
    for (const auto& k : b.kids) kids.push_back({0, 0, k.lits});
    const Lit dec = counter.dec_level() == 0 ? Lit() : counter.top_dec_lit();
    b.why = counter.lrat->close_branch(counter.dec_level(), dec, counted_lits(b.lits), kids, counter.var_data);
    b.why.hints.resize(b.why.hints.size() - kids.size());  // of the children themselves
  }

  // The literals of the input that are the same as this variable. None if Arjun's autarky set them: then the clauses of the problem
  // do not have them, Arjun's part of the certificate defines them, and do_finalize_root() sets them
  [[nodiscard]] const std::vector<int>& same_as(const uint32_t v) const { return conf.compile_lit_map.at(v - 1); }
  [[nodiscard]] bool gone(const uint32_t v) const { return same_as(v).empty(); }
  // Where the certificate would need such a variable. No certificate is written
  [[noreturn]] static void unsupported(const uint32_t v, const char* why) {
    std::cerr << "ERROR: --unicert: variable " << v << " of the search, that Arjun's autarky set, " << why << std::endl;
    std::exit(EXIT_FAILURE);
  }
  [[nodiscard]] int first_of(const Lit l) const {
    if (gone(l.var())) unsupported(l.var(), "is in a decision or a clause");
    return l.sign() ? same_as(l.var())[0] : -same_as(l.var())[0];
  }
  [[nodiscard]] std::vector<int> first_of(const std::vector<Lit>& ls) const {
    std::vector<int> r;
    for (const Lit l : ls) r.push_back(first_of(l));
    return r;
  }
  [[nodiscard]] int hidden(const int l) const {
    if (gone((uint32_t)std::abs(l))) unsupported((uint32_t)std::abs(l), "is in a branch");
    release_assert(same_as(std::abs(l)).size() == 1);  // the others would be shown
    return first_of(Lit((uint32_t)std::abs(l), l > 0));
  }

  void add_lit(const Lit l, UniCert::Side& s) const {
    const auto& c = same_as(l.var());
    if (c.empty()) unsupported(l.var(), "is in a branch");
    for (size_t i = 0; i < c.size(); i++) {
      const int x = l.sign() ? c[i] : -c[i];
      s.lits.push_back(x);
      if (i > 0) s.hints.push_back(conf.lrat_equiv_ids.at(x));
    }
  }

  [[nodiscard]] UniCert::Side side(const Branch& b) const {
    UniCert::Side s;
    s.hints = b.why.hints;
    s.free = b.free;
    s.chosen = b.chosen;
    s.pre_free = b.pre_free;
    s.pre_backs = b.pre_backs;
    for (const int l : b.lits) {
      const uint32_t v = std::abs(l);
      if (v < counter.indep_support_end || v == b.why.dec.var()) add_lit(Lit(v, l > 0), s);
      else s.chosen.push_back(hidden(l));
    }
    for (const auto& k : b.kids) s.kids.push_back(k.node);
    return s;
  }

  // Shown variables that are equivalent, and otherwise free: two ways
  int free_class(const uint32_t v) {
    const auto it = free_classes.find(v);
    if (it != free_classes.end()) return it->second;
    UniCert::Side yes, no;
    add_lit(Lit(v, true), yes);
    add_lit(Lit(v, false), no);
    return free_classes[v] = cert.split({}, first_of(Lit(v, true)), yes, no);
  }

  UniCert& cert;
  const CounterConfiguration& conf;
  std::vector<Level> levels;
  std::unordered_map<int, std::vector<Lit>> cached;  // by node: the literals that have to be false
  std::unordered_map<uint32_t, int> free_classes;
  UniCert::Side witness;
  std::unordered_map<const Comp*, std::vector<UniCert::Back>> found;  // of each component on the stack: blocked on it
  std::vector<UniCert::Back> hit_backs;                                // of the component that is in the cache
  Kid compiled;                               // of build_level_node()
  bool done = false;
  uint64_t lits_bytes = 0;  // of cached
  uint64_t hits = 0;
  uint64_t refused = 0;
};

std::unique_ptr<Compiler> make_unicert_compiler(Counter& counter) { return std::make_unique<UniCertCompiler>(counter); }

}
