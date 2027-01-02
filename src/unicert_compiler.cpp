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

#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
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
      compiled.node = cert.split(first_of(assumed), first_of(left.why.dec), side(left), side(right));
      compiled.lits = std::move(assumed);
    }
  }

  void do_record_comp_node() override {
    counter.comp_manager->set_comp_node(counter.decisions.top().super_comp(), compiled.node);
    if (!conf.do_use_cache) return;
    auto& to = cached[compiled.node];
    to = compiled.lits;
    to.shrink_to_fit();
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
  // A variable that Arjun's autarky set is in no clause: do_finalize_root() has its input variables
  void do_free_proj_var(const uint32_t v) override { if (!gone(v)) top_branch().chosen.push_back(hidden((int)v)); }
  void do_cache_hit(const int node) override {
    release_assert(node >= 0);
    hits++;
    top_branch().kids.push_back({node, cached.at(node)});
  }

  // A learnt clause can make a component depend on literals that are not false at every hit
  bool node_usable(const int node) override {
    const auto& ls = cached.at(node);
    const bool ok = std::all_of(ls.begin(), ls.end(), [&](Lit l) { return counter.val(l) == F_TRI; });
    if (!ok) refused++;
    return ok;
  }

  void keep_nodes(const std::vector<int>& nodes) override {
    auto live = nodes;
    std::sort(live.begin(), live.end());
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
    verb_print(1, "[unicert] cache hits: " << hits << " entries refused: " << refused);
  }

private:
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
    b.why = LratLog::Branch();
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
  Kid compiled;                               // of build_level_node()
  bool done = false;
  uint64_t lits_bytes = 0;  // of cached
  uint64_t hits = 0;
  uint64_t refused = 0;
};

std::unique_ptr<Compiler> make_unicert_compiler(Counter& counter) { return std::make_unique<UniCertCompiler>(counter); }

}
