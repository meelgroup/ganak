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

#include "compiler.hpp"
#include "counter.hpp"
#include "bdnnf/bdnnf_trim.hpp"
#include "bdnnf/ddnnf.hpp"
#include <filesystem>
#include <sstream>

#include <unordered_map>
#include <vector>

namespace GanakInt {

// Trivial no-op compiler: every event is ignored (the public hooks in the
// base class short-circuit on `active_` before any virtual dispatch, so this
// class doesn't even need to override the do_* methods).
struct NullCompiler final : public Compiler {};

// Real compiler: bridges the engine's search events to a streamed DDNNFCircuit.
// It is a friend of Counter (see counter.hpp) so it can read the search state
// (trail, decisions, components) it needs to label arcs and decompose nodes.
class DDNNFCompiler final : public Compiler {
public:
  DDNNFCompiler(Counter& _counter, const std::string& _fname)
      : counter(_counter), fname(_fname) {
    active_ = true;
    const auto& c = counter.get_conf();
    bdnnf::Defs defs;
    defs.nodes = c.compile_def_nodes;
    defs.defs = c.compile_defs;
    circuit = std::make_unique<DDNNFCircuit>(fname, std::max(c.compile_nvars, counter.nVars()),
        c.compile_lit_map, c.compile_root_units, c.compile_root_free, std::move(defs),
        c.compile_projected, c.compile_proj, c.compile_meta, c.compile_frame, c.compile_uncompressed);
    if (!c.certify_fname.empty() && !c.lrat_equiv_ids.empty()) {
      circuit->counted.assign(c.compile_nvars + 1, !c.compile_projected);
      for (const uint32_t v : c.compile_proj) circuit->counted[v] = 1;
    }
    SLOW_DEBUG_DO(if (!c.certify_fname.empty())
      circuit->on_arc = [this](int node, size_t arc, const auto& lits, const auto& kids) { counter.lrat->has_arc(node, arc, lits, kids); });
    bool check = counter.get_conf().compile_check;
    SLOW_DEBUG_DO(check = true);
    // Unprojected, ganak's ORs are smooth: both arcs cover the comp's vars.
    if (check) circuit->enable_check(counter.get_indep_support_end() > counter.nVars());
  }

  void do_new_decision_level() override {
    circuit->on_new_level(counter.dec_level());
    if (proving()) {
      if ((int)lemmas.size() <= counter.dec_level()) {
        lemmas.resize(counter.dec_level() + 1);
        left_branch.resize(counter.dec_level() + 1);
      }
      for (auto& l : lemmas[counter.dec_level()]) l.clear();
    }
  }

  void do_save_left_lits() override {
    // d-DNNF: capture left-branch literals before the trail is undone.
    const int lev = counter.dec_level();
    circuit->ensure_level(lev);
    circuit->left_lits[lev] = cur_level_lits();
    if (proving()) left_branch[lev] = close_branch(lev, 0);
  }

  void do_build_level_node() override {
    // Build this level's OR node before the trail is undone (to read the right
    // branch's literals). The result is held until record_comp_node() /
    // attach_to_parent() consume it.
    const int lev = counter.dec_level();
    circuit->ensure_level(lev);
    const auto right_lits = circuit->has_split[lev][1] ? circuit->split_lits[lev][1] : cur_level_lits();
    const auto& left_lits = circuit->has_split[lev][0] ? circuit->split_lits[lev][0] : circuit->left_lits[lev];
    auto& top = counter.decisions.top();
    circuit->ensure_level(lev);
    // SAT-oracle leaf: level solved by the SAT solver, which recorded a witness for
    // the synthesized vars. Use that leaf instead of an OR over (stale) children.
    if (int ov = circuit->take_override(lev); ov >= 0) {
      compiled_node = ov;
      // its lits are all projected out: always true for the proof
      if (proving()) compiled_lemma = {ov, ov == circuit->true_node ? 0 : define(ov, 0), {}};
      if (circuit->checker())
        circuit->check_covers(ov, {}, {}, comp_vars(), "SAT witness of level " + std::to_string(lev));
      return;
    }
    // A zero count only means UNSAT when unweighted (or at a non-projected
    // level, where counts are existence): weights can make a SAT branch zero,
    // and its circuit must not depend on the weights.
    auto dead = [&](bool b) {
      return top.side_unsat(b) || (top.is_zero(b) && (!counter.weighted() || !top.is_indep));
    };
    int left  = dead(0) ? circuit->false_node : circuit->mk_and(circuit->children[lev][0]);
    int right = dead(1) ? circuit->false_node : circuit->mk_and(circuit->children[lev][1]);
    std::vector<DDNNFCircuit::Arc> arcs;
    if (left  != circuit->false_node) arcs.push_back(DDNNFCircuit::Arc{left,  left_lits});
    if (right != circuit->false_node) arcs.push_back(DDNNFCircuit::Arc{right, right_lits});
    VERBOSE_DEBUG_DO({
      std::cerr << "[OR-build] lev=" << lev << " super_comp_id=" << top.super_comp() << " super_vars={";
      const auto& sc = counter.comp_manager->get_super_comp(top);
      all_vars_in_comp(sc, vp) std::cerr << " " << *vp;
      std::cerr << " } left_lits={";
      for (int l : circuit->left_lits[lev]) std::cerr << " " << l;
      std::cerr << " } right_lits={";
      for (int l : right_lits) std::cerr << " " << l;
      std::cerr << " } left_kid=" << left << " right_kid=" << right << "\n";
    });
    if (circuit->checker()) {
      const auto cv = comp_vars();
      const std::vector<int>* lits_of[2] = {&left_lits, &right_lits};
      const int kid_of[2] = {left, right};
      for (int b = 0; b < 2; b++) {
        if (kid_of[b] == circuit->false_node) continue;
        circuit->check_covers(kid_of[b], *lits_of[b], circuit->free_nonproj[lev][b], cv,
            std::string(b ? "right" : "left") + " arc of level " + std::to_string(lev));
      }
    }
    // --compile backjumps on every conflict, so a branch that is left has models
    release_assert(!proving() || arcs.size() == 2);
    compiled_node = circuit->mk_or(std::move(arcs));
    if (proving()) {
      auto& lr = *counter.lrat;
      const auto l = lr.branch_lemma(compiled_node, left_branch[lev], defs_above(left, compiled_node, lev, 0));
      compiled_lemma = lr.join(l, close_branch(lev, 1), defs_above(right, compiled_node, lev, 1));
    }
    if (circuit->checker()) {
      circuit->add_scope(compiled_node, circuit->free_nonproj[lev][0]);
      circuit->add_scope(compiled_node, circuit->free_nonproj[lev][1]);
    }
    // The node must count what ganak counted for this level.
    if (circuit->checker() && !counter.weighted() && top.is_indep) {
      std::stringstream ss;
      ss << *top.total_model_count();
      circuit->checker()->expect_count((uint64_t)compiled_node, ss.str());
    }
  }

  void do_record_comp_node() override {
    counter.comp_manager->set_comp_node(counter.decisions.top().super_comp(), compiled_node);
    if (proving()) cache_lemma(compiled_lemma);
  }

  void do_attach_to_parent() override {
    circuit->add_child(counter.dec_level() - 1,
        (counter.decisions.end() - 2)->is_right_branch(), compiled_node);
    if (proving()) add_lemma(counter.dec_level() - 1, (counter.decisions.end() - 2)->is_right_branch(), compiled_lemma);
  }

  // The lits are taken when the branch is split into components: that is the
  // assignment its count is based on. A conflict that backjumps here resets the
  // branch, which re-splits it.
  void do_comps_split() override {
    const int lev = counter.dec_level();
    circuit->ensure_level(lev);
    const bool b = counter.decisions.top().is_right_branch();
    circuit->split_lits[lev][b] = cur_level_lits();
    circuit->has_split[lev][b] = 1;
  }

  void do_branch_reset() override {
    // Mirror zero_out_branch_sol(): drop the current branch's children, as Ganak
    // discards its count to re-explore.
    const int lev = counter.dec_level();
    circuit->ensure_level(lev);
    circuit->children[lev][counter.decisions.top().is_right_branch()].clear();
    circuit->free_nonproj[lev][counter.decisions.top().is_right_branch()].clear();
    // the SAT oracle's levels have no lemmas
    if (proving() && lev < (int)lemmas.size()) lemmas[lev][counter.decisions.top().is_right_branch()].clear();
  }

  void do_free_var(uint32_t v) override {
    // From the analyzer on a free var (factor two = OR(v, -v)).
    circuit->add_child(counter.dec_level(), counter.decisions.top().is_right_branch(),
        DDNNFCircuit::mk_free_var((int)v));
  }

  // A free var outside the projection counts once: no node, unless it stands for
  // several input vars, which must then get one consistent value (a witness).
  void do_free_proj_var(uint32_t v) override {
    const int n = circuit->mk_witness_var((int)v);
    const int lev = counter.dec_level();
    const bool b = counter.decisions.top().is_right_branch();
    if (n != circuit->true_node) {
      circuit->add_child(lev, b, n);
      // its lits are all projected out: always true for the proof
      if (proving()) add_lemma(lev, b, {n, define(n, 0), {}});
    } else if (circuit->checker()) {
      circuit->ensure_level(lev);
      circuit->free_nonproj[lev][b].push_back((int)v);
    }
  }

  void do_cache_hit(int node) override {
    // A cached component must have its sub-DAG recorded (set_comp_node in
    // backtrack); a missing node would silently undercount, so fail loudly.
    release_assert(node >= 0); // d-DNNF cache hit with no recorded compile node
    circuit->add_child(counter.dec_level(), counter.decisions.top().is_right_branch(), node);
    if (proving()) add_lemma(counter.dec_level(), counter.decisions.top().is_right_branch(), cached_lemmas.at(node));
  }

  // What a state of the sweep computes: `units` and `node`, given that `lits` are
  // false. `hints` derive the units and the node, or a conflict if it is false_node.
  struct Swept {
    int node = 0;
    std::vector<int> units;
    std::vector<Lit> lits;
    std::vector<int64_t> hints;
  };

  // a's lits, then b's, each once and without those of var v
  std::vector<Lit> join_lits(const std::vector<Lit>& a, const std::vector<Lit>& b, const uint32_t v) {
    new_mark();
    comp_mark[v] = mark;
    std::vector<Lit> r;
    for (const auto* ls : {&a, &b}) for (const Lit l : *ls) if (comp_mark[l.var()] != mark) {
      comp_mark[l.var()] = mark;
      r.push_back(l);
    }
    return r;
  }

  Swept sweep_state(const uint32_t v, const std::array<const Swept*, 2>& to) {
    const Lit dec[2] = {Lit(v, true), Lit(v, false)};
    const bool dead[2] = {to[0]->node == circuit->false_node, to[1]->node == circuit->false_node};
    Swept r;
    if (proving()) r.lits = join_lits(to[0]->lits, to[1]->lits, v);
    if (dead[0] != dead[1]) {
      const Swept& live = *to[dead[0]];
      r.node = live.node;
      r.units = live.units;
      r.units.push_back(dec[dead[0]].to_visual_int());
      if (proving()) {
        r.hints = to[dead[1]]->hints;
        const size_t before = r.hints.size();
        // clauses can share a level-0 unit
        for (const int64_t h : live.hints)
          if (std::find(r.hints.begin(), r.hints.begin() + before, h) == r.hints.begin() + before) r.hints.push_back(h);
      }
      return r;
    }
    if (dead[0]) r.node = circuit->false_node;
    else {
      std::vector<DDNNFCircuit::Arc> arcs(2);
      for (int b = 0; b < 2; b++) {
        arcs[b].child = to[b]->node;
        arcs[b].lits = to[b]->units;
        arcs[b].lits.push_back(dec[b].to_visual_int());
      }
      r.node = circuit->mk_or(std::move(arcs));
    }
    if (proving()) {
      auto& lr = *counter.lrat;
      const int node = dead[0] ? 0 : r.node;
      auto hints = to[0]->hints;
      if (node != 0) hints.push_back(define(node, 0));
      auto first = join_lits(to[0]->lits, {}, v);
      first.push_back(dec[1]);
      const int64_t id = lr.derive(node, first, hints);
      hints = {id};
      hints.insert(hints.end(), to[1]->hints.begin(), to[1]->hints.end());
      if (node != 0) hints.push_back(define(node, 1));
      r.hints = {lr.derive(node, r.lits, hints)};
    }
    return r;
  }

  // Each state becomes a decision node, or only a literal if one side is dead.
  // The lemmas follow from the component's own clauses, so they hold at every cache hit.
  void do_swept(const SweptComp& c) override {
    std::vector<Swept> broken(c.cls.size() + 1);
    for (auto& s : broken) s.node = circuit->false_node;
    for (size_t i = 0; i < c.cls.size(); i++) { broken[i].lits = c.cls[i].lits; broken[i].hints = c.cls[i].hints; }
    std::vector<Swept> below(1);
    below[0].node = circuit->true_node;
    for (auto layer = c.trace.rbegin(); layer != c.trace.rend(); ++layer) {
      std::vector<Swept> cur;
      cur.reserve(layer->next.size());
      for (const auto& next : layer->next) {
        std::array<const Swept*, 2> to;
        for (int b = 0; b < 2; b++)
          to[b] = next[b] >= 0 ? &below[next[b]] : &broken[proving() ? ~next[b] : 0];
        cur.push_back(sweep_state(c.vars[layer->var], to));
      }
      below = std::move(cur);
    }
    const Swept& top = below.at(0);
    release_assert(top.node != circuit->false_node);
    const int node = circuit->wrap_lits(top.node, top.units);
    if (circuit->checker()) {
      circuit->check_covers(node, {}, {}, std::vector<int>(c.vars, c.vars + c.nvars), "swept comp");
      if (!c.count.empty()) circuit->checker()->expect_count((uint64_t)node, c.count);
    }
    if (proving()) {
      LratLog::Lemma l{node, 0, top.lits};
      if (top.units.empty()) l.id = top.hints.at(0);
      else {
        auto hints = top.hints;
        hints.push_back(define(node, 0));
        l.id = counter.lrat->derive(node, top.lits, hints);
      }
      add_lemma(counter.dec_level(), counter.decisions.top().is_right_branch(), l);
      cache_lemma(std::move(l));
    }
    circuit->add_child(counter.dec_level(), counter.decisions.top().is_right_branch(), node);
    if (counter.conf.do_use_cache) counter.comp_manager->set_comp_node(c.comp, node);
  }

  // A learnt clause can make a lemma depend on literals that are not false at every hit
  bool node_usable(const int node) override {
    const auto it = cached_lemmas.find(node);
    release_assert(it != cached_lemmas.end());
    const auto& ls = it->second.lits;
    const bool ok = std::all_of(ls.begin(), ls.end(), [&](Lit l) { return counter.val(l) == F_TRI; });
    if (ok) hits++;
    else refused++;
    return ok;
  }

  void keep_nodes(const std::vector<int>& nodes) override {
    auto live = nodes;
    std::sort(live.begin(), live.end());
    std::erase_if(cached_lemmas, [&](const auto& kv) {
      if (std::binary_search(live.begin(), live.end(), kv.first)) return false;
      lits_bytes -= bytes_of(kv.second);
      return true;
    });
    cached_lemmas.rehash(0);
    count_lemma_bytes();
  }

  void do_sat_witness_capture(int sat_start_dec_level) override {
    // Record the SAT oracle's witness for this component's non-projection vars
    // before backtracking. That includes the optional indep ones: the oracle
    // sets those too, and nothing else would give them a value (issue #131).
    sat_witness.clear();
    all_vars_in_comp(counter.comp_manager->get_super_comp(counter.decisions.at(sat_start_dec_level)), it) {
      uint32_t const v = *it;
      if (v >= counter.indep_support_end && counter.val(v) != X_TRI)
        sat_witness.push_back(Lit(v, counter.val(v) == T_TRI).to_visual_int());
    }
  }

  void do_sat_witness_apply() override {
    // This SAT level's node is the witness leaf.
    circuit->set_override(counter.dec_level(), circuit->wrap_lits(circuit->true_node, sat_witness));
  }

  void do_finalize_root() override {
    circuit->ensure_level(0);
    // Level 0 starts on the right branch (init_decision_stack), so top-level
    // components accumulate there.
    const bool b = counter.decisions.top().is_right_branch();
    int inner = circuit->mk_and(circuit->children[0][b]);
    // Like every level, level 0's lits are those of its (last) split: a unit
    // learnt later is recorded by the level whose split saw it.
    const auto lits = circuit->has_split[0][b] ? circuit->split_lits[0][b] : level0_lits();
    if (circuit->checker() && inner != circuit->false_node)
      circuit->check_covers(inner, lits, circuit->free_nonproj[0][b], comp_vars(), "root");
    circuit->root = circuit->wrap_lits(inner, lits);
    if (!proving()) return;
    auto& lr = *counter.lrat;
    LratLog::Lemma top{circuit->root, 0, {}};
    if (circuit->root != circuit->true_node) {
      std::vector<int64_t> defs;
      if (is_new_and(0, b)) defs.push_back(define(inner, 0));
      if (circuit->root != inner) defs.push_back(define(circuit->root, 0));
      const auto br = lr.close_branch(0, Lit(), counted_lits(lits), lemmas[0][b], counter.var_data);
      top = lr.branch_lemma(circuit->root, br, defs);
    }
    if (circuit->finish_root()) top = lr.with_units(circuit->root, top);
    // the checker needs no proof for a circuit that is just true
    if (circuit->root != circuit->true_node) lr.root(top);
  }

  void do_finalize_and_write(bool unsat) override {
    if (unsat) circuit->root = circuit->false_node;
    circuit->finish();
    const auto& conf = counter.get_conf();
    uint64_t nodes = circuit->num_nodes(), edges = circuit->num_edges();
    if (proving()) {
      auto blocks = counter.lrat->close();
      if (conf.certify_trim && std::filesystem::is_regular_file(fname) && std::filesystem::is_regular_file(conf.certify_fname)) {
        try {
          const auto st = bdnnf::Trim::in_place(fname, conf.certify_fname, std::move(blocks), conf.compile_frame);
          nodes = st.nodes_kept;
          edges = st.edges_kept;
          verb_print(1, "[certify] needed: " << st.nodes_kept << " of " << st.nodes << " nodes, " << st.steps_kept << " of " << st.steps << " steps");
        } catch (const std::exception& e) {
          std::cerr << "ERROR: trimming the proof failed: " << e.what() << std::endl;
          std::_Exit(EXIT_FAILURE);
        }
      }
    }
    verb_print(1, "[compile] wrote " << fname << ": " << nodes << " nodes, " << edges << " edges" << size_of_file(fname));
    if (!unsat && proving()) verb_print(1, "[certify] cache hits: " << hits << " entries refused: " << refused << " lemmas left: " << cached_lemmas.size());
    if (proving()) verb_print(1, "[certify] wrote " << conf.certify_fname << size_of_file(conf.certify_fname));
  }

private:
  // --certify
  std::vector<std::array<std::vector<LratLog::Lemma>, 2>> lemmas = std::vector<std::array<std::vector<LratLog::Lemma>, 2>>(1);  // of the children, by level and branch
  std::vector<LratLog::Branch> left_branch = std::vector<LratLog::Branch>(1);
  LratLog::Lemma compiled_lemma;
  std::unordered_map<int, LratLog::Lemma> cached_lemmas;  // by node
  uint64_t lits_bytes = 0;  // of cached_lemmas
  uint64_t hits = 0;
  uint64_t refused = 0;  // cache entries whose lemma did not apply
  [[nodiscard]] bool proving() const { return counter.lrat != nullptr; }

  // As malloc rounds it
  static uint64_t bytes_of(const LratLog::Lemma& l) {
    return l.lits.capacity() == 0 ? 0 : (l.lits.capacity() * sizeof(Lit) + 8 + 15) / 16 * 16;
  }
  void count_lemma_bytes() {
    constexpr uint64_t map_node = (sizeof(void*) + sizeof(decltype(cached_lemmas)::value_type) + 8 + 15) / 16 * 16;
    counter.stats.lemma_bytes = lits_bytes + cached_lemmas.size() * map_node + cached_lemmas.bucket_count() * sizeof(void*);
  }
  void cache_lemma(LratLog::Lemma l) {
    if (!counter.conf.do_use_cache) return;
    auto& to = cached_lemmas[l.node];
    lits_bytes -= bytes_of(to);
    to = std::move(l);
    lits_bytes += bytes_of(to);
    count_lemma_bytes();
  }

  // Of an arc, the lits that the proof sees: those on the projection
  [[nodiscard]] std::vector<Lit> counted_lits(const std::vector<int>& ls) const {
    std::vector<Lit> r;
    for (int l : ls) if ((uint32_t)std::abs(l) < counter.indep_support_end) r.emplace_back((uint32_t)std::abs(l), l > 0);
    return r;
  }
  int64_t define(const int node, const size_t arc) {
    const auto it = circuit->merged.find(DDNNFCircuit::arc_key(node, arc));
    if (it == circuit->merged.end()) return counter.lrat->define(node, arc);
    const int64_t id = counter.lrat->define(node, arc, it->second);
    circuit->merged.erase(it);
    return id;
  }
  void add_lemma(const int lev, const bool b, const LratLog::Lemma& l) {
    if (l.node != circuit->true_node) lemmas[lev][b].push_back(l);
  }
  LratLog::Branch close_branch(const int lev, const bool b) {
    const auto lits = counted_lits(circuit->has_split[lev][b] ? circuit->split_lits[lev][b]
                              : b ? cur_level_lits() : circuit->left_lits[lev]);
    return counter.lrat->close_branch(lev, counter.top_dec_lit(), lits, lemmas[lev][b], counter.var_data);
  }
  // Did mk_and() on the branch's children make a node?
  [[nodiscard]] bool is_new_and(const int lev, const bool b) const {
    const auto& ch = circuit->children[lev][b];
    return ch.size() > 1 || (ch.size() == 1 && ch[0] < 0);
  }
  std::vector<int64_t> defs_above(const int kid, const int node, const int lev, const bool b) {
    std::vector<int64_t> r;
    if (is_new_and(lev, b)) r.push_back(define(kid, 0));
    r.push_back(define(node, b));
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
      else if (circuit->checker() && counter.var(*it).decision_level < counter.dec_level()) {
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
  std::vector<uint32_t> comp_mark;
  uint32_t mark = 0;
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
  std::string fname;
  std::unique_ptr<DDNNFCircuit> circuit;
  int compiled_node = -1;       // node built by build_level_node(), consumed downstream
  std::vector<int> sat_witness; // DIMACS lits of synthesized (Y) vars from the SAT oracle
};

std::unique_ptr<Compiler> make_null_compiler() {
  return std::make_unique<NullCompiler>();
}

std::unique_ptr<Compiler> make_ddnnf_compiler(Counter& counter, const std::string& fname) {
  return std::make_unique<DDNNFCompiler>(counter, fname);
}

}
