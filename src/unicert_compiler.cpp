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
#include <bit>
#include <cstdlib>
#include <map>
#include <optional>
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
    if (b.unsat) return close_unsat(b);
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
      // It backjumps on every conflict, so a branch that is left has models, unless a sweep found none: then there is
      // its lemma, and only for the other side there is a component
      const auto& top = counter.decisions.top();
      for (const bool b : {false, true}) release_assert(top.side_unsat(b) == l.branches[b].unsat.has_value());
      release_assert(top.is_right_branch() || !left.unsat);
      if (right.unsat) close_unsat(right);
      else {
        if (!right.has_split) right.lits = cur_level_lits();
        close(right);
      }
      if (left.unsat || right.unsat) return build_unsat_side(left, right);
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
    cache(compiled.node, compiled.lits);
  }

  void do_attach_to_parent() override {
    Branch& b = levels[counter.dec_level() - 1].branches[(counter.decisions.end() - 2)->is_right_branch()];
    if (compiled.node <= -2) set_unsat(b, {unsat_ids.at(compiled.node), compiled.lits});
    else b.kids.push_back(compiled);
  }

  void do_branch_reset() override {
    // the SAT oracle's levels are not here
    if (counter.dec_level() < (int)levels.size()) clear(top_branch());
  }

  void do_free_var(const uint32_t v) override {
    const auto& c = same_as(v);
    if (c.size() == 1) top_branch().free.push_back(std::abs(c[0]));
    else top_branch().kids.push_back({free_class(v), {}});
  }
  void do_free_proj_var(const uint32_t v) override { top_branch().chosen.push_back(hidden((int)v)); }
  void do_cache_hit(const int node) override {
    release_assert(node >= 0 || node <= -2);
    hits++;
    if (node <= -2) {
      unsat_hits++;
      set_unsat(top_branch(), {unsat_ids.at(node), cached.at(node)});
    }
    else top_branch().kids.push_back({node, cached.at(node)});
  }

  // A component that the sweeps counted, or found UNSAT, gets its proof from a search of its own here: a decision, unit
  // propagation, the parts that are left as components of their own, and a cache. It follows nothing that the sweep
  // did. A part assumes that the literals of its clauses outside it are false: the clauses are open, so these are false
  // wherever the part is there, and its proof can be used for all of them. A side without a model gets a lemma: its
  // decision and those outside literals, from which the clauses that propagate and break give a conflict.
  // false: not within the budget, nothing is used
  bool do_swept_cert(const SweptCert& c) override {
    SweptProver p(*this, c);
    const auto top = p.run();
    if (!top) {
      swept_gave_up++;
      return false;
    }
    if (top->live) {
      release_assert(top->count == c.count);
      top_branch().kids.push_back({top->node, top->lits});
      if (conf.do_use_cache) {
        counter.comp_manager->set_comp_node(c.comp, top->node);
        cache(top->node, top->lits);
      }
    } else {
      release_assert(c.count == 0);
      swept_unsat++;
      set_unsat(top_branch(), {top->lemma, top->lits});
      if (conf.do_use_cache) {
        const int node = unsat_node(top->lemma);
        counter.comp_manager->set_comp_node(c.comp, node);
        cache(node, top->lits);
      }
    }
    return true;
  }

  struct SweptProver {
    using Mask = uint64_t;
    struct Res {
      bool live = false;
      int node = -1;            // -1: no component (no variables)
      int64_t lemma = 0;        // if not live
      uint64_t count = 0;
      std::vector<Lit> lits;    // live: that have to be false, else those of the lemma, all false
    };
    UniCertCompiler& u;
    const SweptCert& c;
    const unsigned n;
    std::vector<int8_t> val;                 // local var: -1 unassigned, 0, 1
    std::vector<std::vector<uint32_t>> occ;  // local var: its clauses
    std::vector<Lit> trail;                  // local lits: Lit(v, value)
    std::map<std::pair<Mask, std::vector<uint32_t>>, Res> done;
    uint64_t work = 0;
    struct Stop {};

    SweptProver(UniCertCompiler& _u, const SweptCert& _c) : u(_u), c(_c), n(_c.nvars), val(n, -1), occ(n) {
      for (uint32_t j = 0; j < c.clauses->size(); j++)
        for (Mask m = (*c.clauses)[j].vars(); m; m &= m - 1) occ[std::countr_zero(m)].push_back(j);
    }
    std::optional<Res> run() {
      try { return solve(n == 64 ? ~Mask(0) : (Mask(1) << n) - 1); } catch (const Stop&) { return std::nullopt; }
    }
    void charge(const uint64_t k) { if ((work += k) > c.budget) throw Stop{}; }

    const frontier::Clause& cl(const uint32_t j) const { return (*c.clauses)[j]; }
    bool sat(const uint32_t j) const {
      for (Mask m = cl(j).vars(); m; m &= m - 1) {
        const unsigned v = std::countr_zero(m);
        if (val[v] != -1 && (val[v] == 1) == ((cl(j).pos >> v) & 1)) return true;
      }
      return false;
    }
    // The clauses of W that are open
    std::vector<uint32_t> open_of(const Mask W) {
      std::vector<uint32_t> r;
      for (Mask m = W; m; m &= m - 1) for (const uint32_t j : occ[std::countr_zero(m)]) r.push_back(j);
      std::sort(r.begin(), r.end());
      r.erase(std::unique(r.begin(), r.end()), r.end());
      std::erase_if(r, [&](uint32_t j) { return sat(j); });
      charge(r.size() + 1);
      return r;
    }
    // The literals of the clauses that are not on the variables of W: all are false
    void outside(const uint32_t j, const Mask W, std::vector<Lit>& to) const {
      for (const Lit l : (*c.lits)[j]) if (!in(l.var(), W)) to.push_back(l);
    }
    bool in(const uint32_t var, const Mask W) const {
      const auto* p = std::lower_bound(c.vars, c.vars + n, var);
      return p != c.vars + n && *p == var && ((W >> (p - c.vars)) & 1);
    }
    static void unique(std::vector<Lit>& ls) {
      std::sort(ls.begin(), ls.end());
      ls.erase(std::unique(ls.begin(), ls.end()), ls.end());
    }
    Lit global(const unsigned v, const bool value) const { return Lit(c.vars[v], value); }

    // A side: x = b, then propagation over the open clauses. Its lits, the clauses of these in order, or the clause that breaks
    struct Side {
      std::vector<Lit> lits;        // global, true
      std::vector<uint32_t> why;    // clauses
      int64_t broken = -1;          // clause
    };
    Side propagate(const std::vector<uint32_t>& open, const unsigned x, const bool b) {
      Side s;
      auto set = [&](unsigned v, bool value) { val[v] = value; trail.push_back(Lit(v, value)); s.lits.push_back(global(v, value)); };
      set(x, b);
      bool again = true;
      while (again && s.broken == -1) {
        again = false;
        charge(open.size());
        for (const uint32_t j : open) {
          if (sat(j)) continue;
          int unit = -1, left = 0;
          for (Mask m = cl(j).vars(); m; m &= m - 1) {
            const unsigned v = std::countr_zero(m);
            if (val[v] == -1) { left++; unit = (int)v; }
          }
          if (left == 0) { s.broken = j; break; }
          if (left == 1) {
            set(unit, (cl(j).pos >> unit) & 1);
            s.why.push_back(j);
            again = true;
          }
        }
      }
      return s;
    }
    void undo(const size_t to) {
      while (trail.size() > to) { val[trail.back().var()] = -1; trail.pop_back(); }
    }

    Res solve(const Mask W) {
      const auto open = open_of(W);
      auto key = std::make_pair(W, open);
      if (const auto it = done.find(key); it != done.end()) return it->second;
      // the variable in most open clauses
      unsigned x = 0;
      size_t most = 0;
      for (Mask m = W; m; m &= m - 1) {
        const unsigned v = std::countr_zero(m);
        size_t k = 0;
        for (const uint32_t j : occ[v]) k += !sat(j);
        if (k >= most && (k > most || most == 0)) { most = k; x = v; }
      }
      Res r;
      std::vector<Lit> A;
      for (const uint32_t j : open) outside(j, W, A);
      unique(A);
      // per side: live with its Side of the certificate and count, or the lemma that it has no model
      UniCert::Side sides[2];
      bool live[2];
      uint64_t counts[2] = {0, 0};
      int64_t kill[2] = {0, 0};
      std::vector<Lit> kill_lits[2];
      for (int t = 0; t < 2; t++) {
        const bool b = t == 0;
        const size_t mark = trail.size();
        Side s = propagate(open, x, b);
        std::vector<int64_t> hints;
        for (const uint32_t j : s.why) hints.push_back((*c.ids)[j]);
        // What gives the lemma of this side, if it has no model: its decision, and the outside literals of the clauses
        auto dead = [&](const int64_t last, const std::vector<Lit>& last_lits) {
          auto& k = kill_lits[t];
          k.push_back(global(x, !b));
          for (const uint32_t j : s.why) outside(j, W, k);
          for (const Lit l : last_lits) if (!in(l.var(), W)) k.push_back(l);
          unique(k);
          hints.push_back(last);
          kill[t] = u.swept_lemma(k, hints);
          live[t] = false;
        };
        if (s.broken != -1) dead((*c.ids)[s.broken], (*c.lits)[s.broken]);
        else {
          Mask rest = W;
          for (size_t i = mark; i < trail.size(); i++) rest &= ~(Mask(1) << trail[i].var());
          // the parts of what is left, over the clauses that are still open
          UniCert::Side& side = sides[t];
          uint64_t cnt = 1;
          bool ok = true;
          Mask todo = rest;
          while (todo && ok) {
            const unsigned v0 = std::countr_zero(todo);
            Mask part = Mask(1) << v0, grow = part;
            while (grow) {
              const unsigned v = std::countr_zero(grow);
              grow &= grow - 1;
              for (const uint32_t j : occ[v]) if (!sat(j)) {
                const Mask add = cl(j).vars() & rest & ~part;
                part |= add;
                grow |= add;
              }
            }
            charge(std::popcount(part));
            todo &= ~part;
            if (part == (Mask(1) << v0) && std::none_of(occ[v0].begin(), occ[v0].end(), [&](uint32_t j) { return !sat(j); })) {
              // in no open clause: free
              const auto& cls = u.same_as(c.vars[v0]);
              if (cls.size() == 1) side.free.push_back(std::abs(cls[0]));
              else side.kids.push_back(u.free_class(c.vars[v0]));
              cnt *= 2;
              continue;
            }
            const Res k = solve(part);
            if (!k.live) {
              dead(k.lemma, k.lits);
              ok = false;
            } else {
              cnt *= k.count;
              if (k.node != -1) side.kids.push_back(k.node);
            }
          }
          if (ok) {
            live[t] = true;
            counts[t] = cnt;
            side.hints = hints;
            for (const Lit l : s.lits) u.add_lit(l, side);
          }
        }
        undo(mark);
      }
      if (live[0] && live[1]) {
        r.live = true;
        r.count = counts[0] + counts[1];
        r.node = u.swept_node(u.first_of(A), u.first_of(global(x, true)), sides[0], sides[1]);
      } else if (live[0] || live[1]) {
        const int t = live[0] ? 0 : 1;
        r.live = true;
        r.count = counts[t];
        sides[t].hints.insert(sides[t].hints.begin(), kill[!t]);
        r.node = u.swept_node(u.first_of(A), 0, sides[t], {});
      } else {
        std::vector<Lit> k;
        for (int t = 0; t < 2; t++) for (const Lit l : kill_lits[t]) if (l.var() != c.vars[x]) k.push_back(l);
        unique(k);
        r.lemma = u.swept_lemma(k, {kill[0], kill[1]});
        A = std::move(k);
      }
      r.lits = std::move(A);
      return done[std::move(key)] = r;
    }
  };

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
      witness.chosen.push_back(hidden(counter.val(*it) == F_TRI ? -(int)*it : (int)*it));
  }
  void do_sat_witness_apply() override {
    // The oracle makes its level itself, do_new_decision_level() does not see it
    if ((int)levels.size() <= counter.dec_level()) levels.resize(counter.dec_level() + 1);
    levels[counter.dec_level()].leaf = cert.imply({}, witness);
  }

  void do_finalize_root() override {
    Branch& b = top_branch();
    release_assert(!b.unsat);  // the search only runs if there is a model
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
    verb_print(1, "[unicert] swept components: their proofs have " << swept_new << " components and " << swept_lemmas_new
      << " lemmas, UNSAT components " << swept_unsat << ", UNSAT branches " << unsat_branches
      << " (one side " << unsat_sides << ", both " << unsat_levels << ", cache hits " << unsat_hits << "), no proof within the budget " << swept_gave_up);
  }

private:
  struct Kid {
    int node = -1;            // the component's number in the log
    std::vector<Lit> lits;    // that have to be false
  };
  // A clause whose literals are all false
  struct Unsat {
    int64_t id = 0;
    std::vector<Lit> lits;
  };
  struct Branch {
    std::vector<int> lits;    // of its component
    bool has_split = false;
    // Has no model: a kid's lemma, and once it is closed, its own: the negated decision, and literals of lower levels
    std::optional<Unsat> unsat;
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
    b.unsat.reset();
  }

  static void set_unsat(Branch& b, Unsat u) { if (!b.unsat) b.unsat = std::move(u); }

  int unsat_node(const int64_t id) {
    const int node = -2 - (int)unsat_ids.size();
    unsat_ids[node] = id;
    return node;
  }

  void cache(const int node, const std::vector<Lit>& lits) {
    auto& to = cached[node];
    to = lits;
    to.shrink_to_fit();
    lits_bytes += bytes_of(to);
    count_bytes();
  }

  // The lemma of a branch without a model, while it is on the trail: from its decision, and the literals of lower
  // levels, its kid's lemma follows
  void close_unsat(Branch& b) {
    unsat_branches++;
    const Lit dec = counter.dec_level() == 0 ? Lit() : counter.top_dec_lit();
    auto why = counter.lrat->close_branch(counter.dec_level(), dec, {}, {{0, b.unsat->id, b.unsat->lits}}, counter.var_data);
    std::vector<Lit> cl = std::move(why.lits);
    if (dec.var() != 0) cl.push_back(dec.neg());
    b.unsat = Unsat{counter.lrat->derive(0, cl, why.hints), std::move(cl)};
  }

  // The states of sweeps, once for all sweeps: the same component is often part of many
  template <class T> static void key_of(std::string& k, const std::vector<T>& xs) {
    k += std::to_string(xs.size());
    for (const auto x : xs) { k += ','; k += std::to_string((int64_t)x); }
    k += ';';
  }
  int swept_node(const std::vector<int>& assumed, const int decision, const UniCert::Side& yes, const UniCert::Side& no) {
    std::string k;
    key_of(k, assumed);
    k += std::to_string(decision) + ';';
    for (const auto* s : {&yes, &no}) {
      key_of(k, s->lits);
      key_of(k, s->chosen);
      key_of(k, s->free);
      key_of(k, s->hints);
      key_of(k, s->kids);
    }
    // Only to share: forgotten now and then, so that it does not grow without bound
    if (swept_nodes.size() >= max_shared) swept_nodes.clear();
    const auto [it, fresh] = swept_nodes.try_emplace(std::move(k), 0);
    if (fresh) {
      it->second = decision == 0 ? cert.imply(assumed, yes) : cert.split(assumed, decision, yes, no);
      swept_new++;
    }
    return it->second;
  }
  int64_t swept_lemma(const std::vector<Lit>& lits, const std::vector<int64_t>& hints) {
    std::string k;
    std::vector<uint32_t> raw;
    for (const Lit l : lits) raw.push_back(l.raw());
    key_of(k, raw);
    key_of(k, hints);
    if (swept_lemmas.size() >= max_shared) swept_lemmas.clear();
    const auto [it, fresh] = swept_lemmas.try_emplace(std::move(k), 0);
    if (fresh) {
      it->second = counter.lrat->derive(0, lits, hints);
      swept_lemmas_new++;
    }
    return it->second;
  }

  // One side has no model: the other one's component, where its lemma gives the decision. Or neither has one: then the
  // two lemmas give one without the decision
  void build_unsat_side(Branch& left, Branch& right) {
    const uint32_t dec = counter.top_dec_lit().var();
    new_mark();
    std::vector<Lit> assumed;
    auto add = [&](const std::vector<Lit>& ls) {
      for (const Lit x : ls) if (x.var() != dec && comp_mark[x.var()] != mark) {
        comp_mark[x.var()] = mark;
        assumed.push_back(x);
      }
    };
    if (left.unsat && right.unsat) {
      add(left.unsat->lits);
      add(right.unsat->lits);
      unsat_levels++;
      compiled.node = unsat_node(counter.lrat->derive(0, assumed, {left.unsat->id, right.unsat->id}));
      compiled.lits = std::move(assumed);
      return;
    }
    Branch& ok = left.unsat ? right : left;
    const Branch& bad = left.unsat ? left : right;
    add(ok.why.lits);
    add(bad.unsat->lits);
    auto s = side(ok);
    s.hints.insert(s.hints.begin(), bad.unsat->id);
    unsat_sides++;
    compiled.node = cert.imply(first_of(assumed), s);
    compiled.lits = std::move(assumed);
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

  // The literals of the input that are the same as this variable
  [[nodiscard]] const std::vector<int>& same_as(const uint32_t v) const { return conf.compile_lit_map.at(v - 1); }
  [[nodiscard]] int first_of(const Lit l) const { return l.sign() ? same_as(l.var())[0] : -same_as(l.var())[0]; }
  [[nodiscard]] std::vector<int> first_of(const std::vector<Lit>& ls) const {
    std::vector<int> r;
    for (const Lit l : ls) r.push_back(first_of(l));
    return r;
  }
  [[nodiscard]] int hidden(const int l) const {
    release_assert(same_as(std::abs(l)).size() == 1);  // the others would be shown
    return first_of(Lit((uint32_t)std::abs(l), l > 0));
  }

  void add_lit(const Lit l, UniCert::Side& s) const {
    const auto& c = same_as(l.var());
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
  std::unordered_map<int, int64_t> unsat_ids;         // nodes -2, -3, ..: components without a model, their lemmas
  static constexpr size_t max_shared = 1 << 20;
  std::unordered_map<std::string, int> swept_nodes;        // a state of a sweep, as its record: its component
  std::unordered_map<std::string, int64_t> swept_lemmas;   // a lemma of a state without a model, as its clause and hints
  uint64_t swept_new = 0, swept_lemmas_new = 0, swept_unsat = 0, swept_gave_up = 0, unsat_branches = 0;
  uint64_t unsat_sides = 0, unsat_levels = 0, unsat_hits = 0;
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
