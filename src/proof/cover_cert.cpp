// SPDX-License-Identifier: MIT

#include "cover_cert.hpp"

#include <cryptominisat5/cryptominisat.h>

#include <algorithm>
#include <charconv>
#include <cstdlib>
#include <map>
#include <unordered_map>
#include <utility>
#include <vector>

#include "proof/sat_proof.hpp"

using namespace GanakInt;
using Address = RouteCert::Address;
using CMSat::l_False;
using CMSat::l_True;
using CMSat::lbool;

namespace {

struct Stop { const char* why; };

using Clause = std::vector<int>;
using Clauses = std::vector<Clause>;

void add_num(std::string& s, const int64_t x) {
  char num[24];
  s.append(num, std::to_chars(num, num + sizeof(num), x).ptr);
}

void add_list(std::string& s, const std::vector<int>& xs) {
  s += '[';
  for (size_t i = 0; i < xs.size(); i++) {
    if (i > 0) s += ',';
    add_num(s, xs[i]);
  }
  s += ']';
}

CMSat::Lit lit_of(const int l) { return CMSat::Lit((uint32_t)std::abs(l) - 1, l < 0); }

// A step of a proof by unit propagation, as the library takes it: hints are numbers of clauses, those of the formula first
struct Rup {
  Clause clause;
  std::vector<int64_t> hints;
};

class Writer {
public:
  Writer(RouteCert& _cert, const cover_cert::Limits& _limits, cover_cert::Stats& _stats, const std::string& _temp,
         const WitnessRecord* _record)
    : cert(_cert), out(_cert.out), f(_cert.formula()), limits(_limits), stats(_stats), temp(_temp), record(_record),
      allowed(_record && !_record->guarded.empty() ? _limits.cube_work : _limits.work) {}

  Address run() {
    n = (int)f.nvars;
    shown.assign(n + 1, 0);
    for (const int v : f.shown) {
      if (v < 1 || v > n) throw Stop{"a variable is out of range"};
      shown[v] = 1;
    }
    for (const auto& c : *f.clauses) {
      charge(c.size() + 1);
      if (c.empty()) throw Stop{"an empty clause"};
      for (const int l : c) if (l == 0 || std::abs(l) > n) throw Stop{"a variable is out of range"};
    }
    block();
    if (record) {
      // The order of the shown variables in the problem is only known for the input
      if (out.started()) throw Stop{"the witnesses of a route are only for the input"};
      if (!record->guarded.empty()) return write_cubes(*record);
      plan();
      load(*record);
      return write_strategies();
    }
    try {
      find();
      return write();
    } catch (const Stop& stop) {
      if (begun || limits.strategies == 0 || std::string(stop.why) != "too many witnesses") throw;
    }
    // Ways to set the hidden variables that depend on the shown ones
    if (out.started()) throw Stop{"too many witnesses, and strategies are only for the input"};
    has_cube = false;
    cube.clear();
    witnesses.clear();
    question.clear();
    why.clear();
    plan();
    play();
    return write_strategies();
  }

  bool begun = false;  // there is something to take back

private:
  void charge(const uint64_t units) {
    stats.work += units;
    if (stats.work > allowed) throw Stop{"it takes too long"};
  }

  // --- Clauses that are blocked on a hidden variable go, in `drops`. If the time for this runs out, the rest stays
  void block() {
    const auto& cls = *f.clauses;
    const size_t m = cls.size();
    const uint64_t until = stats.work + (limits.work - stats.work) / 4;
    std::vector<std::vector<uint32_t>> occ(2 * (size_t)n + 1);  // of the literals of hidden variables
    for (size_t i = 0; i < m; i++)
      for (const int l : cls[i]) if (!shown[std::abs(l)]) occ[n + l].push_back((uint32_t)i);
    alive.assign(m, 1);
    std::vector<char> queued(m, 1);
    std::vector<uint32_t> todo(m);
    for (size_t i = 0; i < m; i++) todo[i] = (uint32_t)(m - 1 - i);
    std::vector<int> mark(2 * (size_t)n + 1, -1);  // mark[n+l] is i: l is in clause i
    std::string others;
    while (!todo.empty() && stats.work < until) {
      const uint32_t i = todo.back();
      todo.pop_back();
      queued[i] = 0;
      const auto& c = cls[i];
      stats.work += c.size() + 1;
      for (const int l : c) mark[n + l] = (int)i;
      for (size_t p = 0; p < c.size() && alive[i]; p++) {
        const int l = c[p];
        if (shown[std::abs(l)]) continue;
        others.clear();
        bool blocked = true;
        for (const uint32_t k : occ[n - l]) {
          stats.work++;
          if (!alive[k]) continue;
          const auto& d = cls[k];
          size_t q = 0;
          while (q < d.size() && (d[q] == -l || mark[n - d[q]] != (int)i)) q++;
          stats.work += q;
          if (q == d.size()) { blocked = false; break; }
          if (!others.empty()) others += ',';
          others += '[';
          add_num(others, k);
          others += ',';
          add_num(others, (int64_t)q);
          others += ']';
        }
        if (!blocked) continue;
        alive[i] = 0;
        if (!drops.empty()) drops += ',';
        drops += '[';
        add_num(drops, i);
        drops += ',';
        add_num(drops, (int64_t)p);
        drops += ",[";
        drops += others;
        drops += "]]";
        stats.dropped++;
        // A clause with the negation of a hidden literal of this one may be blocked now
        for (const int y : c) {
          if (shown[std::abs(y)]) continue;
          for (const uint32_t k : occ[n - y]) {
            stats.work++;
            if (alive[k] && !queued[k]) { queued[k] = 1; todo.push_back(k); }
          }
        }
      }
    }
    charge(0);
    for (size_t i = 0; i < m; i++) if (alive[i]) rest.push_back(cls[i]);
    stats.kept = rest.size();
  }

  // --- The witnesses, and the cube if there is one

  lbool solve(CMSat::SATSolver& s, const std::vector<CMSat::Lit>* assumptions = nullptr) {
    const uint64_t left = (allowed - stats.work) / 1000;
    if (left == 0) throw Stop{"it takes too long"};
    s.set_max_confl(left);
    const uint64_t before = s.get_sum_conflicts();
    const lbool r = s.solve(assumptions);
    charge(1000 * (s.get_sum_conflicts() - before) + 1000);
    if (r != l_True && r != l_False) throw Stop{"it takes too long"};
    return r;
  }

  void ask(const Clause& c, const int kind, const int witness, const int clause, const int place) {
    question.push_back(c);
    why += why.empty() ? "[" : ",[";
    add_num(why, kind);
    why += ',';
    add_num(why, witness);
    why += ',';
    add_num(why, clause);
    why += ',';
    add_num(why, place);
    why += ']';
  }

  void find() {
    const size_t m = rest.size();
    CMSat::SATSolver exact, open;
    exact.new_vars(n);
    open.new_vars(n);
    std::vector<CMSat::Lit> row;
    auto add = [&](CMSat::SATSolver& s, const Clause& c) {
      row.clear();
      for (const int l : c) row.push_back(lit_of(l));
      s.add_clause(row);
    };
    for (const auto& c : rest) {
      charge(c.size() + 1);
      add(exact, c);
    }
    std::vector<int> vars;
    for (int v = 1; v <= n; v++) if (shown[v]) vars.push_back(v);
    std::vector<CMSat::Lit> assumed;
    std::vector<char> used(n + 1);
    for (;;) {
      if (solve(open) == l_False) break;
      assumed.clear();
      {
        const auto& model = open.get_model();
        for (const int v : vars) assumed.emplace_back(v - 1, model[v - 1] != l_True);
      }
      charge(n);
      if (solve(exact, &assumed) == l_False) {
        reject(exact);
        Clause no;
        for (const int l : cube) no.push_back(-l);
        add(open, no);
        question.insert(question.begin(), no);
        why = why.empty() ? "[0,0,0,0]" : "[0,0,0,0]," + why;
        continue;
      }
      if (witnesses.size() == limits.witnesses) throw Stop{"too many witnesses"};
      const int j = (int)witnesses.size();
      const auto& model = exact.get_model();
      const int first = n + 1 + j * (int)m;
      if ((uint64_t)first + m > (1ULL << 28)) throw Stop{"the question is too large"};
      open.new_vars(m);
      Clause any(m);
      for (size_t c = 0; c < m; c++) any[c] = first + (int)c;
      ask(any, 1, j, 0, 0);
      add(open, any);
      Clause w;
      Clause two(2);
      for (size_t c = 0; c < m; c++) {
        const auto& cl = rest[c];
        charge(cl.size() + 1);
        size_t p = 0;
        while (p < cl.size() && (shown[std::abs(cl[p])] || (model[std::abs(cl[p]) - 1] == l_True) != (cl[p] > 0))) p++;
        if (p < cl.size()) {
          if (!used[std::abs(cl[p])]) {
            used[std::abs(cl[p])] = 1;
            w.push_back(cl[p]);
          }
          ask({-(first + (int)c)}, 2, j, (int)c, (int)p);
          add(open, question.back());
          continue;
        }
        for (p = 0; p < cl.size(); p++) {
          if (!shown[std::abs(cl[p])]) continue;  // false or not set in the witness
          bool before = false;
          for (size_t q = 0; q < p; q++) before = before || cl[q] == cl[p];
          if (before) continue;
          two[0] = -(first + (int)c);
          two[1] = -cl[p];
          ask(two, 3, j, (int)c, (int)p);
          add(open, two);
        }
      }
      for (const int l : w) used[std::abs(l)] = 0;
      witnesses.push_back(std::move(w));
    }
    stats.witnesses = (unsigned)witnesses.size();
    stats.cube = has_cube ? (int)cube.size() : -1;
  }

  // --- The proofs of the SAT solver

  // The steps that lead from the clauses to the empty one, which is the last. With `given` true literals: each step also has
  // their negations, so the last one says that they cannot all be true
  std::vector<Rup> refute(const Clauses& cls, const Clause& given) {
    std::vector<int64_t> number;  // of each clause that the solver gets, -1: one of `given`
    Clauses rows;
    std::vector<char> is_given(2 * (size_t)n_of(cls, given) + 1, 0);
    const int top = n_of(cls, given);
    for (size_t i = 0; i < cls.size(); i++) {
      Clause c = cls[i];
      charge(c.size() + 1);
      std::sort(c.begin(), c.end());
      c.erase(std::unique(c.begin(), c.end()), c.end());
      bool always = false;
      for (const int l : c) always = always || std::binary_search(c.begin(), c.end(), -l);
      if (always) continue;
      number.push_back((int64_t)i);
      rows.push_back(std::move(c));
    }
    for (const int l : given) {
      is_given[top + l] = 1;
      number.push_back(-1);
      rows.push_back({l});
    }
    SatProof log;
    CMSat::SATSolver solver;
    log.start(solver, temp, rows.size());
    solver.new_vars(top);
    std::vector<CMSat::Lit> row;
    for (const auto& c : rows) {
      row.clear();
      for (const int l : c) row.push_back(lit_of(l));
      if (!solver.add_clause(row)) break;
    }
    if (solve(solver) != l_False) throw Stop{"the SAT solver found no proof"};

    struct Step {
      Clause clause;
      std::vector<int64_t> hints;  // < inputs: a clause of cls, else inputs + a step; -1: nothing
      bool needed = false;
    };
    std::vector<Step> steps;
    std::unordered_map<int64_t, int64_t> place;
    const auto inputs = (int64_t)cls.size();
    bool bad = false;
    log.read([&](const int64_t id, const std::vector<int>& cl, const SatProof::Ids& hints, SatProof::Kind kind) {
      Step s;
      if (kind != SatProof::Kind::clause) bad = true;
      bool holds = false;  // with the given literals
      for (const int l : cl) {
        if (std::abs(l) > top) { bad = true; continue; }
        if (is_given[top + l]) holds = true;
        else if (!is_given[top - l]) s.clause.push_back(l);
      }
      for (const int64_t h : hints) {
        int64_t k = -1;
        if (h >= 1 && h <= (int64_t)rows.size()) k = number[(size_t)h - 1];
        else if (const auto it = place.find(h); it != place.end()) k = it->second;
        else bad = true;
        if (k != -1) s.hints.push_back(k);
      }
      // A step that holds anyway is not written, and as a hint it does nothing
      place[id] = holds ? -1 : inputs + (int64_t)steps.size();
      if (holds) return;
      for (const int l : given) s.clause.push_back(-l);
      steps.push_back(std::move(s));
    });
    if (bad || steps.empty()) throw Stop{"the proof of the SAT solver has a step that cannot be written"};
    if (steps.back().clause.size() != given.size()) throw Stop{"the proof of the SAT solver has a step that cannot be written"};
    steps.back().needed = true;
    std::vector<int64_t> at(steps.size(), -1);
    for (size_t i = steps.size(); i--;) {
      if (!steps[i].needed) continue;
      for (const int64_t h : steps[i].hints) if (h >= inputs) steps[(size_t)(h - inputs)].needed = true;
    }
    std::vector<Rup> result;
    for (size_t i = 0; i < steps.size(); i++) {
      if (!steps[i].needed) continue;
      charge(steps[i].clause.size() + steps[i].hints.size() + 1);
      at[i] = inputs + (int64_t)result.size();
      Rup r;
      r.clause = std::move(steps[i].clause);
      for (const int64_t h : steps[i].hints) r.hints.push_back(h < inputs ? h : at[(size_t)(h - inputs)]);
      result.push_back(std::move(r));
    }
    stats.steps += result.size();
    return result;
  }

  static int n_of(const Clauses& cls, const Clause& given) {
    int top = 0;
    for (const auto& c : cls) for (const int l : c) top = std::max(top, std::abs(l));
    for (const int l : given) top = std::max(top, std::abs(l));
    return top;
  }

  Address learn(const Address from, const std::vector<Rup>& steps) {
    if (steps.empty()) return from;
    std::string s = "[";
    for (size_t i = 0; i < steps.size(); i++) {
      s += i > 0 ? ",[" : "[";
      add_list(s, steps[i].clause);
      s += ",[";
      for (size_t k = 0; k < steps[i].hints.size(); k++) {
        if (k > 0) s += ',';
        add_num(s, steps[i].hints[k]);
      }
      s += "]]";
    }
    s += ']';
    const Address list = out.literal("list(Rup)", s);
    const Address to = out.apply("learn", {from, list});
    out.forget({from, list});
    return to;
  }

  Address write() {
    // The proofs first: nothing is written if one of them is not there
    std::vector<Rup> no_cube, no_answer;
    if (has_cube) no_cube = refute(rest, cube);
    int64_t empty = -1;
    for (size_t i = 0; i < question.size() && empty == -1; i++) if (question[i].empty()) empty = (int64_t)i;
    if (empty == -1) {
      no_answer = refute(question, {});
      empty = (int64_t)(question.size() + no_answer.size()) - 1;
    }

    const Address problem = cert.begin();
    begun = true;
    out.library("ganak");
    Address formula = out.apply("formula", {problem});
    Address implied = out.apply("start", {formula});
    Address reduced = -1, counted_of = problem;
    std::vector<Address> done;
    if (stats.dropped > 0) {
      const Address index = out.apply("index", {implied});
      const Address list = out.literal("list(Drop)", "[" + drops + "]");
      reduced = out.apply("hideBlocked", {index, problem, list});
      counted_of = out.apply("left", {reduced});
      out.forget({index, list, implied, formula});
      formula = out.apply("formula", {counted_of});
      implied = out.apply("start", {formula});
      done.push_back(counted_of);
    }
    const Address show = out.set(f.shown);
    implied = learn(implied, no_cube);
    std::string g = "[";
    add_num(g, n + (int64_t)witnesses.size() * (int64_t)rest.size());
    g += ",[";
    for (size_t i = 0; i < question.size(); i++) {
      if (i > 0) g += ',';
      add_list(g, question[i]);
    }
    g += "]]";
    const Address asked = out.literal("Formula", g);
    const Address refuted = learn(out.apply("start", {asked}), no_answer);
    const Address some = out.literal("bool", has_cube ? "true" : "false");
    std::string s;
    add_list(s, cube);
    const Address reject = out.literal("list(int)", s);
    const Address at = out.literal("int", std::to_string(has_cube ? rest.size() + no_cube.size() - 1 : 0));
    s = "[";
    for (size_t j = 0; j < witnesses.size(); j++) {
      if (j > 0) s += ',';
      add_list(s, witnesses[j]);
    }
    s += ']';
    const Address ws = out.literal("list(list(int))", s);
    const Address reasons = out.literal("list(Why)", "[" + why + "]");
    const Address e = out.literal("int", std::to_string(empty));
    const Address component = out.apply("covered", {implied, show, show, some, reject, at, ws, refuted, reasons, e});
    const Address determined = out.apply("same", {formula, show});
    Address counted = out.apply("whole", {component, determined, counted_of});
    for (const Address a : {implied, show, asked, refuted, some, reject, at, ws, reasons, e, component, determined, formula})
      done.push_back(a);
    if (reduced != -1) {
      const Address inner = counted;
      counted = out.apply("back", {reduced, inner});
      done.push_back(inner);
      done.push_back(reduced);
    }
    out.forget(done);
    return counted;
  }


  // --- Witnesses of a route that are guarded by cubes: the function cubes of cubes.lib. Where all literals of its cube are
  // true, a witness makes all clauses true, and the cubes leave no way to set the shown variables out: the clauses 'not in
  // this cube' have no model, which a SAT solver proves. So the problem has at least the count of the one without clauses,
  // and not more: with reduce, both are the same. The witnesses of a family share a base, so that the checker looks at each
  // clause once for the family, and for a witness only at the clauses that the base leaves open.
  Address write_cubes(const WitnessRecord& rec) {
    const size_t m = rest.size();
    std::vector<std::vector<uint32_t>> of(rec.bases.size());
    for (size_t j = 0; j < rec.guarded.size(); j++) {
      if (rec.guarded[j].family >= of.size()) throw Stop{"a witness of the route has no family"};
      of[rec.guarded[j].family].push_back((uint32_t)j);
    }
    auto hidden = [&](const int l) { return l != 0 && std::abs(l) <= n && !shown[std::abs(l)]; };
    std::vector<int> mark(2 * (size_t)n + 1, 0);  // mark[n+l] is s: l is true in the base or the witness with the number s
    int number = 0;
    std::vector<uint32_t> open;
    std::string families = "[";
    Clauses question;
    int64_t empty = -1;
    for (size_t g = 0; g < of.size(); g++) {
      if (of[g].empty()) continue;
      const int base = ++number;
      charge(rec.bases[g].size() + 1);
      for (const int l : rec.bases[g]) {
        if (!hidden(l) || mark[n - l] == base) throw Stop{"a witness of the route sets what it may not"};
        mark[n + l] = base;
      }
      families += families.size() > 1 ? ",[" : "[";
      add_list(families, rec.bases[g]);
      families += ",[";
      open.clear();
      for (size_t c = 0; c < m; c++) {
        const auto& cl = rest[c];
        charge(cl.size() + 1);
        size_t p = 0;
        while (p < cl.size() && mark[n + cl[p]] != base) p++;
        if (c > 0) families += ',';
        if (p == cl.size()) {
          open.push_back((uint32_t)c);
          families += "-1";
        } else add_num(families, (int64_t)p);
      }
      families += "],[";
      for (size_t i = 0; i < of[g].size(); i++) {
        const auto& w = rec.guarded[of[g][i]];
        const int s = ++number;
        charge(w.cube.size() + w.lits.size() + 1);
        Clause no;
        for (const int l : w.cube) {
          if (l == 0 || std::abs(l) > n || !shown[std::abs(l)]) throw Stop{"a cube of the route has a hidden variable"};
          mark[n + l] = s;
          no.push_back(-l);
        }
        for (const int l : w.lits) {
          if (!hidden(l) || mark[n - l] == s || mark[n - l] == base || mark[n + l] == base)
            throw Stop{"a witness of the route sets what it may not"};
          mark[n + l] = s;
        }
        for (const uint32_t c : open) {
          const auto& cl = rest[c];
          charge(cl.size() + 1);
          size_t p = 0;
          while (p < cl.size() && mark[n + cl[p]] != s && mark[n + cl[p]] != base) p++;
          if (p == cl.size()) throw Stop{"a witness of the route leaves a clause false"};
        }
        if (i > 0) families += ',';
        families += '[';
        add_list(families, w.cube);
        families += ',';
        add_list(families, w.lits);
        families += ']';
        if (families.size() > limits.bytes) throw Stop{"the proof is too large"};
        if (no.empty() && empty == -1) empty = (int64_t)question.size();
        question.push_back(std::move(no));
      }
      families += "]]";
      stats.families++;
    }
    families += ']';
    if (question.empty()) throw Stop{"no witness"};
    stats.guarded = question.size();
    std::vector<Rup> no_answer;
    if (empty == -1) {
      no_answer = refute(question, {});
      empty = (int64_t)(question.size() + no_answer.size()) - 1;
    }

    const Address problem = cert.begin();
    begun = true;
    out.library("ganak");
    Address formula = out.apply("formula", {problem});
    Address implied = out.apply("start", {formula});
    Address blocked = -1, counted_of = problem;
    std::vector<Address> done;
    if (stats.dropped > 0) {
      const Address index = out.apply("index", {implied});
      const Address list = out.literal("list(Drop)", "[" + drops + "]");
      blocked = out.apply("hideBlocked", {index, problem, list});
      counted_of = out.apply("left", {blocked});
      out.forget({index, list, implied, formula});
      formula = out.apply("formula", {counted_of});
      implied = out.apply("start", {formula});
      done.push_back(counted_of);
      done.push_back(blocked);
    }
    out.forget({formula});
    // Q: the problem without clauses. The problem has at most its count (a), Q has its own (b), and at most that of the
    // problem (c)
    std::string s;
    add_list(s, Clause(f.shown.begin(), f.shown.end()));
    const Address show_list = out.literal("list(int)", s);
    const Address ids = out.literal("list(int)", "[]");
    const Address q = out.apply("pick", {implied, ids, show_list});
    const Address a = out.apply("follows", {counted_of, implied, q, ids});
    out.forget({implied, ids, show_list});
    const Address nvars = out.literal("int", std::to_string(n));
    const Address none = out.literal("list(Def)", "[]");
    const Address b = out.apply("define", {q, nvars, none});
    out.forget({nvars, none});
    const Address list = out.literal("list(Family)", families);
    std::string().swap(families);
    s = "[";
    add_num(s, n);
    s += ",[";
    for (size_t i = 0; i < question.size(); i++) {
      if (i > 0) s += ',';
      add_list(s, question[i]);
    }
    s += "]]";
    const Address asked = out.literal("Formula", s);
    const Address refuted = learn(out.apply("start", {asked}), no_answer);
    const Address e = out.literal("int", std::to_string(empty));
    const Address c = out.apply("cubes", {q, counted_of, list, refuted, e});
    out.forget({list, asked, refuted, e});
    const Address reduced = out.apply("reduce", {a, b, c});
    out.forget({a, b, c});
    // The count of Q: one witness that sets nothing, and a question with the empty clause
    formula = out.apply("formula", {q});
    implied = out.apply("start", {formula});
    const Address show = out.set(f.shown);
    s = "[";
    add_num(s, n);
    s += ",[[]]]";
    const Address trivial = out.literal("Formula", s);
    const Address unsat = out.apply("start", {trivial});
    const Address some = out.literal("bool", "false");
    const Address reject = out.literal("list(int)", "[]");
    const Address zero = out.literal("int", "0");
    const Address ws = out.literal("list(list(int))", "[[]]");
    const Address reasons = out.literal("list(Why)", "[[1,0,0,0]]");
    const Address component = out.apply("covered", {implied, show, show, some, reject, zero, ws, unsat, reasons, zero});
    const Address determined = out.apply("same", {formula, show});
    Address counted = out.apply("whole", {component, determined, q});
    for (const Address x : {formula, implied, show, trivial, unsat, some, reject, zero, ws, reasons, component, determined, q})
      done.push_back(x);
    Address inner = counted;
    counted = out.apply("back", {reduced, inner});
    done.push_back(inner);
    done.push_back(reduced);
    if (blocked != -1) {
      inner = counted;
      counted = out.apply("back", {blocked, inner});
      done.push_back(inner);
    }
    out.forget(done);
    return counted;
  }

  // --- Strategies. A strategy sets the hidden variables one after the other, in a fixed order. A clause belongs to the last
  // of its hidden variables: if all its other literals are false, it needs that variable to make it true. The variable gets
  // the value that its clauses need, and the value of the strategy's own model if they need none. Where clauses need both
  // values, the strategy fails. So each hidden variable is a circuit over the shown ones, and so is 'the strategy makes all
  // clauses true'. The question is then: can all strategies fail?
  //
  // The proof uses only what Arjun's part uses (follows, define, reduce). Q has the negated cube as its only clause, or no
  // clause. H is Q with definitions: the circuits, and each hidden variable as the value of the first strategy that makes all
  // clauses true. Each clause of the problem follows from H, so the problem has the count of Q, which covered gives.

  // A variable that is true exactly if all of `in` are. Its clauses in H: [-var, l] for each l of in, then [var, -in..]
  struct Def {
    int var;
    Clause in;
    int64_t at;  // the number of its first clause among those of all definitions
  };

  [[nodiscard]] int64_t two(const int d, const size_t k) const { return qn + defs[d].at + (int64_t)k; }
  [[nodiscard]] int64_t all(const int d) const { return qn + defs[d].at + (int64_t)defs[d].in.size(); }

  // Returns its plain in defs. In the solver, too, if there is one
  int define(const int var, Clause in, CMSat::SATSolver* s) {
    charge(in.size() + 1);
    if (defs.size() >= (1U << 27) || hsize > (1LL << 40)) throw Stop{"the circuits are too large"};
    defs.push_back({var, std::move(in), hsize});
    const auto& d = defs.back();
    hsize += (int64_t)d.in.size() + 1;
    if (s) {
      std::vector<CMSat::Lit> row;
      for (const int l : d.in) s->add_clause({lit_of(-d.var), lit_of(l)});
      row.push_back(lit_of(d.var));
      for (const int l : d.in) row.push_back(lit_of(-l));
      s->add_clause(row);
    }
    return (int)defs.size() - 1;
  }
  int gate(Clause in, CMSat::SATSolver* s) {
    if (last_var >= (1 << 28)) throw Stop{"the circuits are too large"};
    if (s) s->new_vars(1);
    return define(++last_var, std::move(in), s);
  }

  // The literal that is true exactly if all of these are: not taut a new gate
  int conj(Clause in, CMSat::SATSolver& s) {
    std::sort(in.begin(), in.end());
    in.erase(std::unique(in.begin(), in.end()), in.end());
    in.erase(std::remove(in.begin(), in.end(), truth), in.end());
    for (const int l : in) if (l == -truth || std::binary_search(in.begin(), in.end(), -l)) return -truth;
    if (in.empty()) return truth;
    if (in.size() == 1) return in[0];
    charge(in.size());
    const auto it = shared.find(in);
    if (it != shared.end()) return it->second;
    const int var = defs[gate(in, &s)].var;
    shared.emplace(std::move(in), var);
    return var;
  }

  // The order of the hidden variables, and the clauses of each. A variable that is the only one left in a clause comes next
  void plan() {
    const size_t m = rest.size();
    hid.assign(n + 1, -1);
    norm.assign(m, {});
    taut.assign(m, 0);
    std::vector<std::vector<uint32_t>> occ(n + 1);
    std::vector<int> left(m, 0);
    for (size_t c = 0; c < m; c++) {
      Clause& d = norm[c];
      d = rest[c];
      charge(d.size() + 1);
      std::sort(d.begin(), d.end(), [](const int a, const int b) { return std::abs(a) < std::abs(b) || (std::abs(a) == std::abs(b) && a < b); });
      d.erase(std::unique(d.begin(), d.end()), d.end());
      for (size_t k = 0; k + 1 < d.size(); k++) if (d[k] == -d[k + 1]) taut[c] = 1;
      if (taut[c]) continue;
      plain.push_back((int)c);
      for (const int l : d) {
        const int v = std::abs(l);
        if (shown[v]) continue;
        if (hid[v] == -1) hid[v] = 0;
        occ[v].push_back((uint32_t)c);
        left[c]++;
      }
    }
    std::vector<int> ready;
    std::vector<char> placed(n + 1, 0);
    auto only = [&](const size_t c) {
      for (const int l : norm[c]) if (!shown[std::abs(l)] && !placed[std::abs(l)]) ready.push_back(std::abs(l));
    };
    for (size_t c = m; c--;) if (!taut[c] && left[c] == 1) only(c);
    int next = 1;
    for (;;) {
      int v = 0;
      while (v == 0 && !ready.empty()) {
        if (!placed[ready.back()]) v = ready.back();
        ready.pop_back();
      }
      while (v == 0 && next <= n) {
        if (hid[next] == 0 && !placed[next]) v = next;
        else next++;
      }
      if (v == 0) break;
      placed[v] = 1;
      hid[v] = (int)order.size();
      order.push_back(v);
      for (const uint32_t c : occ[v]) {
        charge(1);
        if (--left[c] == 1) only(c);
        else if (left[c] == 0) charge(norm[c].size());
      }
    }
    bucket.assign(order.size(), {});
    for (size_t c = 0; c < m; c++) {
      if (taut[c]) continue;
      int last = -1;
      for (const int l : norm[c]) last = std::max(last, hid[std::abs(l)]);
      if (last >= 0) bucket[last].push_back((uint32_t)c);
    }
  }

  // What stands for the literal l of the problem in a strategy with the values a
  [[nodiscard]] int image(const std::vector<int>& a, const int l) const {
    const int v = std::abs(l);
    if (shown[v]) return l;
    return l > 0 ? a[hid[v]] : -a[hid[v]];
  }

  void play() {
    const size_t m = rest.size();
    CMSat::SATSolver exact, open;
    exact.new_vars(n);
    open.new_vars(n);
    last_var = n;
    std::vector<CMSat::Lit> row;
    for (const auto& c : rest) {
      charge(c.size() + 1);
      row.clear();
      for (const int l : c) row.push_back(lit_of(l));
      exact.add_clause(row);
    }
    truth = defs[gate({}, &open)].var;
    std::vector<int> vars;
    for (int v = 1; v <= n; v++) if (shown[v]) vars.push_back(v);
    std::vector<CMSat::Lit> assumed;
    Clause in, yes, no;
    for (;;) {
      if (solve(open) == l_False) break;
      assumed.clear();
      {
        const auto& model = open.get_model();
        for (const int v : vars) assumed.emplace_back(v - 1, model[v - 1] != l_True);
      }
      charge(n);
      if (solve(exact, &assumed) == l_False) {
        reject(exact);
        row.clear();
        for (const int l : cube) row.push_back(lit_of(-l));
        open.add_clause(row);
        continue;
      }
      if (values.size() == limits.strategies) throw Stop{"too many strategies"};
      const auto& model = exact.get_model();
      std::vector<int> a(order.size(), 0);
      for (size_t i = 0; i < order.size(); i++) {
        const int v = order[i];
        yes.clear();
        no.clear();
        for (const uint32_t c : bucket[i]) {
          in.clear();
          int mine = 0;
          for (const int l : norm[c]) {
            if (std::abs(l) == v) mine = l;
            else in.push_back(-image(a, l));
          }
          // All other literals are false: the clause needs v to be true (mine > 0), so v cannot be false
          (mine > 0 ? no : yes).push_back(-conj(in, open));
        }
        a[i] = model[v - 1] == l_True ? conj(yes, open) : -conj(no, open);
      }
      judge(std::move(a), &open);
      open.add_clause({lit_of(-defs[good.back()].var)});
    }
    (void)m;
    stats.strategies = (unsigned)values.size();
    stats.cube = has_cube ? (int)cube.size() : -1;
    if (values.empty()) throw Stop{"no model"};
  }

  // The gates of a strategy with these values that say: it leaves this clause false, and: it leaves no clause false
  void judge(std::vector<int> a, CMSat::SATSolver* s) {
    if ((values.size() + 1) * (order.size() + plain.size()) > (1ULL << 28)) throw Stop{"the circuits are too large"};
    Clause in;
    fails.push_back((int)defs.size());
    for (const int c : plain) {
      in.clear();
      for (const int l : norm[c]) in.push_back(-image(a, l));
      gate(in, s);
    }
    in.clear();
    for (size_t k = 0; k < plain.size(); k++) in.push_back(-defs[fails.back() + k].var);
    good.push_back(gate(in, s));
    values.push_back(std::move(a));
  }

  // The witnesses of the route: its circuits as they are, over the shown variables
  void load(const WitnessRecord& rec) {
    last_var = n;
    truth = defs[gate({}, nullptr)].var;
    std::vector<int> is(std::max<size_t>(rec.inputs.size(), 2), 0);  // by variable of its circuit: the literal here
    is.at(1) = truth;
    for (size_t v = 2; v < rec.inputs.size(); v++) {
      const int l = rec.inputs[v];
      if (l == 0) continue;
      if (std::abs(l) > n || !shown[std::abs(l)]) throw Stop{"a witness of the route depends on a hidden variable"};
      is[v] = l;
    }
    auto here = [&](const int l) {
      const size_t v = (size_t)std::abs(l);
      if (l == 0 || v >= is.size() || is[v] == 0) throw Stop{"a witness of the route uses what is not defined"};
      return l > 0 ? is[v] : -is[v];
    };
    Clause in;
    for (const auto& [var, inputs] : rec.gates) {
      in.clear();
      for (const int l : inputs) in.push_back(here(l));
      if (var < 2 || (size_t)var >= (1U << 28)) throw Stop{"a witness of the route uses what is not defined"};
      if ((size_t)var >= is.size()) is.resize((size_t)var + 1, 0);
      if (is[var] != 0) throw Stop{"a witness of the route uses what is not defined"};
      is[var] = defs[gate(in, nullptr)].var;
    }
    for (const auto& w : rec.values) {
      std::vector<int> a(order.size());
      for (size_t i = 0; i < order.size(); i++) {
        // A variable that the route does not set can be anything: the proof shows that false will do
        const int l = (size_t)order[i] < w.size() ? w[order[i]] : 0;
        a[i] = l == 0 ? -truth : here(l);
      }
      judge(std::move(a), nullptr);
    }
    if (values.empty()) throw Stop{"no witness"};
    stats.strategies = (unsigned)values.size();
  }

  // One piece of a list(Rup), written when it is large
  void step(const Clause& c, const std::vector<int64_t>& hints) {
    piece += piece.empty() ? "[[" : ",[";
    add_list(piece, c);
    piece += ",[";
    for (size_t k = 0; k < hints.size(); k++) {
      if (k > 0) piece += ',';
      add_num(piece, hints[k]);
    }
    piece += "]]";
    next_step++;
    stats.steps++;
    charge(c.size() + hints.size() + 1);
    if (piece.size() > (4U << 20)) flush_steps();
  }
  void flush_steps() {
    if (piece.empty()) return;
    written += piece.size();
    if (written > limits.bytes) throw Stop{"the proof is too large"};
    piece += ']';
    const Address list = out.literal("list(Rup)", piece);
    const Address to = out.apply("learn", {derived, list});
    out.forget({derived, list});
    derived = to;
    piece.clear();
  }

  Address write_strategies() {
    const int r = (int)values.size();
    const size_t h = order.size();
    // The last definition of the part that the SAT solver gets: no strategy makes all clauses true
    std::vector<int> none(r);
    for (int j = r; j--;) none[j] = gate(j == r - 1 ? Clause{-defs[good[j]].var} : Clause{-defs[good[j]].var, defs[none[j + 1]].var}, nullptr);
    qn = has_cube ? 1 : 0;
    Clauses part;
    if (has_cube) {
      part.emplace_back();
      for (const int l : cube) part.back().push_back(-l);
    }
    for (const auto& d : defs) {
      charge(2 * d.in.size() + 1);
      for (const int l : d.in) part.push_back({-d.var, l});
      part.push_back({d.var});
      for (const int l : d.in) part.back().push_back(-l);
    }
    std::vector<Rup> no_cube;
    if (has_cube) no_cube = refute(rest, cube);
    std::vector<Rup> all_fail = refute(part, {defs[none[0]].var});
    const auto part_size = (int64_t)part.size();
    Clauses().swap(part);

    // val[j][i]: what variable order[i] is if no strategy before j makes all clauses true. pick[j][i]: its three gates, or -1
    // if it is the same as without strategy j
    std::vector<std::vector<int>> val(r), pick(r);
    val[r - 1] = values[r - 1];
    pick[r - 1].assign(h, -1);
    for (int j = r - 1; j--;) {
      val[j].assign(h, 0);
      pick[j].assign(h, -1);
      const int ok = defs[good[j]].var;
      for (size_t i = 0; i < h; i++) {
        const int a = values[j][i], b = val[j + 1][i];
        if (a == b) { val[j][i] = a; continue; }
        pick[j][i] = gate({ok, -a}, nullptr);
        const int p = defs[pick[j][i]].var;
        const int q = defs[gate({-ok, -b}, nullptr)].var;
        val[j][i] = defs[gate({-p, -q}, nullptr)].var;
      }
    }
    std::vector<int> same(h);
    for (size_t i = 0; i < h; i++) same[i] = define(order[i], {val[0][i]}, nullptr);
    const int64_t hints_from = qn + hsize;  // the first step

    const Address problem = cert.begin();
    begun = true;
    out.library("ganak");
    Address formula = out.apply("formula", {problem});
    Address implied = out.apply("start", {formula});
    Address blocked = -1, counted_of = problem;
    std::vector<Address> done;
    if (stats.dropped > 0) {
      const Address index = out.apply("index", {implied});
      const Address list = out.literal("list(Drop)", "[" + drops + "]");
      blocked = out.apply("hideBlocked", {index, problem, list});
      counted_of = out.apply("left", {blocked});
      out.forget({index, list, implied, formula});
      formula = out.apply("formula", {counted_of});
      implied = out.apply("start", {formula});
      done.push_back(counted_of);
      done.push_back(blocked);
    }
    out.forget({formula});
    implied = learn(implied, no_cube);
    std::string s;
    add_list(s, Clause(f.shown.begin(), f.shown.end()));
    const Address show_list = out.literal("list(int)", s);
    const Address ids = out.literal("list(int)", has_cube ? "[" + std::to_string(rest.size() + no_cube.size() - 1) + "]" : "[]");
    const Address q = out.apply("pick", {implied, ids, show_list});
    const Address a = out.apply("follows", {counted_of, implied, q, ids});
    out.forget({implied, ids, show_list});
    const Address nvars = out.literal("int", std::to_string(last_var));
    s = "[";
    for (size_t i = 0; i < defs.size(); i++) {
      s += i > 0 ? ",[" : "[";
      add_num(s, defs[i].var);
      s += ',';
      add_list(s, defs[i].in);
      s += ']';
    }
    s += ']';
    written = s.size();
    const Address list = out.literal("list(Def)", s);
    std::string().swap(s);
    const Address b = out.apply("define", {q, nvars, list});
    out.forget({nvars, list});
    const Address with = out.apply("big", {b});
    const Address h_formula = out.apply("formula", {with});
    derived = out.apply("start", {h_formula});
    out.forget({h_formula});

    // The steps. First those of the SAT solver: not all strategies fail
    next_step = hints_from;
    std::vector<int64_t> hints;
    for (auto& st : all_fail) {
      hints.clear();
      for (const int64_t x : st.hints) hints.push_back(x < part_size ? x : x - part_size + hints_from);
      step(st.clause, hints);
    }
    const int64_t some = next_step - 1;
    std::vector<Rup>().swap(all_fail);
    // For each clause c and strategy j, with c[j] for c where each hidden variable is val[j] of it:
    //   made:  not good[j], or c[j]    if strategy j makes all clauses true, it is what the variables are
    //   kept:  none[j], or c[j]        else they are what they are from j + 1 on
    std::vector<int64_t> kept(plain.size(), -1);
    Clause lemma;
    for (int j = r; j--;) {
      const int ok = defs[good[j]].var;
      for (size_t k = 0; k < plain.size(); k++) {
        const auto& c = norm[plain[k]];
        lemma.clear();
        lemma.push_back(-ok);
        for (const int l : c) lemma.push_back(image(val[j], l));
        hints.clear();
        for (const int l : c) {
          const int v = std::abs(l);
          if (shown[v] || pick[j][hid[v]] == -1) continue;
          const int p = pick[j][hid[v]];
          if (l > 0) { hints.push_back(two(p + 1, 0)); hints.push_back(all(p + 2)); hints.push_back(two(p, 1)); }
          else { hints.push_back(two(p + 2, 0)); hints.push_back(all(p)); }
        }
        hints.push_back(all(fails[j] + (int)k));
        hints.push_back(two(good[j], k));
        const int64_t made = next_step;
        step(lemma, hints);
        lemma[0] = defs[none[j]].var;
        hints.clear();
        hints.push_back(made);
        hints.push_back(all(none[j]));
        if (j < r - 1) {
          for (const int l : c) {
            const int v = std::abs(l);
            if (shown[v] || pick[j][hid[v]] == -1) continue;
            const int p = pick[j][hid[v]];
            if (l > 0) { hints.push_back(two(p, 0)); hints.push_back(all(p + 2)); hints.push_back(two(p + 1, 1)); }
            else { hints.push_back(two(p + 2, 1)); hints.push_back(all(p + 1)); }
          }
          hints.push_back(kept[k]);
        }
        kept[k] = next_step;
        step(lemma, hints);
      }
      std::vector<int>().swap(val[j == r - 1 ? j : j + 1]);
    }
    // The clauses themselves
    std::string by = "[";
    size_t k = 0;
    for (size_t c = 0; c < rest.size(); c++) {
      if (c > 0) by += ',';
      if (taut[c]) { by += "-1"; continue; }
      hints.clear();
      for (const int l : norm[c]) {
        if (shown[std::abs(l)]) continue;
        const int d = same[hid[std::abs(l)]];
        hints.push_back(l > 0 ? all(d) : two(d, 0));
      }
      hints.push_back(kept[k++]);
      hints.push_back(some);
      add_num(by, next_step);
      step(norm[c], hints);
    }
    by += ']';
    flush_steps();
    const Address by_list = out.literal("list(int)", by);
    const Address c = out.apply("follows", {with, derived, counted_of, by_list});
    const Address reduced = out.apply("reduce", {a, b, c});
    out.forget({by_list, derived, with, a, b, c});

    // The count of Q: all ways to set the shown variables, without the cube
    const Address show = out.set(f.shown);
    const Address q_formula = out.apply("formula", {q});
    const Address q_implied = out.apply("start", {q_formula});
    std::string g = "[", reasons = "[";
    std::string refutation;
    int64_t empty = 0;
    if (has_cube) {
      add_num(g, n + 1);
      g += ",[";
      Clause no;
      for (const int l : cube) no.push_back(-l);
      add_list(g, no);
      g += ",[" + std::to_string(n + 1) + "]";
      reasons += "[0,0,0,0],[1,0,0,0]";
      refutation = "[[[],[1";
      for (size_t i = 0; i < cube.size(); i++) {
        g += ",[" + std::to_string(-(n + 1)) + "," + std::to_string(cube[i]) + "]";
        reasons += ",[3,0,0," + std::to_string(i) + "]";
        refutation += "," + std::to_string(i + 2);
      }
      g += "]]";
      refutation += ",0]]]";
      empty = (int64_t)cube.size() + 2;
    } else {
      add_num(g, n);
      g += ",[[]]]";
      reasons += "[1,0,0,0]";
    }
    reasons += ']';
    const Address asked = out.literal("Formula", g);
    Address refuted = out.apply("start", {asked});
    if (has_cube) {
      const Address steps = out.literal("list(Rup)", refutation);
      const Address to = out.apply("learn", {refuted, steps});
      out.forget({refuted, steps});
      refuted = to;
    }
    const Address is = out.literal("bool", has_cube ? "true" : "false");
    s.clear();
    add_list(s, cube);
    const Address rejected = out.literal("list(int)", s);
    const Address at = out.literal("int", "0");
    const Address ws = out.literal("list(list(int))", "[[]]");
    const Address whys = out.literal("list(Why)", reasons);
    const Address e = out.literal("int", std::to_string(empty));
    const Address component = out.apply("covered", {q_implied, show, show, is, rejected, at, ws, refuted, whys, e});
    const Address determined = out.apply("same", {q_formula, show});
    const Address q_counted = out.apply("whole", {component, determined, q});
    Address counted = out.apply("back", {reduced, q_counted});
    out.forget({show, q_formula, q_implied, asked, refuted, is, rejected, at, ws, whys, e, component, determined, q, q_counted, reduced});
    if (blocked != -1) {
      const Address inner = counted;
      counted = out.apply("back", {blocked, inner});
      done.push_back(inner);
    }
    out.forget(done);
    stats.gates = defs.size();
    return counted;
  }

  // The shown variables under which `exact` has no model: the cube. Only the whole region without a model will do, so
  // literals are taken out as long as there is still none
  void reject(CMSat::SATSolver& exact) {
    if (has_cube) throw Stop{"more than one rejected cube"};
    std::vector<CMSat::Lit> core;
    for (const auto l : exact.get_conflict()) core.push_back(~l);
    std::sort(core.begin(), core.end());
    for (size_t j = 0; j < core.size();) {
      std::vector<CMSat::Lit> fewer = core;
      fewer.erase(fewer.begin() + j);
      charge(fewer.size());
      if (solve(exact, &fewer) == l_True) { j++; continue; }
      std::vector<CMSat::Lit> still;
      for (const auto l : exact.get_conflict()) still.push_back(~l);
      std::sort(still.begin(), still.end());
      // The literals before j are needed, and stay
      std::vector<CMSat::Lit> next(core.begin(), core.begin() + j);
      for (size_t k = j + 1; k < core.size(); k++)
        if (std::binary_search(still.begin(), still.end(), core[k])) next.push_back(core[k]);
      core = std::move(next);
    }
    if (core.empty()) throw Stop{"no model"};
    for (const auto l : core) cube.push_back(l.sign() ? -(int)(l.var() + 1) : (int)(l.var() + 1));
    std::sort(cube.begin(), cube.end(), [](const int a, const int b) { return std::abs(a) < std::abs(b); });
    has_cube = true;
  }

  RouteCert& cert;
  UniCert& out;
  const RouteCert::Formula& f;
  const cover_cert::Limits& limits;
  cover_cert::Stats& stats;
  const std::string temp;
  const WitnessRecord* const record;  // the witnesses of the route, or null
  const uint64_t allowed;        // work

  int n = 0;
  std::vector<char> shown, alive;
  std::string drops;             // the entries of a list(Drop)
  Clauses rest;                  // the clauses that are not dropped
  std::vector<Clause> witnesses;
  bool has_cube = false;
  Clause cube;
  Clauses question;
  std::string why;               // the entries of a list(Why), one for each clause of the question

  // For strategies
  std::vector<int> hid;          // of each variable: its plain in order, -1: shown, or in no clause
  std::vector<int> order;        // the hidden variables
  Clauses norm;                  // the clauses that are not dropped, without repeated literals
  std::vector<char> taut;      // true anyway: a literal and its negation
  std::vector<int> plain;        // the other clauses
  std::vector<std::vector<uint32_t>> bucket;  // by plain in order: the clauses that have this variable as their last
  std::vector<Def> defs;
  int64_t hsize = 0;             // clauses of all definitions
  int qn = 0;                    // clauses of Q
  int last_var = 0;                   // the last variable
  int truth = 0;                 // the variable that is true
  std::map<Clause, int> shared;
  std::vector<std::vector<int>> values;  // of each strategy: what each hidden variable is, a literal
  std::vector<int> fails, good;  // of each strategy, in defs: its first gate 'a clause is false', and 'no clause is false'
  std::string piece;
  int64_t next_step = 0;
  uint64_t written = 0;
  Address derived = -1;
};

}

std::optional<Address> cover_cert::prove(RouteCert& cert, const Limits& limits, Stats& stats, const std::string& temp_file,
                                         const WitnessRecord* record) {
  stats = {};
  if (!cert.formula().clauses) {
    stats.why = "the problem is not known";
    return std::nullopt;
  }
  if (cert.formula().shown.size() >= cert.formula().nvars) {
    stats.why = "no hidden variable";
    return std::nullopt;
  }
  Writer w(cert, limits, stats, temp_file, record);
  try {
    return w.run();
  } catch (const Stop& s) {
    stats.why = s.why;
  } catch (const std::bad_alloc&) {
    stats.why = "out of memory";
  }
  if (w.begun) cert.cancel();
  return std::nullopt;
}
