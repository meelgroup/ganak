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


#include "lrat_log.hpp"

#include <cinttypes>
#include <cstdlib>
#include <cstdlib>
#include <iostream>
#include <sstream>

#include "clauseallocator.hpp"
#include "common.hpp"
#include "counter_config.hpp"

using namespace GanakInt;

namespace {
[[noreturn]] void lrat_fail(const std::string& m) {
  std::cerr << "ERROR: [lrat] " << m << std::endl;
  std::abort();
}
}

LratLog::LratLog(const CounterConfiguration& _conf, const ClauseAllocator& _alloc, const uint32_t nvars)
    : conf(_conf), alloc(_alloc), unit_id(nvars + 1, 0), mark(nvars + 1, 0) {
  // LRAT is a text format
  if (!out.open(conf.lrat_fname, conf.lrat_nodes, conf.compile_nvars, conf.lrat_num_input)) {
    std::cerr << "ERROR: cannot write the LRAT proof to " << conf.lrat_fname << std::endl;
    std::exit(EXIT_FAILURE);
  }
}

LratLog::~LratLog() {
  out.close();
  if (out.failed) {
    std::cerr << "ERROR: writing the LRAT proof failed" << std::endl;
    std::_Exit(EXIT_FAILURE);
  }
}

int64_t LratLog::step(const std::vector<Lit>& cl, const int node) {
  ext.clear();
  // as in lean/Certify/Forward.lean: node 2, the first one, is the var after the CNF's
  if (node != 0) ext.push_back((int)conf.compile_nvars + node - 1);
  for (const Lit l : cl) {
    const auto& m = conf.compile_lit_map.at(l.var() - 1);
    const int v = m.empty() ? (int)l.var() : m[0];
    ext.push_back(l.sign() ? v : -v);
  }
  return out.add(ext, hints);
}

int64_t LratLog::input(const std::vector<Lit>& orig, const std::vector<Lit>& cl) {
  if (next_input >= conf.lrat_input_ids.size()) lrat_fail("more input clauses than in the file");
  const int64_t id = conf.lrat_input_ids[next_input++];
  refuted |= cl.empty();
  if (orig.size() == cl.size() && !orig.empty()) return id;
  ++stamp;
  for (const Lit l : cl) mark[l.var()] = stamp;
  hints.clear();
  for (const Lit l : orig) {
    if (mark[l.var()] == stamp) continue;
    mark[l.var()] = stamp;
    hints.push_back(unit_of(l.var()));
  }
  hints.push_back(id);
  return step(cl);
}

void LratLog::refutation(std::FILE* proof) {
  if (refuted) return;
  const auto num_inputs = (int64_t)conf.lrat_input_ids.size();
  std::unordered_map<int64_t, int64_t> num;  // CryptoMiniSat's IDs of derived clauses to ours
  auto ours = [&](int64_t id) {
    if (id >= 1 && id <= num_inputs) return conf.lrat_input_ids[id - 1];
    const auto it = num.find(id);
    if (it == num.end()) lrat_fail("CryptoMiniSat's proof uses the unknown clause " + std::to_string(id));
    return it->second;
  };
  std::rewind(proof);
  std::string line;
  auto next_line = [&]() {
    line.clear();
    char buf[4096];
    while (std::fgets(buf, sizeof(buf), proof)) {
      line += buf;
      if (line.back() == '\n') return true;
    }
    return !line.empty();
  };
  bool empty = false;
  while (!empty && next_line()) {
    std::istringstream in(line);
    auto fail = [&]() { lrat_fail("CryptoMiniSat's proof has the unexpected line " + line); };
    auto list = [&](std::vector<int64_t>& to) {
      to.clear();
      for (int64_t x; ; to.push_back(x)) {
        if (!(in >> x)) fail();
        if (x == 0) return;
      }
    };
    std::vector<int64_t> ids;
    int64_t id;
    // each unit is also written as an XOR, which nothing uses: a clause from an XOR starts with "i" and fails below
    if (line[0] == 'c' || line.compare(0, 4, "i x ") == 0 || line.compare(0, 2, "x ") == 0) continue;
    if (!(in >> id)) fail();
    if ((in >> std::ws).peek() == 'd') {
      in.get();
      list(ids);
      for (int64_t& x : ids) {
        const int64_t old = x;
        x = ours(old);
        num.erase(old);
      }
      out.del(ids);
      continue;
    }
    list(ids);
    std::vector<Lit> cl;
    for (const int64_t l : ids) cl.emplace_back((uint32_t)std::abs(l), l > 0);
    list(hints);
    for (int64_t& h : hints) h = ours(h);
    num[id] = step(cl);
    empty = cl.empty();
  }
  if (!empty) lrat_fail("CryptoMiniSat's proof does not reach the empty clause");
}

void LratLog::del_long(const ClauseOfs off) {
  const auto it = long_id.find(off);
  if (it == long_id.end()) lrat_fail("deleted clause has no ID");
  // a closed left branch still needs the clauses it was derived from
  if (!conf.lrat_nodes) out.del({it->second});
  long_id.erase(it);
}

std::vector<int64_t> LratLog::ids_of(const std::vector<ClauseOfs>& offs) const {
  std::vector<int64_t> ids;
  ids.reserve(offs.size());
  for (const ClauseOfs o : offs) ids.push_back(id_of(Antecedent(o), Lit()));
  return ids;
}

void LratLog::renumber(const std::vector<ClauseOfs>& offs, const std::vector<int64_t>& ids) {
  for (size_t i = 0; i < offs.size(); i++) long_id[offs[i]] = ids[i];
}

int64_t LratLog::id_of(const Antecedent& ante, const Lit other) const {
  if (ante.isAClause()) {
    const auto it = long_id.find(ante.as_cl());
    if (it != long_id.end()) return it->second;
    lrat_fail("clause has no ID");
  }
  const auto it = bin_id.find(bin_key(ante.as_lit(), other));
  if (it == bin_id.end()) lrat_fail("binary clause has no ID");
  return it->second;
}

int64_t LratLog::unit_of(const uint32_t var) const {
  if (unit_id[var] == 0) lrat_fail("level-0 var " + std::to_string(var) + " has no unit clause");
  return unit_id[var];
}

template <class Fn> void LratLog::for_each_lit(const Antecedent& ante, Fn&& fn) const {
  if (ante.isALit()) fn(ante.as_lit());
  else for (const Lit l : *alloc.ptr(ante.as_cl())) fn(l);
}

void LratLog::unit_propagated(const Lit l, const Antecedent& ante) {
  if (unit_id[l.var()] != 0) return;
  hints.clear();
  for_each_lit(ante, [&](Lit o) { if (o != l) hints.push_back(unit_of(o.var())); });
  hints.push_back(id_of(ante, l));
  unit_id[l.var()] = step({l});
}

// Post-order walk over the implication graph: every reason comes after the
// reasons of its literals, so each hint is unit in turn.
void LratLog::explain(const Lit l, const std::vector<VarData>& var_data, const int lev, const Lit dec,
                      std::vector<Lit>* below) {
  auto visit = [&](Lit q) {
    const uint32_t v = q.var();
    if (mark[v] == stamp || v == dec.var()) return;
    const auto& vd = var_data[v];
    if (vd.decision_level == 0) {
      mark[v] = stamp;
      hints.push_back(unit_of(v));
    } else if (below && vd.decision_level < lev) {
      mark[v] = stamp;
      below->push_back(q);
    } else {
      if (vd.decision_level == INVALID_DL || vd.ante.isNull())
        lrat_fail("no reason for var " + std::to_string(v) + " of level " + std::to_string(vd.decision_level));
      todo.push_back({v, vd.ante, false});
    }
  };
  visit(l);
  while (!todo.empty()) {
    const Todo t = todo.back();
    if (t.expanded) {
      todo.pop_back();
      hints.push_back(id_of(t.ante, Lit(t.var, var_data[t.var].last_polarity)));
      continue;
    }
    if (mark[t.var] == stamp) { todo.pop_back(); continue; }
    mark[t.var] = stamp;
    todo.back().expanded = true;
    for_each_lit(t.ante, [&](Lit q) { if (q.var() != t.var) visit(q); });
  }
}

int64_t LratLog::learnt(const std::vector<Lit>& cl, const Antecedent& conflict, const Lit other,
                        const std::vector<VarData>& var_data) {
  start_walk();
  for (const Lit l : cl) mark[l.var()] = stamp;
  for_each_lit(conflict, [&](Lit l) { explain(l, var_data, 0, Lit(), nullptr); });
  if (conflict.isALit()) explain(other, var_data, 0, Lit(), nullptr);
  hints.push_back(id_of(conflict, other));
  return step(cl);
}

LratLog::Branch LratLog::close_branch(const int lev, const Lit dec, const std::vector<Lit>& arc,
                                      const std::vector<Lemma>& kids, const std::vector<VarData>& var_data) {
  Branch b;
  b.dec = dec;
  start_walk();
  for (const Lit l : arc) explain(l.neg(), var_data, lev, dec, &b.lits);
  for (const auto& k : kids) for (const Lit l : k.lits) explain(l, var_data, lev, dec, &b.lits);
  for (const auto& k : kids) hints.push_back(k.id);
  b.hints = hints;
  return b;
}

int64_t LratLog::define(const int node, const size_t arc) {
  return out.define(node, arc);
}

LratLog::Lemma LratLog::branch_lemma(const int node, const Branch& b, const std::vector<int64_t>& defs) {
  hints = b.hints;
  hints.insert(hints.end(), defs.begin(), defs.end());
  Lemma r{node, 0, b.lits};
  if (b.dec.var() != 0) r.lits.push_back(b.dec.neg());
  r.id = step(r.lits, node);
  return r;
}

LratLog::Lemma LratLog::join(const Lemma& a, const Lemma& b, const Lit dec) {
  ++stamp;
  mark[dec.var()] = stamp;
  Lemma r{a.node, 0, {}};
  for (const Lemma* m : {&a, &b}) for (const Lit l : m->lits) {
    if (mark[l.var()] == stamp) continue;
    mark[l.var()] = stamp;
    r.lits.push_back(l);
  }
  hints = {a.id, b.id};
  r.id = step(r.lits, r.node);
  return r;
}

void LratLog::root(const Lemma& l) {
  if (!l.lits.empty()) lrat_fail("the root's lemma has a condition");
  hints = {l.id, out.not_root()};
  step({});
}
