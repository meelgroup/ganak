// SPDX-License-Identifier: MIT

// Turns what the counter knows during the search (conflicts, reasons, closed branches, cache entries) into
// proof steps with all their hints, so that the checker never has to search. Format: spec-proof.md.

#include "lrat_log.hpp"

#include <cinttypes>
#include <cstdlib>
#include <exception>
#include <filesystem>
#include <iostream>
#include <stdexcept>

#include "clauseallocator.hpp"
#include "common.hpp"
#include "counter_config.hpp"
#include "proof/proof_deletes.hpp"

using namespace GanakInt;

namespace {
[[noreturn]] void lrat_fail(const std::string& m) {
  std::cerr << "ERROR: [lrat] " << m << std::endl;
  std::abort();
}
}

LratLog::LratLog(const CounterConfiguration& _conf, const ClauseAllocator& _alloc, const uint32_t nvars)
    : conf(_conf), fname(_conf.certify_fname), num_input(_conf.lrat_num_input), verb(_conf.verb), alloc(_alloc), check(_conf.lrat_inputs), unit_id(nvars + 1, 0), mark(nvars + 1, 0) {
  if (!out.open(conf.certify_fname, conf.compile_nvars, conf.lrat_num_input)) {
    std::cerr << "ERROR: cannot write the proof to " << conf.certify_fname << std::endl;
    std::exit(EXIT_FAILURE);
  }
}

LratLog::~LratLog() {
  out.close();
  try {
    if (out.failed) throw std::runtime_error("write error");
    if (std::filesystem::is_regular_file(fname)) add_proof_deletes(fname, out.blocks, num_input);
  } catch (const std::exception& e) {
    std::cerr << "ERROR: writing the proof failed: " << e.what() << std::endl;
    std::_Exit(EXIT_FAILURE);
  }
  if (verb) std::cout << "c o [certify] wrote " << fname << size_of_file(fname) << std::endl;
}

// as in lean/Certify/Forward.lean: node 2, the first one, is the var after the CNF's
int LratLog::node_var(const int node) const { return (int)conf.compile_nvars + node - 1; }

int64_t LratLog::step(const std::vector<Lit>& cl, const int node) {
  ext.clear();
  if (node != 0) ext.push_back(node_var(node));
  for (const Lit l : cl) {
    const auto& m = conf.compile_lit_map.at(l.var() - 1);
    const int v = m.empty() ? (int)l.var() : m[0];
    ext.push_back(l.sign() ? v : -v);
  }
  return add(ext, hints);
}

int64_t LratLog::add(const std::vector<int>& cl, const std::vector<int64_t>& why) {
  const int64_t id = out.add(cl, why);
  SLOW_DEBUG_DO(check.add(id, cl, why));
  return id;
}

void LratLog::has_arc(const int node, const size_t arc, const std::vector<int>& lits, const std::vector<int>& kids) {
  std::vector<int> cl{node_var(node)};
  for (const int l : lits)
    if (!conf.compile_projected || std::find(conf.compile_proj.begin(), conf.compile_proj.end(), (uint32_t)std::abs(l)) != conf.compile_proj.end())
      cl.push_back(-l);
  for (const int k : kids) if (k >= 2) cl.push_back(-node_var(k));
  check.arc(node, arc, std::move(cl));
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

void LratLog::refutation(SatProof& proof) {
  if (refuted) return;
  const auto num_inputs = (int64_t)conf.lrat_input_ids.size();
  std::unordered_map<int64_t, int64_t> num;  // CryptoMiniSat's IDs of derived clauses to ours
  auto ours = [&](int64_t id) {
    if (id >= 1 && id <= num_inputs) return conf.lrat_input_ids[(size_t)id - 1];
    const auto it = num.find(id);
    if (it == num.end()) lrat_fail("CryptoMiniSat's proof uses the unknown clause " + std::to_string(id));
    return it->second;
  };
  proof.read([&](int64_t id, const std::vector<int>& lits, const SatProof::Ids& why, SatProof::Kind) {
    std::vector<Lit> cl;
    for (const int l : lits) cl.emplace_back((uint32_t)std::abs(l), l > 0);
    hints.clear();
    for (const int64_t h : why) hints.push_back(ours(h));
    num[id] = step(cl);
  });
}

std::vector<int64_t> LratLog::ids_of(const std::vector<ClauseOfs>& offs) const {
  std::vector<int64_t> ids;
  ids.reserve(offs.size());
  for (const ClauseOfs o : offs) ids.push_back(id_of(Antecedent(o), Lit()));
  return ids;
}

int64_t LratLog::id_of(const Antecedent& ante, const Lit other) const {
  if (ante.isAClause()) {
    const int64_t id = alloc.ptr(ante.as_cl())->proof_id();
    if (id == 0) lrat_fail("clause has no ID");
    return id;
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
  const int64_t id = out.define(node, arc);
  SLOW_DEBUG_DO(check.define(id, node, arc));
  return id;
}

// The clause that gives it from the first literal of its class
int64_t LratLog::equiv_id(const int other) const {
  const auto it = conf.lrat_equiv_ids.find(other);
  if (it == conf.lrat_equiv_ids.end()) lrat_fail("no clause for the equivalent literal " + std::to_string(other));
  return it->second;
}

int64_t LratLog::define(const int node, const size_t arc, const MergedArc& m) {
  std::vector<int64_t> why;
  for (const auto& [n, lits] : m.free_ors) {
    // n or not lits[0], then n
    const std::vector<int> neg{node_var(n), -lits.at(0)};
    std::vector<int64_t> hs;
    for (size_t i = 1; i < lits.size(); i++) hs.push_back(equiv_id(lits[i]));
    hs.push_back(define(n, 0));
    hs = {add(neg, hs)};
    for (size_t i = 1; i < lits.size(); i++) hs.push_back(equiv_id(-lits[i]));
    hs.push_back(define(n, 1));
    why.push_back(add({node_var(n)}, hs));
  }
  for (const auto& [first, other] : m.equiv) why.push_back(equiv_id(other));
  why.push_back(define(node, arc));
  std::vector<int> cl{node_var(node)};
  for (const int l : m.firsts) cl.push_back(-l);
  for (const int k : m.kids) cl.push_back(-node_var(k));
  return add(cl, why);
}

LratLog::Lemma LratLog::with_units(const int node, const Lemma& inner) {
  if (!inner.lits.empty()) lrat_fail("the root's lemma has a condition");
  hints.clear();
  if (inner.id != 0) hints.push_back(inner.id);
  for (const auto& [l, id] : conf.lrat_unit_ids) hints.push_back(id);
  std::sort(hints.begin(), hints.end());
  hints.push_back(define(node, 0));
  Lemma r{node, 0, {}};
  r.id = step({}, node);
  return r;
}

LratLog::Lemma LratLog::branch_lemma(const int node, const Branch& b, const std::vector<int64_t>& defs) {
  hints = b.hints;
  hints.insert(hints.end(), defs.begin(), defs.end());
  Lemma r{node, 0, b.lits};
  if (b.dec.var() != 0) r.lits.push_back(b.dec.neg());
  r.id = step(r.lits, node);
  return r;
}

LratLog::Lemma LratLog::join(const Lemma& left, const Branch& b, const std::vector<int64_t>& defs) {
  ++stamp;
  mark[b.dec.var()] = stamp;
  Lemma r{left.node, 0, {}};
  for (const auto* lits : {&left.lits, &b.lits}) for (const Lit l : *lits) {
    if (mark[l.var()] == stamp) continue;
    mark[l.var()] = stamp;
    r.lits.push_back(l);
  }
  hints = {left.id};
  hints.insert(hints.end(), b.hints.begin(), b.hints.end());
  hints.insert(hints.end(), defs.begin(), defs.end());
  r.id = step(r.lits, r.node);
  return r;
}

void LratLog::root(const Lemma& l) {
  if (!l.lits.empty()) lrat_fail("the root's lemma has a condition");
  const int64_t id = out.not_root();
  SLOW_DEBUG_DO(check.arc(0, 0, {-node_var(l.node)}); check.define(id, 0, 0));
  hints = {l.id, id};
  step({});
}
