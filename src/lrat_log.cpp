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
#include <iostream>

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
    : conf(_conf), alloc(_alloc), last_id(_conf.lrat_num_input), unit_id(nvars + 1, 0), mark(nvars + 1, 0) {
  f = std::fopen(conf.lrat_fname.c_str(), "wb");
  if (!f) {
    std::cerr << "ERROR: cannot write the LRAT proof to " << conf.lrat_fname << std::endl;
    std::exit(EXIT_FAILURE);
  }
}

LratLog::~LratLog() {
  const bool bad = std::ferror(f) != 0;
  if (std::fclose(f) != 0 || bad) {
    std::cerr << "ERROR: writing the LRAT proof failed" << std::endl;
    std::_Exit(EXIT_FAILURE);
  }
}

void LratLog::put(const int64_t x) { std::fprintf(f, "%" PRId64 " ", x); }

int64_t LratLog::step(const std::vector<Lit>& cl) {
  put(++last_id);
  for (const Lit l : cl) {
    const auto& m = conf.compile_lit_map.at(l.var() - 1);
    const int v = m.empty() ? (int)l.var() : m[0];
    put(l.sign() ? v : -v);
  }
  put(0);
  for (const int64_t h : hints) put(h);
  std::fputs("0\n", f);
  return last_id;
}

int64_t LratLog::input(const std::vector<Lit>& orig, const std::vector<Lit>& cl) {
  if (next_input >= conf.lrat_input_ids.size()) lrat_fail("more input clauses than in the file");
  const int64_t id = conf.lrat_input_ids[next_input++];
  if (orig.size() == cl.size()) return id;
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

void LratLog::del_long(const ClauseOfs off) {
  const auto it = long_id.find(off);
  if (it == long_id.end()) lrat_fail("deleted clause has no ID");
  std::fprintf(f, "%" PRId64 " d %" PRId64 " 0\n", last_id, it->second);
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

// Post-order walk from the conflict down to the literals of cl: every reason
// comes after the reasons of its literals, so each hint is unit in turn.
int64_t LratLog::learnt(const std::vector<Lit>& cl, const Antecedent& conflict, const Lit other,
                        const std::vector<VarData>& var_data) {
  ++stamp;
  hints.clear();
  for (const Lit l : cl) mark[l.var()] = stamp;
  auto visit = [&](Lit l) {
    const uint32_t v = l.var();
    if (mark[v] == stamp) return;
    if (var_data[v].decision_level == 0) {
      mark[v] = stamp;
      hints.push_back(unit_of(v));
      return;
    }
    if (var_data[v].ante.isNull()) lrat_fail("the learnt clause lacks decision var " + std::to_string(v));
    todo.push_back({v, var_data[v].ante, false});
  };
  todo.clear();
  for_each_lit(conflict, visit);
  if (conflict.isALit()) visit(other);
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
    for_each_lit(t.ante, visit);
  }
  hints.push_back(id_of(conflict, other));
  return step(cl);
}
