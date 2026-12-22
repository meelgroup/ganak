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

// Logs the search for `ganak --compile --certify`: why each learnt clause and each circuit node is right,
// as proof steps with hints. The interface of lrat_log.cpp, used by counter.cpp and compiler.cpp.
#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "proof/proof_write.hpp"
#include "sat_proof.hpp"
#include "structures.hpp"

namespace GanakInt {

struct CounterConfiguration;
class ClauseAllocator;

// The proof of --certify --compile: each clause and node lemma that the counter derives is a step.
class LratLog {
public:
  LratLog(const CounterConfiguration& conf, const ClauseAllocator& alloc, uint32_t nvars);
  ~LratLog();
  LratLog(const LratLog&) = delete;
  LratLog& operator=(const LratLog&) = delete;

  // cl is what is left of the next input clause without its false literals;
  // returns its ID
  int64_t input(const std::vector<Lit>& orig, const std::vector<Lit>& cl);
  void skip_input() { next_input++; }
  void inputs_done() { reading = false; }
  [[nodiscard]] bool reading_inputs() const { return reading; }

  void set_bin(Lit a, Lit b, int64_t id) { bin_id[bin_key(a, b)] = id; }
  void set_unit(Lit l, int64_t id) { unit_id[l.var()] = id; }

  [[nodiscard]] int64_t unit_of(uint32_t var) const;
  [[nodiscard]] std::vector<int64_t> ids_of(const std::vector<ClauseOfs>& offs) const;

  void unit_propagated(Lit l, const Antecedent& ante);
  // conflict: the falsified clause; if binary, other is its second literal
  int64_t learnt(const std::vector<Lit>& cl, const Antecedent& conflict, Lit other,
                 const std::vector<VarData>& var_data);

  // --- node lemmas: "node, or one of `lits`", all of them false when it is derived
  struct Lemma {
    int node = 0;
    int64_t id = 0;
    std::vector<Lit> lits;
  };
  // Why everything below a closed branch is true: hints that lead from the
  // decision and the falsity of `lits`, set at lower levels, to all its children.
  struct Branch {
    std::vector<int64_t> hints;
    std::vector<Lit> lits;
    Lit dec;  // the branch's decision, true
  };
  // arc: the branch's literals; must be called while they are on the trail
  Branch close_branch(int lev, Lit dec, const std::vector<Lit>& arc, const std::vector<Lemma>& kids,
                      const std::vector<VarData>& var_data);
  // The clause "node, or not its arc"
  int64_t define(int node, size_t arc);
  // hints of a branch, then the definitions of the nodes above it
  Lemma branch_lemma(int node, const Branch& b, const std::vector<int64_t>& defs);
  Lemma join(const Lemma& a, const Lemma& b, Lit dec);
  void root(const Lemma& l);
  // UNSAT: on the clauses in the order of the inputs
  void refutation(SatProof& proof);
  // "node (if not 0), or one of cl", with given hints
  int64_t derive(int node, const std::vector<Lit>& cl, const std::vector<int64_t>& why) {
    hints = why;
    return step(cl, node);
  }
  [[nodiscard]] int64_t long_or_bin(const Antecedent& cl, Lit other = Lit()) const { return id_of(cl, other); }

private:
  const CounterConfiguration& conf;
  const std::string written;  // for the destructor, conf is gone by then. Empty: say nothing
  const ClauseAllocator& alloc;
  ProofWriter out;
  bool reading = true;
  size_t next_input = 0;
  bool refuted = false;  // the inputs alone gave the empty clause
  std::unordered_map<uint64_t, int64_t> bin_id;  // a long clause has its own, Clause::proof_id()
  std::vector<int64_t> unit_id;  // by var, 0: none

  std::vector<int64_t> hints;
  std::vector<int> ext;
  std::vector<uint64_t> mark;  // by var
  uint64_t stamp = 0;
  struct Todo { uint32_t var; Antecedent ante; bool expanded; };
  std::vector<Todo> todo;
  // Hints for why the false literal l is false. Stops at marked vars; those of
  // levels below lev go to *below, if given.
  void explain(Lit l, const std::vector<VarData>& var_data, int lev, Lit dec, std::vector<Lit>* below);
  void start_walk() { ++stamp; hints.clear(); todo.clear(); }

  static uint64_t bin_key(Lit a, Lit b) {
    if (b < a) std::swap(a, b);
    return ((uint64_t)a.raw() << 32) | b.raw();
  }
  [[nodiscard]] int64_t id_of(const Antecedent& ante, Lit other) const;
  template <class Fn> void for_each_lit(const Antecedent& ante, Fn&& fn) const;
  int64_t step(const std::vector<Lit>& cl, int node = 0);
};

}
