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

// The exact proof text that LratLog writes for small, hand-made search states.

#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "clauseallocator.hpp"
#include "counter_config.hpp"
#include "lrat_log.hpp"
#include "proof_read.hpp"

using namespace GanakInt;

namespace {
const char* const fname = "lrat_log_test.out";
int failures = 0;

Lit lit(int l) { return Lit((uint32_t)std::abs(l), l > 0); }

// CNF of 4 vars: 1: 1 2 3, 2: -2 4, 3: -2 -4
struct State {
  CounterConfiguration conf;
  std::unique_ptr<ClauseAllocator> alloc;
  std::unique_ptr<LratLog> log;
  std::vector<VarData> vars = std::vector<VarData>(5);
  ClauseOfs c1 = 0;

  explicit State(bool nodes) {
    conf.lrat_fname = fname;
    conf.lrat_nodes = nodes;
    conf.lrat_num_input = 3;
    conf.lrat_input_ids = {1, 2, 3};
    conf.compile_nvars = 4;
    conf.compile_lit_map = {{1}, {2}, {3}, {4}};
    alloc = std::make_unique<ClauseAllocator>(conf);
    log = std::make_unique<LratLog>(conf, *alloc, 4);
    c1 = new_123();
    log->set_long(c1, log->input({lit(1), lit(2), lit(3)}, {lit(1), lit(2), lit(3)}));
    log->set_bin(lit(-2), lit(4), log->input({lit(-2), lit(4)}, {lit(-2), lit(4)}));
    log->set_bin(lit(-2), lit(-4), log->input({lit(-2), lit(-4)}, {lit(-2), lit(-4)}));
  }
  ClauseOfs new_123() {
    Clause* c = alloc->new_cl(false, 3);
    for (int i = 0; i < 3; i++) (*c)[i] = lit(i + 1);
    return alloc->get_offset(c);
  }
  void set(int l, int level, Antecedent ante = Antecedent()) {
    auto& v = vars[std::abs(l)];
    v.ante = ante;
    v.decision_level = level;
    v.last_polarity = l > 0;
  }
  // decisions -3 and -1, then 2 and 4, and clause 3 is false
  void conflict_state() {
    set(-3, 1);
    set(-1, 2);
    set(2, 2, Antecedent(c1));
    set(4, 2, Antecedent(lit(-2)));
  }
  int64_t learn() { return log->learnt({lit(1), lit(3)}, Antecedent(lit(-4)), lit(-2), vars); }

  void expect(const char* what, const std::string& want) {
    log.reset();
    const std::string text = std::string(fname) + ".txt";
    proof_to_text(fname, text);  // --certify writes binary
    std::ifstream f(text);
    std::stringstream ss;
    ss << f.rdbuf();
    std::remove(text.c_str());
    if (ss.str() == want) return;
    failures++;
    std::cerr << "FAILED: " << what << "\n--- wrote\n" << ss.str() << "--- expected\n" << want;
  }
};
}  // namespace

int main() {
  {
    State s(false);
    s.conflict_state();
    s.learn();
    s.expect("learnt clause: reasons first, the conflict last", "4 1 3 0 1 2 3 0\n");
  }
  {
    State s(false);
    s.conflict_state();
    s.set(-3, 0);
    s.log->set_unit(lit(-3), 9);
    s.log->learnt({lit(1)}, Antecedent(lit(-4)), lit(-2), s.vars);
    s.expect("a level-0 literal is explained by its unit", "4 1 0 9 1 2 3 0\n");
  }
  {
    State s(false);
    s.log->set_unit(lit(-1), 8);
    s.log->set_unit(lit(-3), 9);
    s.log->unit_propagated(lit(2), Antecedent(s.c1));
    s.log->unit_propagated(lit(2), Antecedent(s.c1));
    s.log->unit_propagated(lit(4), Antecedent(lit(-2)));
    s.expect("units propagated at level 0, once each", "4 2 0 8 9 1 0\n5 4 0 4 2 0\n");
  }
  {
    // the clause moves in memory
    State s(false);
    const auto ids = s.log->ids_of({s.c1});
    s.log->clear_long();
    s.c1 = s.new_123();
    s.log->renumber({s.c1}, ids);
    s.conflict_state();
    s.learn();
    s.log->del_long(s.c1);
    s.expect("IDs survive compaction, then the clause is deleted", "4 1 3 0 1 2 3 0\n4 d 1 0\n");
  }
  {
    State s(true);
    s.log->del_long(s.c1);
    s.expect("--certify deletes nothing", "");
  }
  {
    // node 2: "1 free 4 ; -1 3", under decision 1 at level 2, with 2 false at level 1
    State s(true);
    s.set(-2, 1);
    s.set(1, 2);
    const auto left = s.log->close_branch(2, lit(1), {lit(1)}, {}, s.vars);
    s.set(-1, 2);
    s.set(3, 2, Antecedent(s.c1));
    const auto right = s.log->close_branch(2, lit(-1), {lit(-1), lit(3)}, {}, s.vars);
    const auto a = s.log->branch_lemma(2, left, {s.log->define(2, 0)});
    const auto b = s.log->branch_lemma(2, right, {s.log->define(2, 1)});
    const auto j = s.log->join(a, b, lit(1));
    if (!left.lits.empty() || right.lits != std::vector<Lit>{lit(2)} || j.lits != right.lits || j.node != 2) {
      failures++;
      std::cerr << "FAILED: literals of the node lemma\n";
    }
    // its parent, node 3, is "-2" and node 2, at level 1
    const auto up = s.log->close_branch(1, lit(-2), {lit(-2)}, {j}, s.vars);
    s.log->branch_lemma(3, up, {s.log->define(3, 0)});
    s.expect("node lemmas",
        "4 n 2 0 0\n"
        "5 5 -1 0 4 0\n"
        "6 n 2 1 0\n"
        "7 5 2 1 0 1 6 0\n"
        "8 5 2 0 5 7 0\n"
        "9 n 3 0 0\n"
        "10 6 2 0 8 9 0\n");
  }
  {
    State s(true);
    s.log->root({2, 3, {}});
    s.expect("the root", "4 r 0\n5 0 3 4 0\n");
  }
  std::remove(fname);
  if (failures == 0) std::cout << "LRAT log OK\n";
  return failures != 0;
}
