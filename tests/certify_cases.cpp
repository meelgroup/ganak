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

// bdnnf certify on hand-written circuits: right ones, and one for each way to be wrong.

#include <cstdio>
#include <functional>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "bdnnf.hpp"
#include "cnf_strict.hpp"

int bdnnf_certify(int argc, char** argv);
int bdnnf_verify_proof(int argc, char** argv);

namespace {
using Args = std::vector<std::string>;
using V = std::vector<int>;
using K = std::vector<uint64_t>;
constexpr uint64_t F = 0, T = 1;
int failures = 0;

struct Case {
  const char* name;
  const char* cnf;
  uint32_t nvars;
  std::function<uint64_t(bdnnf::Writer&)> circuit;  // returns the root
  const char* want;                                  // part of the output
  const char* proj = nullptr;                        // the circuit's projection
};

std::string run(int (*fn)(int, char**), Args args) {
  std::vector<char*> argv;
  for (auto& a : args) argv.push_back(a.data());
  std::ostringstream out;
  auto* const old = std::cout.rdbuf(out.rdbuf());
  const int ret = fn((int)argv.size(), argv.data());
  std::cout.rdbuf(old);
  return "exit " + std::to_string(ret) + "\n" + out.str();
}

void expect(const std::string& what, const std::string& out, const std::string& want) {
  if (out.find(want) != std::string::npos) return;
  std::cerr << "FAILED: " << what << ": no '" << want << "' in:\n" << out;
  failures++;
}

uint64_t decide(bdnnf::Writer& w, const V& a, uint64_t ka, const V& b, uint64_t kb) {
  w.begin_or();
  w.or_arc(a, ka);
  w.or_arc(b, kb);
  return w.end_or();
}

const std::vector<Case> cases = {
  // 1 or 2
  {"right", "p cnf 2 1\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return decide(w, {1}, w.add_and(K{}, V{}, V{2}), {-1, 2}, T); }, "s CERTIFIED\nc s exact arb int 3\n"},
  {"the clauses shift no numbers", "p cnf 2 4\n1 -1 0\n1 2 0\n2 1 1 0\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return decide(w, {1}, w.add_and(K{}, V{}, V{2}), {-1, 2}, T); }, "s CERTIFIED\nc s exact arb int 3\n"},
  {"shared node", "p cnf 3 1\n2 3 0\n", 3,
   [](bdnnf::Writer& w) {
     const auto s = decide(w, {2}, w.add_and(K{}, V{}, V{3}), {-2, 3}, T);
     return decide(w, {1}, s, {-1}, s);
   }, "s CERTIFIED\nc s exact arb int 6\n"},
  {"product", "p cnf 3 2\n1 0\n2 3 0\n", 3,
   [](bdnnf::Writer& w) {
     const auto s = decide(w, {2}, w.add_and(K{}, V{}, V{3}), {-2, 3}, T);
     return w.add_and(K{s}, V{1}, V{});
   }, "s CERTIFIED\nc s exact arb int 3\n"},
  {"unsat", "p cnf 1 2\n1 0\n-1 0\n", 1, [](bdnnf::Writer&) { return F; }, "s CERTIFIED\nc s exact arb int 0\n"},
  {"empty clause", "p cnf 1 1\n0\n", 1, [](bdnnf::Writer&) { return F; }, "s CERTIFIED\nc s exact arb int 0\n"},

  {"a model is missing", "p cnf 2 1\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return decide(w, {1, 2}, T, {-1, 2}, T); }, "the circuit lacks a model of the CNF: 1 -2\n"},
  {"no models at all", "p cnf 1 1\n1 0\n", 1, [](bdnnf::Writer&) { return F; }, "the circuit lacks a model of the CNF: 1\n"},
  {"a model too many", "p cnf 2 1\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return w.add_and(K{}, V{}, V{1, 2}); }, "(1 2 0) of certify_cases.cnf is not implied"},
  {"the empty clause, and a model", "p cnf 1 1\n0\n", 1,
   [](bdnnf::Writer& w) { return w.add_and(K{}, V{1}, V{}); }, "the CNF has the empty clause, the circuit has a model"},
  {"the arcs overlap", "p cnf 2 1\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return decide(w, {1}, w.add_and(K{}, V{}, V{2}), {2}, w.add_and(K{}, V{}, V{1})); }, "arcs 0 and 1"},
  {"a variable used twice", "p cnf 2 1\n1 2 0\n", 2,
   [](bdnnf::Writer& w) {
     const auto s = decide(w, {1}, w.add_and(K{}, V{}, V{2}), {-1, 2}, T);
     return w.add_and(K{s}, V{1}, V{});
   }, "share var 1"},
  {"other number of variables", "p cnf 3 1\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return decide(w, {1}, w.add_and(K{}, V{}, V{2}), {-1, 2}, T); }, "the circuit has 2 vars, the CNF 3"},

  {"projected", "p cnf 2 1\nc p show 1 0\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return decide(w, {1}, T, {-1, 2}, T); }, "s CERTIFIED\nc s exact arb int 2\n", "1"},
  {"nothing is shown", "p cnf 2 1\nc p show 0\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return w.add_and(K{}, V{-1, 2}, V{}); }, "s CERTIFIED\nc s exact arb int 1\n", ""},
  {"nothing is shown, unsat", "p cnf 1 2\nc p show 0\n1 0\n-1 0\n", 1,
   [](bdnnf::Writer&) { return F; }, "s CERTIFIED\nc s exact arb int 0\n", ""},
  {"everything is shown", "p cnf 2 1\nc p show 2 1 0\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return decide(w, {1}, w.add_and(K{}, V{}, V{2}), {-1, 2}, T); }, "s CERTIFIED\nc s exact arb int 3\n", "1 2"},
  {"a projected model is missing", "p cnf 2 1\nc p show 1 0\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return w.add_and(K{}, V{1}, V{2}); }, "the circuit lacks a model of the CNF: -1 2\n", "1"},
  {"the arcs differ only outside the projection", "p cnf 2 1\nc p show 1 0\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return decide(w, {2}, w.add_and(K{}, V{}, V{1}), {1, -2}, T); }, "differ only outside the projection", "1"},
  {"a wrong witness", "p cnf 2 1\nc p show 1 0\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return decide(w, {1}, T, {-1, -2}, T); }, "is not implied", "1"},
  {"the projections differ", "p cnf 2 1\nc p show 2 0\n1 2 0\n", 2,
   [](bdnnf::Writer& w) { return decide(w, {1}, T, {-1, 2}, T); }, "different projections", "1"},
};

// what read_cnf() says about the text: the shown variables, or its error
std::string shown(const std::string& path) {
  try {
    const Cnf c = read_cnf(path);
    std::string r = c.projected ? "shows" : "all";
    if (c.projected) for (uint32_t v = 1; v <= c.nvars; v++) if (c.counted((int)v)) r += " " + std::to_string(v);
    return r;
  } catch (const bdnnf::Error& e) { return e.what(); }
}
const std::vector<std::pair<const char*, const char*>> show_lines = {
  {"p cnf 3 0\n", "all"},
  {"p cnf 3 0\nc p show 3 1 0\n", "shows 1 3"},
  {"p cnf 3 0\nc p show 1 2 3 0\n", "all"},
  {"p cnf 3 0\nc p show 0\n", "shows"},
  {"p cnf 3 0\nc p optshow 1 2 0\nc p weight 1 0.5 0\nc a comment\n", "all"},
  {"p cnf 3 0\nc p show 1\n", "has to end in 0"},
  {"p cnf 3 0\nc p show 1 0 2 0\n", "has to end in 0"},
  {"p cnf 3 0\nc p show 1 x 0\n", "has to end in 0"},
  {"p cnf 3 0\nc p show 4 0\n", "bad variable"},
  {"p cnf 3 0\nc p show -1 0\n", "bad variable"},
  {"p cnf 3 0\nc p show 1 0\nc p show 1 0\n", "a second 'c p show'"},
  {"c p show 1 0\np cnf 3 0\n", "before the header"},
  {"p cnf 3 0\nc ind 1 0\n", "'c ind' is not supported"},
};
}  // namespace

int main() {
  const std::string cnf = "certify_cases.cnf", circ = "certify_cases.bdnnf", proof = "certify_cases.proof";
  for (const auto& c : cases) {
    std::ofstream(cnf) << c.cnf;
    {
      bdnnf::Writer w;
      w.open(circ, c.nvars, c.proj ? bdnnf::KV{{"projection", c.proj}} : bdnnf::KV{});
      const uint64_t root = c.circuit(w);
      // claims nothing: certify has to find out by itself
      w.finish(root, 0);
    }
    const std::string want = c.want;
    const bool good = want.rfind("s CERTIFIED", 0) == 0;
    const auto out = run(bdnnf_certify, {"certify", circ, "--cnf", cnf, "--proof", proof});
    expect(c.name, out, want);
    expect(c.name, out, good ? "exit 0\n" : "exit 1\ns NOT CERTIFIED\n");
    if (good) expect(std::string(c.name) + ", proof",
        run(bdnnf_verify_proof, {"verify-proof", proof, "--cnf", cnf, "--circuit", circ}), "exit 0\nc steps");
  }
  for (const auto& [text, want] : show_lines) {
    std::ofstream(cnf) << text;
    const auto out = shown(cnf);
    if (std::string(want).rfind("all", 0) == 0 || std::string(want).rfind("shows", 0) == 0) {
      if (out != want) { std::cerr << "FAILED: " << text << out << "\n"; failures++; }
    } else expect(text, out, want);
  }
  for (const auto& f : {cnf, circ, proof}) std::remove(f.c_str());
  if (failures) return 1;
  std::cout << cases.size() + show_lines.size() << " cases OK\n";
  return 0;
}
