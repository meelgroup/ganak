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

// bdnnf verify-proof: is what we wrote sane? For tests and debugging: the certified checker is in lean/

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <gmpxx.h>

#include "bdnnf.hpp"
#include "cnf_strict.hpp"
#include "proof_read.hpp"
#include "rup_check.hpp"

namespace {
using bdnnf::Error;
using std::to_string;

struct Wrong { std::string what; };

[[noreturn]] void wrong(uint64_t line, const std::string& m) { throw Wrong{"line " + to_string(line) + ": " + m}; }

int verdict(const Wrong& w) {
  std::cout << "s NOT VERIFIED\nc " << w.what << "\n";
  return EXIT_FAILURE;
}

void verify_proof(const std::string& path, const Cnf& cnf, const std::string& circuit) {
  const auto n = (int64_t)cnf.nvars;
  bdnnf::Reader r;
  // node -> arc -> "the node, or not this arc"
  std::unordered_map<int64_t, std::vector<std::vector<int>>> defs;
  if (!circuit.empty()) {
    r.open(circuit);
    if (r.nvars != cnf.nvars) throw Wrong{"the circuit and the CNF have different numbers of vars"};
    read_proof(path, [&](const ProofLine& p) { if (p.kind == ProofLine::define) defs[p.node]; });
    r.scan([&](uint64_t id, const bdnnf::Node& nd) {
      const auto it = defs.find((int64_t)id);
      if (it == defs.end()) return;
      const auto var = [&](uint64_t node) { return (int)(n + (int64_t)node - 1); };
      auto add = [&](const std::vector<int32_t>& lits, const std::vector<uint64_t>& kids) {
        std::vector<int> cl{var(id)};
        for (int l : lits) if (cnf.counted(l)) cl.push_back(-l);
        for (uint64_t k : kids) {
          if (k == 0) cl.push_back(-var(id));  // the arc is false: a tautology
          else if (k != 1) cl.push_back(-var(k));
        }
        it->second.push_back(std::move(cl));
      };
      if (nd.kind == bdnnf::K_AND) add(nd.units, nd.kids);
      else for (const auto& a : nd.arcs) add(a.lits, {a.child});
    });
  }
  const int64_t max_var = n + (circuit.empty() ? 0 : (int64_t)r.nnodes);

  RupChecker rup;
  int64_t last = 0;
  for (const auto& cl : cnf.clauses) rup.add_input(++last, cl);
  std::unordered_set<int64_t> unused;
  uint64_t steps = 0, nhints = 0, deleted = 0, ndefs = 0;
  bool ended = false;
  read_proof(path, [&](const ProofLine& p) {
    if (p.kind == ProofLine::del) {
      for (const int64_t h : p.hints) if (!rup.del(h)) wrong(p.line, "deletes clause " + to_string(h) + ", which does not exist");
      deleted += p.hints.size();
      return;
    }
    if (ended) wrong(p.line, "a step after the empty clause");
    if (p.id <= last) wrong(p.line, "ID " + to_string(p.id) + " does not grow, the last was " + to_string(last));
    last = p.id;
    if (p.kind != ProofLine::add) {
      if (circuit.empty()) wrong(p.line, "a step about the circuit, give it with --circuit");
      ndefs++;
      if (p.kind == ProofLine::not_root) {
        if (r.root < 2) wrong(p.line, "the root is a constant");
        rup.add_input(p.id, {(int)-(n + (int64_t)r.root - 1)});
      } else {
        const auto& arcs = defs[p.node];
        if (p.node < 2 || arcs.empty()) wrong(p.line, "no node " + to_string(p.node) + " with arcs");
        if (p.arc < 0 || p.arc >= (int64_t)arcs.size()) wrong(p.line, "node " + to_string(p.node) + " has no arc " + to_string(p.arc));
        rup.add_input(p.id, arcs[(size_t)p.arc]);
      }
    } else {
      for (int l : p.lits) if (std::abs((int64_t)l) > max_var) wrong(p.line, "no variable or node for literal " + to_string(l));
      if (!rup.add_derived(p.id, p.lits, p.hints)) wrong(p.line, rup.err);
      for (const int64_t h : p.hints) unused.erase(h);
      steps++;
      nhints += p.hints.size();
      ended = p.lits.empty();
    }
    if (!ended) unused.insert(p.id);
  });
  // nothing to show if the circuit is the constant true
  if (!circuit.empty() && r.root != 1 && !ended && !rup.have_empty) throw Wrong{"the proof does not end in the empty clause"};
  std::cout << "c steps " << steps << " hints " << nhints << " deleted " << deleted << " circuit " << ndefs
            << " unused " << unused.size() << " empty-clause " << (ended || rup.have_empty) << "\ns VERIFIED\n";
}

struct Args {
  std::string path, cnf, circuit;
};

bool parse(int argc, char** argv, Args& a) {
  for (int i = 1; i < argc; i++) {
    const std::string x = argv[i];
    if (x == "--cnf" && i + 1 < argc && a.cnf.empty()) a.cnf = argv[++i];
    else if (x == "--circuit" && i + 1 < argc && a.circuit.empty()) a.circuit = argv[++i];
    else if (!x.empty() && x[0] != '-' && a.path.empty()) a.path = x;
    else return false;
  }
  return !a.path.empty() && !a.cnf.empty();
}
}  // namespace

int bdnnf_verify_proof(int argc, char** argv) {
  Args a;
  if (!parse(argc, argv, a)) {
    std::cerr << "Usage: bdnnf verify-proof <proof> --cnf F [--circuit C]\n\n"
      "Checks each step of a proof of ganak --certify, C is its circuit.\n"
      "Not the certified checker, that is in lean/.\n";
    return EXIT_FAILURE;
  }
  try {
    verify_proof(a.path, read_cnf(a.cnf), a.circuit);
  } catch (const Wrong& w) {
    return verdict(w);
  } catch (const Error& e) {
    return verdict({e.what()});
  }
  return EXIT_SUCCESS;
}

int bdnnf_dump_proof(int argc, char** argv) {
  if (argc < 2 || argc > 3 || (argv[1][0] == '-' && argv[1][1] != 0)) {
    std::cerr << "Usage: bdnnf dump-proof <proof> [out.txt]      (\"-\" or omitted out => stdout)\n\n"
      "A proof as text, see spec-proof.md\n";
    return EXIT_FAILURE;
  }
  try {
    proof_to_text(argv[1], argc == 3 ? argv[2] : "-");
  } catch (const Error& e) {
    std::cerr << "bdnnf dump-proof: " << e.what() << "\n";
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
