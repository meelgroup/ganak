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

// bdnnf verify-proof, verify-cpog: is what we wrote sane? For tests and debugging: the
// certified checker is in lean/, CPOG's in https://github.com/rebryant/cpog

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

struct Cpog {
  struct Node {
    std::vector<uint64_t> vars;  // a bit for each input var it depends on
    mpq_class density;           // of its models
  };
  const Cnf& cnf;
  int nv;
  RupChecker rup;
  std::unordered_map<int, Node> nodes;
  std::unordered_set<int64_t> defining;
  int64_t last = 0, nderived = 0, ndeleted = 0;
  int root = 0;

  explicit Cpog(const Cnf& _cnf) : cnf(_cnf), nv((int)_cnf.nvars) {
    rup.strict = true;
    for (const auto& cl : cnf.clauses) rup.add_input(++last, cl);
  }

  void new_id(int64_t id, uint64_t line) {
    if (id <= last) wrong(line, "ID " + to_string(id) + " does not grow, the last was " + to_string(last));
    last = id;
  }
  void lit_ok(int l, uint64_t line) const {
    if (l == 0 || (std::abs(l) > nv && !nodes.count(std::abs(l)))) wrong(line, "no variable or node for literal " + to_string(l));
  }
  [[nodiscard]] Node literal(int l) const {
    Node x;
    if (std::abs(l) <= nv) {
      const auto v = (size_t)std::abs(l);
      x.vars.assign((size_t)nv / 64 + 1, 0);
      x.vars[v / 64] = 1ULL << (v % 64);
      x.density = mpq_class(1, 2);
    } else {
      x = nodes.at(std::abs(l));
      if (l < 0) x.density = 1 - x.density;
    }
    return x;
  }
  void define(int64_t id, const std::vector<int>& cl, uint64_t line) {
    new_id(id, line);
    rup.add_input(id, cl);
    defining.insert(id);
  }

  void node(LineReader& in, int64_t id, bool sum) {
    const int v = in.lit();
    if (v <= nv || nodes.count(v)) in.bad("node " + to_string(v) + " is not new");
    std::vector<int> kids;
    std::vector<int64_t> hints;
    if (sum) {
      kids = {in.lit(), in.lit()};
      in.ids(hints);
    } else in.lits(kids);
    Node x;
    x.vars.assign((size_t)nv / 64 + 1, 0);
    x.density = sum ? 0 : 1;
    for (int k : kids) {
      lit_ok(k, in.line);
      const Node y = literal(k);
      for (size_t i = 0; i < x.vars.size(); i++) {
        if (!sum && (x.vars[i] & y.vars[i]) != 0) wrong(in.line, "the children of product " + to_string(v) + " share a variable");
        x.vars[i] |= y.vars[i];
      }
      if (sum) x.density += y.density;
      else x.density *= y.density;
    }
    if (sum) {
      for (int64_t h : hints) if (!defining.count(h)) wrong(in.line, "hint " + to_string(h) + " is not a defining clause");
      if (!rup.follows({-kids[0], -kids[1]}, hints))
        wrong(in.line, "the children of sum " + to_string(v) + " may both be true: " + rup.reason());
    }
    std::vector<int> cl{sum ? -v : v};
    for (int k : kids) cl.push_back(sum ? k : -k);
    define(id++, cl, in.line);
    for (int k : kids) define(id++, sum ? std::vector<int>{v, -k} : std::vector<int>{-v, k}, in.line);
    nodes.emplace(v, std::move(x));
  }

  void run(const std::string& path) {
    LineReader in(path);
    std::vector<int> cl;
    std::vector<int64_t> hints;
    while (in.next()) {
      char c = in.letter();
      if (c == 'c') continue;
      if (c == 'r') {
        if (root != 0) in.bad("a second root");
        root = in.lit();
        lit_ok(root, in.line);
      } else if (c == 'd') {
        const int64_t id = in.num();
        in.ids(hints);
        const auto* old = rup.find(id);
        if (old == nullptr) wrong(in.line, "deletes clause " + to_string(id) + ", which does not exist");
        if (defining.count(id)) wrong(in.line, "deletes the defining clause " + to_string(id));
        cl = *old;
        rup.del(id);
        if (!rup.follows(cl, hints)) wrong(in.line, "clause " + to_string(id) + " does not follow from what is left: " + rup.reason());
        ndeleted++;
      } else if (c == 0) {
        const int64_t id = in.num();
        c = in.letter();
        if (c == 'a') {
          in.lits(cl);
          in.ids(hints);
          for (int l : cl) lit_ok(l, in.line);
          new_id(id, in.line);
          if (!rup.add_derived(id, cl, hints)) wrong(in.line, rup.err);
          nderived++;
        } else if (c == 'p' || c == 's') node(in, id, c == 's');
        else in.bad("unknown step");
      } else in.bad(std::string("unknown step '") + c + "'");
      in.end();
    }
    if (root == 0) throw Wrong{"no root"};
    const auto* unit = rup.find(last);
    if (unit == nullptr || *unit != std::vector<int>{root}) throw Wrong{"the last clause is not the root"};
    if (rup.size() != defining.size() + (defining.count(last) ? 0 : 1)) throw Wrong{"clauses other than the root are left"};
    mpz_class all = 1;
    all <<= (unsigned long)nv;
    const mpq_class count = literal(root).density * all;
    if (count.get_den() != 1) throw Wrong{"the count is not an integer"};
    std::cout << "c nodes " << nodes.size() << " clauses " << nderived << " deleted " << ndeleted
              << "\ns VERIFIED\nc s exact arb int " << count.get_num().get_str() << "\n";
  }
};

struct Args {
  std::string path, cnf, circuit;
};

bool parse(int argc, char** argv, bool circuit, Args& a) {
  for (int i = 1; i < argc; i++) {
    const std::string x = argv[i];
    if (x == "--cnf" && i + 1 < argc && a.cnf.empty()) a.cnf = argv[++i];
    else if (circuit && x == "--circuit" && i + 1 < argc && a.circuit.empty()) a.circuit = argv[++i];
    else if (!x.empty() && x[0] != '-' && a.path.empty()) a.path = x;
    else return false;
  }
  return !a.path.empty() && !a.cnf.empty();
}
}  // namespace

int bdnnf_verify_proof(int argc, char** argv) {
  Args a;
  if (!parse(argc, argv, true, a)) {
    std::cerr << "Usage: bdnnf verify-proof <proof> --cnf F [--circuit C]\n\n"
      "Checks each step of a proof: ganak --lrat, or with its circuit C ganak --certify\n"
      "and bdnnf certify --proof. Not the certified checker, that is in lean/.\n";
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

int bdnnf_verify_cpog(int argc, char** argv) {
  Args a;
  if (!parse(argc, argv, false, a)) {
    std::cerr << "Usage: bdnnf verify-cpog <in.cpog> --cnf F\n\n"
      "Checks each step of a CPOG file (bdnnf to-cpog), and prints the model count.\n";
    return EXIT_FAILURE;
  }
  try {
    const Cnf cnf = read_cnf(a.cnf);
    if (cnf.projected) throw Error("CPOG has no projection");
    Cpog(cnf).run(a.path);
  } catch (const Wrong& w) {
    return verdict(w);
  } catch (const Error& e) {
    return verdict({e.what()});
  }
  return EXIT_SUCCESS;
}
