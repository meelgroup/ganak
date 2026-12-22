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


#include <cinttypes>
#include <climits>
#include <cstdint>
#include <cstdio>
#include <string>
#include <unordered_map>
#include <vector>

#include "bdnnf.hpp"
#include "bdnnf_certify.hpp"
#include "proof_write.hpp"
#include "rup_check.hpp"

#ifdef BDNNF_CADICAL
#include <cadical.hpp>
#include <tracer.hpp>

namespace {

class CheckingTracer : public CaDiCaL::Tracer {
public:
  RupChecker rup;
  const std::vector<int>* adding = nullptr;  // the clause being given to CaDiCaL
  uint64_t node = 0, arc = 0;  // it is the definition of node, for 0 a clause of the CNF, for 1 "not the root"
  ProofWriter out;             // CaDiCaL may derive clauses before it has all of the CNF: numbers start after it
  int64_t empty_input = 0;  // number of an empty clause of the CNF: nothing is derived then

  void add_original_clause(int64_t id, bool, const std::vector<int>& cl, bool) override {
    if (!adding || !same(cl, *adding)) {
      if (rup.err.empty()) rup.err = "CaDiCaL reported an input clause it was not given";
      return;
    }
    rup.add_input(id, cl);
    if (!out.is_open()) return;
    num[id] = node == 0 ? ++last_input : node == 1 ? out.not_root() : out.define((int64_t)node, arc);
    if (cl.empty() && node == 0) empty_input = last_input;
  }
  void add_derived_clause(int64_t id, bool, int, const std::vector<int>& cl,
                          const std::vector<int64_t>& hints) override {
    if (!rup.add_derived(id, cl, hints) || !out.is_open()) return;
    std::vector<int64_t> hs;
    for (int64_t h : hints) hs.push_back(num.at(h));
    num[id] = out.add(cl, hs);
  }
  void delete_clause(int64_t id, bool, const std::vector<int>&) override {
    rup.del(id);
    if (!out.is_open()) return;
    const auto it = num.find(id);
    if (it == num.end()) return;
    out.del({it->second});
    num.erase(it);
  }

private:
  std::unordered_map<int64_t, int64_t> num;  // CaDiCaL's IDs to those in the proof
  int64_t last_input = 0;
  static bool subset(const std::vector<int>& a, const std::vector<int>& b) {
    for (int l : a) {
      bool found = false;
      for (int m : b) found |= l == m;
      if (!found) return false;
    }
    return true;
  }
  static bool same(const std::vector<int>& a, const std::vector<int>& b) { return subset(a, b) && subset(b, a); }
};

}  // namespace

// Only "parts true => node true" is encoded: a model of the CNF that the circuit
// lacks satisfies these clauses with a false root, so UNSAT rules it out.
ForwardResult bdnnf_forward_check(bdnnf::Reader& r, const Cnf& cnf,
                                  const std::string& proof) {
  ForwardResult res;
  if ((uint64_t)r.nvars + r.nnodes + 2 > (uint64_t)INT_MAX / 2) {
    res.err = "circuit too large for the SAT solver";
    return res;
  }
  CheckingTracer tracer;
  if (!proof.empty()) {
    if (!tracer.out.open(proof, true, r.nvars, (int64_t)cnf.clauses.size())) {
      res.err = "cannot write " + proof;
      return res;
    }
  }
  auto close = [&]() {
    tracer.out.close();
    if (tracer.out.failed) res.err = "writing " + proof + " failed";
  };
  // the checker knows that the constant true is implied
  if (r.root == 1) {
    close();
    return res;
  }
  CaDiCaL::Solver s;
  s.connect_proof_tracer(&tracer, true);
  auto add = [&](const std::vector<int>& cl, uint64_t node = 0, uint64_t arc = 0) {
    tracer.adding = &cl;
    tracer.node = node;
    tracer.arc = arc;
    s.clause(cl);
    tracer.adding = nullptr;
  };
  auto var = [&](uint64_t id) { return (int)(r.nvars + id - 1); };

  for (const auto& c : cnf.clauses) add(c);
  std::vector<int> cl;
  if (r.root != 0) {
    r.scan([&](uint64_t id, const bdnnf::Node& nd) {
      if (nd.kind == bdnnf::K_AND) {
        cl.assign(1, var(id));
        for (int l : nd.units) if (cnf.counted(l)) cl.push_back(-l);
        for (uint64_t k : nd.kids) {
          if (k == 0) return;
          if (k != 1) cl.push_back(-var(k));
        }
        add(cl, id);
        return;
      }
      for (size_t i = 0; i < nd.arcs.size(); i++) {
        const auto& a = nd.arcs[i];
        if (a.child == 0) continue;
        cl.assign(1, var(id));
        for (int l : a.lits) if (cnf.counted(l)) cl.push_back(-l);
        if (a.child != 1) cl.push_back(-var(a.child));
        add(cl, id, i);
      }
    });
    add({-var(r.root)}, 1);
  }

  const int ret = s.solve();
  if (tracer.out.is_open() && tracer.empty_input) tracer.out.add({}, {tracer.empty_input});
  if (ret == 10) {
    res.err = "the circuit lacks a model of the CNF:";
    for (uint32_t v = 1; v <= r.nvars; v++) res.err += " " + std::to_string(s.val((int)v) > 0 ? (int)v : -(int)v);
  } else if (ret != 20) {
    res.err = "the SAT solver gave no answer";
  } else if (!tracer.rup.err.empty()) {
    res.err = "bad proof from the SAT solver: " + tracer.rup.err;
  } else if (!tracer.rup.have_empty) {
    res.err = "the SAT solver's proof does not end in the empty clause";
  }
  res.steps = tracer.rup.num_checked;
  s.disconnect_proof_tracer(&tracer);
  close();
  return res;
}

#else

ForwardResult bdnnf_forward_check(bdnnf::Reader&, const Cnf&, const std::string&) {
  ForwardResult res;
  res.err = "this bdnnf was built without CaDiCaL";
  return res;
}

#endif
