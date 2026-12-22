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


#include <climits>
#include <cstdint>
#include <string>
#include <vector>

#include "bdnnf.hpp"
#include "bdnnf_certify.hpp"
#include "rup_check.hpp"

#ifdef BDNNF_CADICAL
#include <cadical.hpp>
#include <tracer.hpp>

namespace {

class CheckingTracer : public CaDiCaL::Tracer {
public:
  RupChecker rup;
  const std::vector<int>* adding = nullptr;  // the clause being given to CaDiCaL

  void add_original_clause(int64_t id, bool, const std::vector<int>& cl, bool) override {
    if (!adding || !same(cl, *adding)) {
      if (rup.err.empty()) rup.err = "CaDiCaL reported an input clause it was not given";
      return;
    }
    rup.add_input(id, cl);
  }
  void add_derived_clause(int64_t id, bool, int, const std::vector<int>& cl,
                          const std::vector<int64_t>& hints) override {
    rup.add_derived(id, cl, hints);
  }
  void delete_clause(int64_t id, bool, const std::vector<int>&) override { rup.del(id); }

private:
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
ForwardResult bdnnf_forward_check(bdnnf::Reader& r, const std::vector<std::vector<int>>& cnf) {
  ForwardResult res;
  if ((uint64_t)r.nvars + r.nnodes + 2 > (uint64_t)INT_MAX / 2) {
    res.err = "circuit too large for the SAT solver";
    return res;
  }
  if (r.root == 1) return res;

  CheckingTracer tracer;
  CaDiCaL::Solver s;
  s.connect_proof_tracer(&tracer, true);
  auto add = [&](const std::vector<int>& cl) {
    tracer.adding = &cl;
    s.clause(cl);
    tracer.adding = nullptr;
  };
  auto var = [&](uint64_t id) { return (int)(r.nvars + id - 1); };

  for (const auto& cl : cnf) add(cl);
  std::vector<int> cl;
  if (r.root != 0) {
    r.scan([&](uint64_t id, const bdnnf::Node& nd) {
      if (nd.kind == bdnnf::K_AND) {
        cl.assign(1, var(id));
        for (int l : nd.units) cl.push_back(-l);
        for (uint64_t k : nd.kids) {
          if (k == 0) return;
          if (k != 1) cl.push_back(-var(k));
        }
        add(cl);
        return;
      }
      for (const auto& a : nd.arcs) {
        if (a.child == 0) continue;
        cl.assign(1, var(id));
        for (int l : a.lits) cl.push_back(-l);
        if (a.child != 1) cl.push_back(-var(a.child));
        add(cl);
      }
    });
    add({-var(r.root)});
  }

  const int ret = s.solve();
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
  return res;
}

#else

ForwardResult bdnnf_forward_check(bdnnf::Reader&, const std::vector<std::vector<int>>&) {
  ForwardResult res;
  res.err = "this bdnnf was built without CaDiCaL";
  return res;
}

#endif
