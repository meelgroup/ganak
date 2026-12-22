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
#include "rup_check.hpp"

#ifdef BDNNF_CADICAL
#include <cadical.hpp>
#include <tracer.hpp>

namespace {

class CheckingTracer : public CaDiCaL::Tracer {
public:
  RupChecker rup;
  const std::vector<int>* adding = nullptr;  // the clause being given to CaDiCaL
  std::string what;                          // its line in the proof, empty: a clause of the CNF
  int64_t last = 0;  // CaDiCaL may derive clauses before it has all of the CNF: start after it
  FILE* out = nullptr;
  int64_t empty_input = 0;  // number of an empty clause of the CNF: nothing is derived then

  void add_original_clause(int64_t id, bool, const std::vector<int>& cl, bool) override {
    if (!adding || !same(cl, *adding)) {
      if (rup.err.empty()) rup.err = "CaDiCaL reported an input clause it was not given";
      return;
    }
    rup.add_input(id, cl);
    if (!out) return;
    num[id] = what.empty() ? ++last_input : ++last;
    if (cl.empty() && what.empty()) empty_input = last_input;
    if (!what.empty()) std::fprintf(out, "%" PRId64 " %s 0\n", last, what.c_str());
  }
  void add_derived_clause(int64_t id, bool, int, const std::vector<int>& cl,
                          const std::vector<int64_t>& hints) override {
    if (!rup.add_derived(id, cl, hints) || !out) return;
    num[id] = ++last;
    std::fprintf(out, "%" PRId64, last);
    for (int l : cl) std::fprintf(out, " %d", l);
    std::fprintf(out, " 0");
    for (int64_t h : hints) std::fprintf(out, " %" PRId64, num.at(h));
    std::fprintf(out, " 0\n");
  }
  void delete_clause(int64_t id, bool, const std::vector<int>&) override {
    rup.del(id);
    if (!out) return;
    const auto it = num.find(id);
    if (it == num.end()) return;
    std::fprintf(out, "%" PRId64 " d %" PRId64 " 0\n", last, it->second);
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
ForwardResult bdnnf_forward_check(bdnnf::Reader& r, const std::vector<std::vector<int>>& cnf,
                                  const std::string& proof) {
  ForwardResult res;
  if ((uint64_t)r.nvars + r.nnodes + 2 > (uint64_t)INT_MAX / 2) {
    res.err = "circuit too large for the SAT solver";
    return res;
  }
  CheckingTracer tracer;
  tracer.last = (int64_t)cnf.size();
  if (!proof.empty()) {
    tracer.out = std::fopen(proof.c_str(), "wb");
    if (!tracer.out) {
      res.err = "cannot write " + proof;
      return res;
    }
  }
  auto close = [&]() {
    if (!tracer.out) return;
    const bool bad = std::ferror(tracer.out) != 0;
    if (std::fclose(tracer.out) != 0 || bad) res.err = "writing " + proof + " failed";
    tracer.out = nullptr;
  };
  // the checker knows that the constant true is implied
  if (r.root == 1) {
    close();
    return res;
  }
  CaDiCaL::Solver s;
  s.connect_proof_tracer(&tracer, true);
  auto add = [&](const std::vector<int>& cl, const std::string& what = "") {
    tracer.adding = &cl;
    tracer.what = what;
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
        add(cl, "n " + std::to_string(id) + " 0");
        return;
      }
      for (size_t i = 0; i < nd.arcs.size(); i++) {
        const auto& a = nd.arcs[i];
        if (a.child == 0) continue;
        cl.assign(1, var(id));
        for (int l : a.lits) cl.push_back(-l);
        if (a.child != 1) cl.push_back(-var(a.child));
        add(cl, "n " + std::to_string(id) + " " + std::to_string(i));
      }
    });
    add({-var(r.root)}, "r");
  }

  const int ret = s.solve();
  if (tracer.out && tracer.empty_input)
    std::fprintf(tracer.out, "%" PRId64 " 0 %" PRId64 " 0\n", ++tracer.last, tracer.empty_input);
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

ForwardResult bdnnf_forward_check(bdnnf::Reader&, const std::vector<std::vector<int>>&, const std::string&) {
  ForwardResult res;
  res.err = "this bdnnf was built without CaDiCaL";
  return res;
}

#endif
