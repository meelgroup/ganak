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

// bdnnf to-cpog: a circuit and its proof as a CPOG file (Bryant, Nawrocki, Avigad, Heule,
// "Certified Knowledge Compilation with Application to Verified Model Counting", SAT 2023),
// for the checkers in https://github.com/rebryant/cpog. If the CNF is projected, as SCPOG (Bryant, Tan,
// Heule, "Certifying Projected Knowledge Compilation", SAT 2025), for https://github.com/rebryant/scpog

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "bdnnf.hpp"
#include "cnf_strict.hpp"
#include "proof_read.hpp"

namespace {
using bdnnf::Error;
using Ids = std::vector<int64_t>;

// Clauses by ID, and unit propagation that keeps the hints CPOG's checkers want:
// each one unit, with a literal that is not true yet, up to the conflict.
class Replay {
public:
  std::vector<std::vector<int>> db{{}};  // from ID 1

  int64_t add(std::vector<int> cl) {
    if (db.size() > (size_t)INT_MAX) throw Error("more than 2^31 clauses, too many for CPOG");
    db.push_back(std::move(cl));
    return (int64_t)db.size() - 1;
  }
  void start() {
    for (int v : trail) val[(size_t)v] = 0;
    trail.clear();
    kept.clear();
    conflict = false;
  }
  // false: already false
  bool set(int l) {
    const int x = value(l);
    if (x == 0) {
      val[(size_t)std::abs(l)] = l > 0 ? 1 : -1;
      trail.push_back(std::abs(l));
    }
    return x >= 0;
  }
  // in whichever order works
  void use(const Ids& group) {
    for (bool more = true; more && !conflict;) {
      more = false;
      for (const int64_t id : group) {
        if (conflict) break;
        int unit = 0;
        bool skip = false;
        for (const int l : db[(size_t)id]) {
          const int x = value(l);
          if (x < 0 || l == unit) continue;
          if (x > 0 || unit != 0) { skip = true; break; }
          unit = l;
        }
        if (skip) continue;
        kept.push_back(id);
        if (unit == 0) conflict = true;
        else { set(unit); more = true; }
      }
    }
  }
  bool conflict = false;
  Ids kept;

private:
  std::vector<signed char> val;
  std::vector<int> trail;
  int value(int l) {
    const auto v = (size_t)std::abs(l);
    if (v >= val.size()) val.resize(v + v / 2 + 1, 0);
    return l > 0 ? val[v] : -val[v];
  }
};

struct Op {
  char kind;  // p: product, s: sum, t: Skolem, true but for the reverse implication
  int var;
  std::vector<int> kids;
  int64_t id;  // of its first defining clause
  Ids hints;   // sum: why its two children exclude each other
};

class Exporter {
public:
  Exporter(bdnnf::Reader& _r, const Cnf& _cnf) : r(_r), cnf(_cnf), next_var((int)_cnf.nvars) {
    for (const auto& cl : cnf.clauses) rp.add(cl);
  }

  void run(const std::string& proof) {
    if (r.root != 1) read(proof);
    circuit();
    // a root without children is always true, by its definition
    if (ops.empty() || !ops.back().kids.empty()) refutation();
  }

  void write(std::ostream& out) const {
    auto list = [&](const auto& xs) {
      for (const auto x : xs) out << ' ' << x;
      out << " 0";
    };
    // SCPOG's checker refuses projected-out literals only in nodes after this line
    if (cnf.projected) out << "r " << root << "\n";
    for (const auto& op : ops) {
      out << op.id << ' ' << op.kind << ' ' << op.var;
      if (op.kind == 's') {
        for (int k : op.kids) out << ' ' << k;
        list(op.hints);
      } else list(op.kids);
      out << "\n";
    }
    if (!cnf.projected) out << "r " << root << "\n";
    std::vector<int64_t> num(rp.db.size());
    int64_t last = 0;
    for (; last < first_derived; last++) num[(size_t)last] = last;
    auto hints = [&](const Ids& hs) {
      for (const int64_t h : hs) out << ' ' << num[(size_t)h];
      out << " 0\n";
    };
    for (const auto& d : derived) {
      num[(size_t)d.id] = last++;
      out << num[(size_t)d.id] << " a";
      list(rp.db[(size_t)d.id]);
      hints(d.hints);
    }
    if (cnf.projected) return;  // SCPOG's checker does the rest itself
    // all but the root's
    for (size_t i = derived.empty() ? 0 : derived.size() - 1; i-- > 0;) {
      out << "d " << num[(size_t)derived[i].id];
      hints(derived[i].hints);
    }
    for (size_t i = 0; i < cnf.clauses.size(); i++) {
      out << "d " << i + 1;
      hints(input_hints[i]);
    }
  }

  // Why the circuit implies each clause of the CNF. After this, write() can be called.
  void imply_inputs() {
    std::vector<int> why(ops.size());  // 1 + a false child, or 0
    std::vector<char> need(ops.size());
    std::vector<char> in_cl(2 * (size_t)cnf.nvars + 2);
    auto code = [](int l) { return 2 * (size_t)std::abs(l) + (l > 0); };
    for (size_t c = 0; c < cnf.clauses.size(); c++) {
      const auto& cl = cnf.clauses[c];
      rp.start();
      bool taut = false;
      for (int l : cl) taut |= !rp.set(-l);
      Ids hints;
      if (!taut && r.root == 0) {
        rp.use({derived.back().id});
        rp.use(false_defs);
      } else if (!taut) {
        for (int l : cl) in_cl[code(l)] = 1;
        auto is_false = [&](int k) {
          return std::abs(k) <= (int)cnf.nvars ? in_cl[code(k)] != 0 : why[op_of(k)] != 0;
        };
        for (size_t i = 0; i < ops.size(); i++) {
          const auto& k = ops[i].kids;
          why[i] = 0;
          if (ops[i].kind == 's') why[i] = is_false(k[0]) && is_false(k[1]);
          else for (size_t j = 0; j < k.size() && !why[i]; j++) if (is_false(k[j])) why[i] = (int)j + 1;
        }
        std::fill(need.begin(), need.end(), 0);
        if (is_false(root)) need[op_of(root)] = 1;
        for (size_t i = ops.size(); i-- > 0;) {
          if (!need[i]) continue;
          for (size_t j = 0; j < ops[i].kids.size(); j++) {
            const int k = ops[i].kids[j];
            if ((ops[i].kind == 's' || (int)j + 1 == why[i]) && k > (int)cnf.nvars) need[op_of(k)] = 1;
          }
        }
        for (size_t i = 0; i < ops.size(); i++)
          if (need[i]) rp.use({ops[i].kind == 's' ? ops[i].id : ops[i].id + why[i]});
        if (!derived.empty()) rp.use({derived.back().id});
        for (int l : cl) in_cl[code(l)] = 0;
      }
      if (!taut && !rp.conflict) throw Error("the circuit does not imply clause " + std::to_string(c + 1));
      input_hints.push_back(rp.kept);
    }
  }

private:
  struct Derived { int64_t id; Ids hints; };
  bdnnf::Reader& r;
  const Cnf& cnf;
  Replay rp;
  int next_var;
  int root = 0;
  std::vector<Op> ops;
  std::vector<ProofLine> steps;  // those the end needs
  std::vector<Derived> derived;
  std::vector<Ids> input_hints;
  int64_t first_derived = 0;
  Ids false_defs;

  // By node of the circuit. ref: its var, 0 if it is always true
  std::vector<char> used;
  std::vector<int> ref;
  std::unordered_map<uint64_t, std::vector<Ids>> arc_defs;  // node -> arc -> "node, or not the arc"

  [[nodiscard]] size_t op_of(int var) const { return (size_t)(var - (int)cnf.nvars - 1); }

  void read(const std::string& path) {
    std::vector<ProofLine> all;
    std::unordered_map<int64_t, size_t> at;
    bool ended = false;
    int64_t last = (int64_t)cnf.clauses.size();
    read_proof(path, [&](const ProofLine& p) {
      if (ended || p.kind == ProofLine::del) return;
      if (p.id <= last) throw Error(path + " line " + std::to_string(p.line) + ": the ID does not grow");
      last = p.id;
      at[p.id] = all.size();
      all.push_back(p);
      ended = p.kind == ProofLine::add && p.lits.empty();
    });
    if (!ended || all.empty()) throw Error(path + " does not end in the empty clause");
    std::vector<char> need(all.size() - 1);
    need.push_back(1);
    for (size_t i = all.size(); i-- > 0;) {
      if (!need[i]) continue;
      for (const int64_t h : all[i].hints) {
        if (h >= 1 && h <= (int64_t)cnf.clauses.size()) continue;
        const auto it = at.find(h);
        if (it == at.end() || it->second >= i)
          throw Error(path + " line " + std::to_string(all[i].line) + ": no clause " + std::to_string(h));
        need[it->second] = 1;
      }
    }
    for (size_t i = 0; i < all.size(); i++) if (need[i]) steps.push_back(std::move(all[i]));
  }

  int product(std::vector<int> kids) {
    const int v = new_var();
    std::vector<int> cl{v};
    for (int k : kids) cl.push_back(-k);
    const int64_t id = rp.add(std::move(cl));
    for (int k : kids) rp.add({-v, k});
    ops.push_back({'p', v, std::move(kids), id, {}});
    return v;
  }
  int skolem(std::vector<int> lits) {
    const int v = new_var();
    const int64_t id = rp.add({v});
    for (int l : lits) rp.add({-v, l});
    ops.push_back({'t', v, std::move(lits), id, {}});
    return v;
  }
  int sum(int a, int b, Ids hints) {
    const int v = new_var();
    const int64_t id = rp.add({-v, a, b});
    rp.add({v, -a});
    rp.add({v, -b});
    ops.push_back({'s', v, {a, b}, id, std::move(hints)});
    return v;
  }
  int new_var() {
    if (next_var == INT_MAX) throw Error("more than 2^31 vars, too many for CPOG");
    return ++next_var;
  }

  // Free vars are left out: CPOG counts a var that a node does not have twice.
  // Projected-out literals go into a Skolem node, whose first clause is put in def.
  // False if there is nothing left, i.e. always true.
  bool items(const std::vector<int32_t>& lits, const std::vector<uint64_t>& kids, std::vector<int>& to, Ids& def) {
    to.clear();
    std::vector<int> hidden;
    for (const int l : lits) (cnf.counted(l) ? to : hidden).push_back(l);
    for (const uint64_t k : kids) {
      if (k == 0) throw Error("a node has the constant false as a child");
      if (k != 1 && ref[k] != 0) to.push_back(ref[k]);
    }
    if (!hidden.empty()) {
      to.push_back(skolem(std::move(hidden)));
      def.push_back(ops.back().id);
    }
    return !to.empty();
  }

  void circuit() {
    used.assign(r.nnodes + 2, 0);
    ref.assign(r.nnodes + 2, 0);
    for (const auto& s : steps) {
      if (s.kind != ProofLine::define) continue;
      if (s.node < 2 || s.node >= (int64_t)used.size())
        throw Error("proof line " + std::to_string(s.line) + ": no such node");
      used[(size_t)s.node] = 1;
    }
    used[r.root] = 1;
    r.scan_backward([&](uint64_t id, const bdnnf::Node& nd) {
      if (!used[id]) return;
      for (const uint64_t k : nd.kids) used[k] = 1;
      for (const auto& a : nd.arcs) used[a.child] = 1;
    });
    r.scan([&](uint64_t id, const bdnnf::Node& nd) { if (used[id]) node(id, nd); });
    if (r.root == 0 && cnf.projected) {
      root = 0;
    } else if (r.root == 0) {
      if (cnf.nvars == 0) throw Error("CPOG cannot say that a CNF without variables is UNSAT");
      // CPOG has no constant false: the negation of "1 or not 1"
      const int p = product({1});
      const int64_t pd = ops.back().id;
      const int s = sum(p, -1, {pd + 1});
      const int64_t sd = ops.back().id;
      root = product({-s});
      false_defs = {ops.back().id + 1, sd + 1, sd + 2, pd};
    } else if (r.root == 1 || ref[r.root] == 0) {
      root = product({});
    } else root = ref[r.root];
    first_derived = (int64_t)rp.db.size();
  }

  void node(const uint64_t id, const bdnnf::Node& nd) {
    std::vector<int> kids;
    auto& defs = arc_defs[id];
    if (nd.kind == bdnnf::K_AND) {
      defs.resize(1);
      if (!items(nd.units, nd.kids, kids, defs[0])) return;
      ref[id] = product(kids);
      defs[0].push_back(ops.back().id);
      return;
    }
    defs.resize(nd.arcs.size());
    struct A { size_t arc; int var; int64_t id; std::vector<int> lits; };
    std::vector<A> arcs;
    for (size_t i = 0; i < nd.arcs.size(); i++) {
      const auto& a = nd.arcs[i];
      if (a.child == 0) continue;
      if (!items(a.lits, {a.child}, kids, defs[i])) {
        if (nd.arcs.size() > 1) throw Error("node " + std::to_string(id) + ": the arcs do not exclude each other");
        return;
      }
      const int v = product(kids);
      arcs.push_back({i, v, ops.back().id, std::move(kids)});
      defs[i].push_back(ops.back().id);
    }
    if (arcs.empty()) throw Error("node " + std::to_string(id) + " has no arcs");
    // a1 + (a2 + (a3 + ...))
    int rest = arcs.back().var;
    std::vector<int64_t> sums;  // the ones over arcs i.., from the last
    for (size_t i = arcs.size() - 1; i-- > 0;) {
      const auto& a = arcs[i];
      rp.start();
      rp.set(a.var);
      rp.set(rest);
      for (size_t j = i + 1; j < arcs.size() && !rp.conflict; j++) {
        const auto& b = arcs[j];
        for (size_t x = 0; x < a.lits.size(); x++) {
          const auto y = std::find(b.lits.begin(), b.lits.end(), -a.lits[x]);
          if (y == b.lits.end()) continue;
          rp.use({a.id + 1 + (int64_t)x});
          rp.use({b.id + 1 + (y - b.lits.begin())});
          break;
        }
        if (j + 1 < arcs.size()) rp.use({sums[arcs.size() - 2 - j]});
      }
      if (!rp.conflict) throw Error("node " + std::to_string(id) + ": the arcs do not exclude each other");
      rest = sum(a.var, rest, rp.kept);
      sums.push_back(ops.back().id);
      const int64_t s = sums.back();
      defs[a.arc].push_back(s + 1);
      for (size_t j = i + 1; j < arcs.size(); j++) defs[arcs[j].arc].push_back(s + 2);
    }
    ref[id] = rest;
  }

  // Our refutation starts from "the root is false", which CPOG cannot assume. So
  // each clause that depends on it gets the root's literal: the empty clause becomes
  // the root's unit clause.
  void refutation() {
    struct From { Ids clauses; bool not_root; };
    std::unordered_map<int64_t, From> from;
    for (const auto& s : steps) {
      auto bad = [&](const std::string& m) { throw Error("proof line " + std::to_string(s.line) + ": " + m); };
      if (s.kind == ProofLine::not_root) {
        if (r.root == 0) bad("the root is the constant false");
        from[s.id] = {{}, true};
        continue;
      }
      if (s.kind == ProofLine::define) {
        const auto& d = arc_defs[(uint64_t)s.node];
        if (s.arc < 0 || s.arc >= (int64_t)d.size()) bad("no such arc");
        from[s.id] = {d[(size_t)s.arc], false};
        continue;
      }
      std::vector<int> cl;
      bool taut = false;
      for (const int l : s.lits) {
        const int64_t v = std::abs(l);
        if (v <= (int64_t)cnf.nvars) { cl.push_back(l); continue; }
        const uint64_t id = (uint64_t)(v - (int64_t)cnf.nvars + 1);
        if (id < 2 || id >= ref.size() || !used[id]) bad("no such node");
        if (ref[id] != 0) cl.push_back(l > 0 ? ref[id] : -ref[id]);
        else taut |= l > 0;
      }
      bool not_root = s.lits.empty();
      for (const int64_t h : s.hints) if (h > (int64_t)cnf.clauses.size()) not_root |= from.at(h).not_root;
      if (not_root && root != 0) cl.push_back(root);
      std::sort(cl.begin(), cl.end());
      cl.erase(std::unique(cl.begin(), cl.end()), cl.end());
      rp.start();
      for (const int l : cl) taut |= !rp.set(-l);
      if (taut) { from[s.id] = {{}, not_root}; continue; }
      for (const int64_t h : s.hints) rp.use(h > (int64_t)cnf.clauses.size() ? from.at(h).clauses : Ids{h});
      if (!rp.conflict) bad("the clause does not follow from its hints");
      const int64_t id = rp.add(std::move(cl));
      from[s.id] = {{id}, not_root};
      derived.push_back({id, rp.kept});
      if (rp.db.back() == std::vector<int>{root}) break;
    }
    // dropped hints may have left some clauses without a use
    std::vector<char> need(rp.db.size());
    need[(size_t)derived.back().id] = 1;
    for (size_t i = derived.size(); i-- > 0;)
      if (need[(size_t)derived[i].id]) for (const int64_t h : derived[i].hints) need[(size_t)h] = 1;
    derived.erase(std::remove_if(derived.begin(), derived.end(),
        [&](const Derived& d) { return !need[(size_t)d.id]; }), derived.end());
  }
};
}  // namespace

int bdnnf_to_cpog(int argc, char** argv) {
  std::string path, cnf_path, proof, out_path;
  bool bad_args = false;
  for (int i = 1; i < argc; i++) {
    const std::string a = argv[i];
    if (a == "--cnf" && i + 1 < argc && cnf_path.empty()) cnf_path = argv[++i];
    else if (a == "--proof" && i + 1 < argc && proof.empty()) proof = argv[++i];
    else if (a.size() > 1 && a[0] == '-') bad_args = true;
    else if (path.empty()) path = a;
    else if (out_path.empty()) out_path = a;
    else bad_args = true;
  }
  if (bad_args || path.empty() || cnf_path.empty() || proof.empty()) {
    std::cerr << "Usage: bdnnf to-cpog <in.bdnnf> --cnf F --proof P [out.cpog]      (\"-\" or omitted out => stdout)\n\n"
      "The circuit and its proof P (ganak --certify) as a CPOG file, for the checkers in\n"
      "https://github.com/rebryant/cpog. As SCPOG if projected, https://github.com/rebryant/scpog\n";
    return EXIT_FAILURE;
  }
  try {
    const Cnf cnf = read_cnf(cnf_path);
    bdnnf::Reader r;
    r.open(path);
    if (r.nvars != cnf.nvars) throw Error("the circuit and the CNF have different numbers of vars");
    if (!cnf.projected && r.has(r.header_kv, "projection")) throw Error("only the circuit is projected");
    if (!r.defs.empty()) throw Error("circuits with definitions are not supported");
    Exporter e(r, cnf);
    e.run(proof);
    if (!cnf.projected) e.imply_inputs();
    std::ofstream fout;
    if (!out_path.empty() && out_path != "-") {
      fout.open(out_path);
      if (!fout.good()) throw Error("cannot write " + out_path);
    }
    std::ostream& out = fout.is_open() ? fout : std::cout;
    e.write(out);
    out.flush();
    if (!out.good()) throw Error("write error");
  } catch (const Error& e) {
    std::cerr << "bdnnf to-cpog: " << e.what() << "\n";
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
