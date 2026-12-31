// SPDX-License-Identifier: MIT

// bdnnf to-cert: the CNF, Arjun's proof, the circuit and its proof as one certificate of the count, for the
// checkers in https://github.com/chris-ai1/model-counting-proof-language. That language knows nothing about
// circuits or proofs. A certificate calls functions of a library, "arjun" or "components", that is proven there.
//
//   Arjun's part   the count of the CNF is that of its output, times 2 for each free variable
//   search         the count of the output, from the leaves of the circuit to its root
//   back           puts them together

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <gmpxx.h>

#include "bdnnf_cli.hpp"
#include "bdnnf_cnf.hpp"
#include "../proof/proof_read.hpp"

namespace {
using bdnnf::Error;
using Lits = std::vector<int>;
using Ids = std::vector<int64_t>;
using Clauses = std::vector<Lits>;

// Data as the certificates write it
std::string text(const int64_t x) { return std::to_string(x); }
template <class T> std::string text(const std::vector<T>& xs) {
  std::string s = "[";
  for (const auto& x : xs) {
    if (s.size() > 1) s += ',';
    s += text(x);
  }
  return s + "]";
}
template <class... T> std::string record(const T&... fields) {
  std::string s;
  ((s += (s.empty() ? "[" : ",") + fields), ...);
  return s + "]";
}

// Sets of variables are numbers, with bit v for variable v
mpz_class set_of(const Lits& vars) {
  mpz_class s;
  for (const int v : vars) mpz_setbit(s.get_mpz_t(), (mp_bitcnt_t)std::abs(v));
  return s;
}
bool has(const mpz_class& s, int v) { return mpz_tstbit(s.get_mpz_t(), (mp_bitcnt_t)v) != 0; }
size_t size(const mpz_class& s) { return mpz_popcount(s.get_mpz_t()); }

// A clause, and the places of those that give it by unit propagation
struct Rup { Lits lits; Ids hints; };

// Writes the lines of a certificate. What a line makes has a number, by which later ones use it.
class Certificate {
public:
  Certificate(std::ostream& _out, const std::string& library) : out(_out) { out << "library " << library << "\n"; }

  template <class... T> int64_t call(const std::string& fn, const T... args) {
    out << next << " := " << fn;
    ((out << ' ' << args), ...);
    out << "\n";
    return next++;
  }
  int64_t literal(const std::string& type, const std::string& value) {
    out << next << " := literal " << type << ' ' << value << "\n";
    return next++;
  }
  int64_t ints(const std::string& list) { return literal("list(int)", list); }
  int64_t set(const mpz_class& s) { return literal("int", s.get_str()); }
  void forget(const Ids& xs) {
    if (xs.empty()) return;
    out << "delete";
    for (const auto x : xs) out << ' ' << x;
    out << "\n";
  }
  // The clauses of formula f, and these. In several lines, so that none gets too long.
  int64_t learn(const int64_t f, const std::vector<Rup>& steps) {
    int64_t d = call("start", f);
    std::string s;
    auto flush = [&] {
      const int64_t x = literal("list(Rup)", "[" + s + "]");
      const int64_t y = call("learn", d, x);
      forget({d, x});
      d = y;
      s.clear();
    };
    for (const auto& r : steps) {
      if (!s.empty()) s += ',';
      s += record(text(r.lits), text(r.hints));
      if (s.size() > 1000000) flush();
    }
    if (!s.empty()) flush();
    return d;
  }
  [[nodiscard]] int64_t lines() const { return next; }

private:
  std::ostream& out;
  int64_t next = 0;
};

// What a search has to count: the problem at this line of the certificate, with these clauses and shown variables
struct Problem {
  int64_t line = 0;
  Clauses clauses;
  Lits show;            // ascending
  Lits decided;         // the same, and variables that these determine: the search may decide them
  int64_t determined = -1;  // the line that says so, if there are any
};

// The proof of `arjun --certify`, see spec-certify.md in Arjun
class ArjunPart {
public:
  ArjunPart(Certificate& _c, int _nvars, const std::string& _path) : c(_c), nvars(_nvars), path(_path) {
    std::ifstream in(path);
    if (!in.good()) throw Error("cannot open " + path);
    std::string s;
    if (!std::getline(in, s) || s != "arjun 1") throw Error(path + " is not a proof of Arjun");
    for (uint64_t n = 2; std::getline(in, s); n++) {
      std::istringstream words(s);
      Line l;
      l.number = n;
      if (!s.empty() && s[0] >= 'a' && s[0] <= 'z') words >> l.kind;
      for (int64_t x = 0; words >> x;) l.nums.push_back(x);
      if (!words.eof()) throw Error(path + " line " + std::to_string(n) + ": not a number");
      if (l.kind != 0 || !l.nums.empty()) lines.push_back(std::move(l));
    }
    lines.push_back({});  // the end
  }

  // From the problem p to the one that is left. Returns the line that compares their counts.
  int64_t run(Problem& p) {
    changes(p);
    output(p);
    p.decided = p.show;
    if (kind() == 'q') {
      auto [show, d] = determined(p);
      if (!std::includes(show.begin(), show.end(), p.show.begin(), p.show.end())) bad("the search shows fewer variables");
      p.decided = show;
      p.determined = d;
    }
    if (at + 1 != lines.size()) bad("the proof should end here");
    return total;
  }

private:
  struct Line { char kind = 0; Ids nums; uint64_t number = 0; };
  Certificate& c;
  const int nvars;
  const std::string path;
  std::vector<Line> lines;
  size_t at = 0;
  int64_t total = -1;

  [[noreturn]] void bad(const std::string& m) const {
    throw Error(path + (lines[at].number ? " line " + std::to_string(lines[at].number) : ", at the end") + ": " + m);
  }
  [[nodiscard]] char kind() const { return lines[at].kind; }
  const Ids& next(const char k) {
    if (kind() != k || lines[at].number == 0) bad(std::string("'") + k + "' expected");
    return lines[at++].nums;
  }
  int literal(const int64_t l) const {
    if (l == 0 || std::abs(l) > INT32_MAX) bad("not a literal");
    return (int)l;
  }
  // LITS 0
  Lits literals(const Ids& nums, const size_t from) const {
    Lits res;
    for (size_t i = from; i < nums.size() && nums[i] != 0; i++) res.push_back(literal(nums[i]));
    return res;
  }
  // K IDS, as places. -1: no clause is needed
  static Ids places(const Ids& nums) {
    Ids res;
    for (size_t i = 1; i < nums.size(); i++) res.push_back(nums[i] - 1);
    return res;
  }
  std::vector<Rup> steps() {
    std::vector<Rup> res;
    for (; kind() == 0 && lines[at].number != 0; at++) {
      const Ids& x = lines[at].nums;
      Rup r{literals(x, 1), {}};
      for (size_t i = r.lits.size() + 2; i + 1 < x.size(); i++) r.hints.push_back(x[i] - 1);
      res.push_back(std::move(r));
    }
    return res;
  }
  void then(const int64_t reduced) {
    if (total == -1) { total = reduced; return; }
    const int64_t both = c.call("chain", total, reduced);
    c.forget({total, reduced});
    total = both;
  }

  // A 'q' group: the new projection, and the line that says that its smaller side determines the other one
  std::pair<Lits, int64_t> determined(const Problem& p) {
    const Ids& x = next('q');
    Lits show;
    for (size_t i = 1; i < x.size(); i++) show.push_back(literal(x[i]));
    std::sort(show.begin(), show.end());
    const mpz_class a = set_of(p.show), b = set_of(show), both = a & b, any = a | b;
    if (both != a && both != b) bad("the new projection is neither smaller nor larger");
    const int64_t f = c.call("formula", p.line), small = c.set(both), big = c.set(any);
    const int64_t two = c.call("twice", f, small);
    const int64_t d = c.learn(two, steps());
    const int64_t ids = c.ints(text(places(next('e'))));
    const int64_t res = c.call("determined", d, f, small, big, ids);
    c.forget({d, f, small, big, ids, two});
    return {show, res};
  }

  // Changes of the projection of p
  void changes(Problem& p) {
    while (kind() == 'q' || kind() == 'f') {
      int64_t r = 0;
      if (kind() == 'q') {
        const auto [show, d] = determined(p);
        const int64_t x = c.ints(text(show));
        r = c.call("reproject", d, p.line, x);
        c.forget({d, x});
        p.show = show;
      } else r = flips(p);
      const int64_t left = c.call("left", r);
      c.forget({p.line});
      p.line = left;
      then(r);
    }
  }

  // An 'f' group: each line has one shown variable, that can be flipped together with the others in it
  int64_t flips(Problem& p) {
    std::vector<int> group((size_t)nvars + 1, 0);
    for (int g = 1; kind() == 'f'; g++)
      for (const int v : literals(next('f'), 0)) {
        if (v < 0 || v > nvars) bad("not a variable of the CNF");
        group[(size_t)v] = g;
      }
    const int64_t f = c.call("formula", p.line);
    const int64_t d = c.learn(f, steps());
    const Ids ids = places(next('e'));
    // Arjun has one clause for each clause and group in it, first for the group that is last to appear. Here it is one for
    // each literal.
    Ids by;
    size_t used = 0;
    for (const auto& cl : p.clauses) {
      std::vector<int> here;
      for (const int l : cl) {
        const int g = group[(size_t)std::abs(l)];
        if (g != 0 && std::find(here.begin(), here.end(), g) == here.end()) here.push_back(g);
      }
      if (used + here.size() > ids.size()) bad("too few clauses");
      used += here.size();
      for (const int l : cl) {
        const int g = group[(size_t)std::abs(l)];
        if (g != 0) by.push_back(ids[used - 1 - (size_t)(std::find(here.begin(), here.end(), g) - here.begin())]);
      }
    }
    const int64_t x = c.ints(text(group)), y = c.ints(text(by));
    const int64_t r = c.call("flips", d, p.line, x, y);
    c.forget({d, f, x, y});
    p.show.erase(std::remove_if(p.show.begin(), p.show.end(), [&](int v) { return group[(size_t)v] != 0; }), p.show.end());
    return r;
  }

  // Input => output => output with definitions => input
  void output(Problem& p) {
    int64_t f = c.call("formula", p.line);
    const std::vector<Rup> learnt = steps();
    int64_t d = c.learn(f, learnt);
    const Ids ids = places(next('o'));
    Clauses out;
    for (const int64_t i : ids) {
      if (i < 0 || (size_t)i >= p.clauses.size() + learnt.size()) bad("no such clause");
      out.push_back((size_t)i < p.clauses.size() ? p.clauses[(size_t)i] : learnt[(size_t)i - p.clauses.size()].lits);
    }
    int64_t x = c.ints(text(ids));
    const int64_t y = c.ints(text(p.show));
    const int64_t q = c.call("pick", d, x, y);
    const int64_t to_output = c.call("follows", p.line, d, q, x);
    c.forget({d, f, x, y});
    int last = nvars;
    std::string defs;
    while (kind() == 'n' || kind() == 'd') {
      const bool fresh = kind() == 'n';
      const Lits l = literals(next(kind()), 0);
      if (!fresh && l.size() != 2) bad("a definition has a variable and a literal");
      if (!defs.empty()) defs += ',';
      defs += fresh ? record(text(++last), text(l)) : record(text(l[0]), text(Lits{l[1]}));
    }
    const int64_t n = c.literal("int", text(last)), z = c.literal("list(Def)", "[" + defs + "]");
    const int64_t to_definitions = c.call("define", q, n, z);
    c.forget({n, z});
    const int64_t big = c.call("big", to_definitions);
    f = c.call("formula", big);
    d = c.learn(f, steps());
    x = c.ints(text(places(next('i'))));
    const int64_t to_input = c.call("follows", big, d, p.line, x);
    const int64_t r = c.call("reduce", to_output, to_definitions, to_input);
    c.forget({p.line, to_output, to_definitions, to_input, x, d, f, big});
    then(r);
    p.line = q;
    p.clauses = std::move(out);
  }
};

// The count of a problem, from the circuit and its proof. Each lemma of a node says: if some literals are false, then the node
// is true. It becomes a component of the search, with those literals as its assumption, and the decision from the node's arcs.
class SearchPart {
public:
  SearchPart(Certificate& _c, const Problem& _p, bdnnf::Reader& r, const std::string& proof)
      : c(_c), p(_p), nvars((int)r.nvars), root(r.root), num_clauses((int64_t)_p.clauses.size()), small(set_of(p.show)), big(set_of(p.decided)) {
    nodes.resize(r.nnodes + 2);
    below.resize(r.nnodes + 2);
    lemmas.resize(r.nnodes + 2);
    r.scan([&](uint64_t id, const bdnnf::Node& nd) { nodes[id] = nd; });
    for (size_t i = 2; i < nodes.size(); i++) {
      const auto& nd = nodes[i];
      below[i] = set_of(nd.units);
      for (const auto v : nd.free) mpz_setbit(below[i].get_mpz_t(), v);
      for (const auto k : nd.kids) below[i] |= below[k];
      for (const auto& a : nd.arcs) below[i] |= set_of(a.lits) | below[a.child];
    }
    read(proof);
  }

  // Returns the line with the count
  int64_t run() {
    const int64_t f = c.call("formula", p.line);
    if (root == 0) return no_model(f);
    Key start{root, 0};
    std::vector<Key> order;
    if (root != 1) {
      if (nodes[root].kind != bdnnf::K_AND) {
        for (const auto i : lemmas[root]) if (steps.at(i).lits.empty()) start.lemma = i;
        if (start.lemma == 0) throw Error("the proof has no lemma for the root");
      }
      order = plan_all(start);
    }
    Ids hints;
    for (const auto& k : order)
      for (const auto& b : plans.at(k).branches) hints.insert(hints.end(), b.hints.begin(), b.hints.end());
    d = c.learn(f, learnt(hints));
    index = c.call("index", d);
    const int64_t s = c.set(small), o = c.set(big);
    empty = c.call("empty", d, s, o);
    const int64_t det = p.determined == -1 ? c.call("same", f, s) : p.determined;
    for (const auto& k : order) component(k);
    int64_t top = root == 1 ? empty : plans.at(start).line;
    Branch rest;
    add_free(rest, root == 1 ? mpz_class() : plans.at(start).vars, all());
    if (!rest.chosen.empty() || !rest.free.empty()) {
      const int64_t x = c.ints("[]"), y = c.literal("Branch", text_of(rest));
      top = c.call("imply", d, index, top, x, y);
    }
    return c.call("whole", top, det, p.line);
  }

private:
  struct Step {
    enum Kind { clause, lemma, define } kind = clause;
    uint64_t node = 0;
    Lits lits;  // without the node
    Ids hints;
    bool outer = false;  // a lemma that others use: it is about other variables than those of the node
  };
  // A lemma of a node. 0: the root, if it has no decision
  struct Key {
    uint64_t node = 0;
    int64_t lemma = 0;
    bool operator<(const Key& o) const { return std::pair(node, lemma) < std::pair(o.node, o.lemma); }
  };
  struct Branch {
    Lits lits, chosen, free;
    Ids hints;
    std::vector<Key> kids;
  };
  struct Plan {
    Lits outer;        // assumed to be false
    int decision = 0;  // 0: none, there is one branch
    std::vector<Branch> branches;
    mpz_class vars;
    uint64_t uses = 0;
    int64_t line = -1;
  };
  struct Arc { Lits lits; uint64_t child; };
  // What an arc has, down to the next nodes with a lemma
  struct Part { Lits lits, free; std::vector<Key> kids; };

  Certificate& c;
  const Problem& p;
  const int nvars;
  const uint64_t root;
  const int64_t num_clauses;
  const mpz_class small, big;
  std::vector<bdnnf::Node> nodes;
  std::vector<mpz_class> below;     // by node: its variables
  std::vector<Ids> lemmas;          // by node
  std::unordered_map<int64_t, Step> steps;
  int64_t refutation = 0;           // the last clause without literals
  std::map<Key, Plan> plans;
  std::unordered_map<int64_t, int64_t> place;  // of the learnt clauses, by their ID in the proof
  int64_t d = 0, index = 0, empty = 0;

  void read(const std::string& path) {
    read_proof(path, [&](const ProofLine& l) {
      if (l.kind == ProofLine::del || l.kind == ProofLine::not_root) return;
      Step s;
      if (l.kind == ProofLine::define) s.kind = Step::define;
      else {
        bool inner = false;  // only for the next steps: it is also about a child
        for (const int x : l.lits) {
          if (std::abs(x) <= nvars) { s.lits.push_back(x); continue; }
          if ((uint64_t)(std::abs(x) - nvars + 1) >= nodes.size()) throw Error(path + " line " + std::to_string(l.line) + ": no such node");
          if (x < 0) { inner = true; continue; }
          s.kind = Step::lemma;
          s.node = (uint64_t)(x - nvars + 1);
        }
        if (inner && s.kind == Step::clause) throw Error(path + " line " + std::to_string(l.line) + ": a node that is false, but none that is true");
        s.hints = l.hints;
        if (s.kind == Step::lemma) {
          s.outer = !inner && std::none_of(s.lits.begin(), s.lits.end(), [&](int x) { return has(below[s.node], std::abs(x)); });
          if (s.outer) lemmas[s.node].push_back(l.id);
        } else if (s.lits.empty()) refutation = l.id;
      }
      steps[l.id] = std::move(s);
    });
  }

  [[nodiscard]] const Step& step(const int64_t i) const {
    const auto it = steps.find(i);
    if (it == steps.end()) throw Error("the proof has no step " + std::to_string(i));
    return it->second;
  }
  [[nodiscard]] const Lits& clause(const int64_t i) const { return i <= num_clauses ? p.clauses[(size_t)i - 1] : step(i).lits; }
  [[nodiscard]] int64_t place_of(const int64_t i) const { return i <= num_clauses ? i - 1 : place.at(i); }
  [[nodiscard]] mpz_class all() const {
    mpz_class s;
    mpz_setbit(s.get_mpz_t(), (mp_bitcnt_t)nvars + 1);
    return s - 2;
  }

  // The learnt clauses behind these hints. Sets their places.
  std::vector<Rup> learnt(Ids todo) {
    std::set<int64_t> used;
    while (!todo.empty()) {
      const int64_t i = todo.back();
      todo.pop_back();
      if (i <= num_clauses || used.count(i)) continue;
      if (step(i).kind != Step::clause) throw Error("a clause of the proof depends on a node");
      used.insert(i);
      todo.insert(todo.end(), step(i).hints.begin(), step(i).hints.end());
    }
    for (const auto i : used) {
      const auto k = num_clauses + (int64_t)place.size();
      place[i] = k;
    }
    std::vector<Rup> res;
    for (const auto i : used) {
      res.push_back({step(i).lits, {}});
      for (const auto h : step(i).hints) res.back().hints.push_back(place_of(h));
    }
    return res;
  }

  int64_t no_model(const int64_t f) {
    int64_t last = refutation;
    for (int64_t i = 1; i <= num_clauses && last == 0; i++) if (clause(i).empty()) last = i;
    if (last == 0) throw Error("no proof that there is no model");
    d = c.learn(f, learnt({last}));
    const int64_t x = c.literal("int", text(place_of(last)));
    return c.call("unsat", d, x, p.line);
  }

  // The clauses, and the lemmas of other nodes, behind a step
  void sources(const int64_t i, Ids& clauses, std::unordered_map<uint64_t, int64_t>& kids) const {
    const uint64_t node = step(i).kind == Step::lemma ? step(i).node : 0;
    Ids todo = step(i).hints;
    std::unordered_set<int64_t> seen{i};
    while (!todo.empty()) {
      const int64_t j = todo.back();
      todo.pop_back();
      if (!seen.insert(j).second) continue;
      if (j <= num_clauses) { clauses.push_back(j); continue; }
      const auto it = steps.find(j);
      if (it == steps.end()) continue;  // the root is false
      const Step& s = it->second;
      if (s.kind == Step::clause) clauses.push_back(j);
      if (s.kind != Step::lemma) continue;
      if (s.outer && s.node != node) kids.try_emplace(s.node, j);
      if (!s.outer || nodes[s.node].kind == bdnnf::K_AND || s.node == node) todo.insert(todo.end(), s.hints.begin(), s.hints.end());
    }
    std::sort(clauses.begin(), clauses.end());
  }

  // True or false, without a constraint?
  [[nodiscard]] bool is_free(const bdnnf::Node& nd) const {
    return nd.arcs.size() == 2 && nd.arcs[0].child == 1 && nd.arcs[1].child == 1 && nd.arcs[0].lits.size() == 1 && nd.arcs[1].lits.size() == 1;
  }

  Part part(const Arc& a, const std::unordered_map<uint64_t, int64_t>& kids) const {
    Part res;
    res.lits = a.lits;
    std::vector<uint64_t> todo{a.child};
    while (!todo.empty()) {
      const uint64_t k = todo.back();
      todo.pop_back();
      if (k == 0) throw Error("a branch of the circuit has no model");
      if (k == 1) continue;
      const auto& nd = nodes[k];
      if (nd.kind == bdnnf::K_AND) {
        todo.insert(todo.end(), nd.kids.begin(), nd.kids.end());
        res.lits.insert(res.lits.end(), nd.units.begin(), nd.units.end());
        for (const auto v : nd.free) res.free.push_back((int)v);
      } else if (lemmas[k].empty() && is_free(nd)) {
        res.free.push_back(std::abs(nd.arcs[0].lits[0]));
      } else {
        const auto it = kids.find(k);
        if (it == kids.end() && lemmas[k].empty()) throw Error("node " + std::to_string(k) + " has no lemma");
        res.kids.push_back({k, it == kids.end() ? lemmas[k].back() : it->second});
      }
    }
    std::stable_sort(res.lits.begin(), res.lits.end(), [](int x, int y) { return std::abs(x) < std::abs(y); });
    std::sort(res.free.begin(), res.free.end());
    return res;
  }

  // The branch, if unit propagation over the clauses gives its literals and what its components assume. Only the hints that this needs.
  bool branch(const Lits& outer, const int decision, const Part& x, const Ids& clauses, Branch& res) const {
    std::unordered_set<int> known;
    for (const int l : outer) known.insert(-l);
    if (decision != 0) known.insert(decision);
    std::unordered_map<int, int64_t> why;
    Ids order, left = clauses, later;
    for (bool more = true; more; left.swap(later)) {
      more = false;
      later.clear();
      for (const int64_t i : left) {
        int unit = 0;
        bool two = false;
        for (const int l : clause(i)) {
          if (known.count(-l) || l == unit) continue;
          two |= unit != 0;
          unit = l;
        }
        if (two) later.push_back(i);
        else if (unit != 0 && known.insert(unit).second) {
          why[unit] = i;
          order.push_back(i);
          more = true;
        }
      }
    }
    // Any value will do for a hidden variable that nothing forces
    for (const int l : x.lits) (known.count(l) || has(small, std::abs(l)) ? res.lits : res.chosen).push_back(l);
    Lits todo = res.lits;
    for (const auto& k : x.kids) for (const int l : step(k.lemma).lits) todo.push_back(-l);
    if (!std::all_of(todo.begin(), todo.end(), [&](int l) { return known.count(l) != 0; })) return false;
    std::unordered_set<int64_t> used;
    while (!todo.empty()) {
      const int l = todo.back();
      todo.pop_back();
      const auto it = why.find(l);
      if (it == why.end() || !used.insert(it->second).second) continue;
      for (const int o : clause(it->second)) if (o != l) todo.push_back(-o);
    }
    for (const auto i : order) if (used.count(i)) res.hints.push_back(i);
    res.free = x.free;
    res.kids = x.kids;
    return true;
  }

  Plan plan(const Key& k) const {
    Plan res;
    std::vector<Arc> arcs;
    Ids clauses;
    std::unordered_map<uint64_t, int64_t> kids;
    if (k.lemma == 0) {
      arcs.push_back({{}, k.node});
      if (refutation == 0) throw Error("the proof does not end in the empty clause");
      sources(refutation, clauses, kids);
    } else {
      res.outer = step(k.lemma).lits;
      for (const auto& a : nodes[k.node].arcs) if (a.child != 0) arcs.push_back({{a.lits.begin(), a.lits.end()}, a.child});
      sources(k.lemma, clauses, kids);
    }
    std::vector<Part> parts;
    for (const auto& a : arcs) parts.push_back(part(a, kids));
    const std::string name = "node " + std::to_string(k.node);
    if (parts.size() == 1) {
      res.branches.resize(1);
      if (!branch(res.outer, 0, parts[0], clauses, res.branches[0])) throw Error(name + ": its branch does not follow by unit propagation");
      return res;
    }
    if (parts.size() == 2)
      for (const int l : parts[0].lits) {
        if (!has(big, std::abs(l)) || std::find(parts[1].lits.begin(), parts[1].lits.end(), -l) == parts[1].lits.end()) continue;
        res.branches.assign(2, {});
        if (branch(res.outer, l, parts[0], clauses, res.branches[0]) && branch(res.outer, -l, parts[1], clauses, res.branches[1])) {
          res.decision = l;
          return res;
        }
      }
    throw Error(name + ": no decision explains its " + std::to_string(parts.size()) + " branches");
  }

  // Plans for this lemma and all that it needs, those first
  std::vector<Key> plan_all(const Key& start) {
    std::vector<Key> order;
    std::vector<std::pair<Key, bool>> todo{{start, false}};
    while (!todo.empty()) {
      const auto [k, done] = todo.back();
      todo.pop_back();
      if (done) {
        Plan& x = plans.at(k);
        for (const auto& b : x.branches) {
          x.vars |= vars(b);
          for (const auto& kid : b.kids) plans.at(kid).uses++;
        }
        order.push_back(k);
      } else if (!plans.count(k)) {
        const Plan& x = plans[k] = plan(k);
        todo.push_back({k, true});
        for (const auto& b : x.branches) for (const auto& kid : b.kids) if (!plans.count(kid)) todo.push_back({kid, false});
      }
    }
    return order;
  }

  [[nodiscard]] mpz_class vars(const Branch& b) const {
    mpz_class s = set_of(b.lits) | set_of(b.chosen) | set_of(b.free);
    for (const auto& k : b.kids) s |= plans.at(k).vars;
    return s;
  }

  // Adds the variables that are missing, and sorts out the hidden ones: any value will do
  void add_free(Branch& b, const mpz_class& got, const mpz_class& want) const {
    Lits more;
    more.swap(b.free);
    for (int v = 1; v <= nvars; v++) if (has(want, v) && !has(got, v)) more.push_back(v);
    for (const int v : more) (has(small, v) ? b.free : b.chosen).push_back(v);
  }

  [[nodiscard]] std::string text_of(const Branch& b) const {
    Ids hints;
    for (const auto h : b.hints) hints.push_back(place_of(h));
    return record(text(b.lits), text(b.chosen), text(b.free), text(hints));
  }

  // Independent components together. made: the lines that nobody else uses
  int64_t product(std::vector<Key> kids, Ids& made) {
    if (kids.empty()) return empty;
    std::stable_sort(kids.begin(), kids.end(), [&](const Key& a, const Key& b) { return size(plans.at(a).vars) < size(plans.at(b).vars); });
    int64_t x = plans.at(kids[0]).line;
    for (size_t i = 1; i < kids.size(); i++) {
      const int64_t y = c.call("product", x, plans.at(kids[i]).line);
      if (i > 1) c.forget({x});
      x = y;
    }
    if (kids.size() > 1) made.push_back(x);
    return x;
  }

  void component(const Key& k) {
    Plan& x = plans.at(k);
    Ids dead, parts;
    std::string branches;
    for (auto& b : x.branches) {
      add_free(b, vars(b), x.vars);  // both sides need the same variables
      branches += "," + text_of(b);
      parts.push_back(product(b.kids, dead));
    }
    if (x.decision == 0) {
      const int64_t a = c.ints(text(x.outer)), b = c.literal("Branch", branches.substr(1));
      x.line = c.call("imply", d, index, parts[0], a, b);
      dead.insert(dead.end(), {a, b});
    } else {
      const int64_t s = c.literal("Split", "[" + text(x.outer) + "," + text(x.decision) + branches + "]");
      x.line = c.call("split", d, index, parts[0], parts[1], s);
      dead.push_back(s);
    }
    for (const auto& b : x.branches) for (const auto& kid : b.kids) if (--plans.at(kid).uses == 0) dead.push_back(plans.at(kid).line);
    c.forget(dead);
  }
};
}  // namespace

int bdnnf_to_cert(int argc, char** argv) {
  std::string path, cnf_path, proof, arjun, input, out_path;
  for (int i = 1; i < argc; i++) {
    const std::string a = argv[i];
    if (a == "--cnf") cnf_path = bdnnf::opt_value(argc, argv, i);
    else if (a == "--proof") proof = bdnnf::opt_value(argc, argv, i);
    else if (a == "--arjun") arjun = bdnnf::opt_value(argc, argv, i);
    else if (a == "--input") input = bdnnf::opt_value(argc, argv, i);
    else if (a.size() > 1 && a[0] == '-') bdnnf::bad_arg(a);
    else if (path.empty()) path = a;
    else if (out_path.empty()) out_path = a;
    else bdnnf::bad_arg(a);
  }
  if (path.empty()) throw bdnnf::UsageError("no circuit given");
  if (cnf_path.empty() || proof.empty()) throw bdnnf::UsageError("needs --cnf and --proof");
  const Cnf cnf(cnf_path);
  if (cnf.weighted || cnf.multiplied) throw Error("weights are not supported");
  bdnnf::Reader r;
  try {
    r.open(path);
  } catch (const Error& e) {
    throw Error(path + ": " + e.what());
  }
  if (r.nvars != cnf.nvars) throw Error("the circuit and the CNF have different numbers of vars");
  if (arjun.empty() && !r.defs.empty()) throw Error("the circuit has definitions, it needs the proof of Arjun: --arjun");
  Problem p;
  p.clauses = cnf.clauses;
  for (int v = 1; v <= (int)cnf.nvars; v++) if (cnf.counted(v)) p.show.push_back(v);
  p.decided = p.show;
  const std::string problem = record(record(text((int64_t)cnf.nvars), text(p.clauses)), text(p.show));
  if (!input.empty()) {
    bdnnf::OutFile file(input, {path, cnf_path, proof, arjun, out_path});
    file.stream() << problem << "\n";
    file.finish("the CNF as input for the checker");
  }
  bdnnf::OutFile file(out_path.empty() ? "-" : out_path, {path, cnf_path, proof, arjun});
  Certificate c(file.stream(), arjun.empty() ? "components" : "arjun");
  p.line = c.literal("Problem", problem);
  const int64_t reduced = arjun.empty() ? -1 : ArjunPart(c, (int)cnf.nvars, arjun).run(p);
  const int64_t count = SearchPart(c, p, r, proof).run();
  if (reduced != -1) c.call("back", reduced, count);
  file.finish("a certificate of the count, " + std::to_string(c.lines()) + " lines");
  return EXIT_SUCCESS;
}
