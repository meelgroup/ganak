// SPDX-License-Identifier: MIT

// Writes the certificate of `ganak --unicert`, in the language of github.com/chris-ai1/model-counting-proof-language. A
// certificate is a list of calls of functions of a library that is proven there; what a call returns has an address, by which
// later ones use it. Arjun writes its part itself, before the search. The search only logs its clauses and components: many of
// them are of branches that a later conflict discards. At the end, those that the count needs are written.

#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <cstdio>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#include "proof/spool.hpp"

namespace GanakInt {

class UniCert {
public:
  using Address = int64_t;

  // The file gets its name only when the certificate is complete
  explicit UniCert(const std::string& fname);
  ~UniCert();  // removes what is not complete
  UniCert(const UniCert&) = delete;
  UniCert& operator=(const UniCert&) = delete;

  // For temporary files, too
  [[nodiscard]] const std::string& temp_name() const { return temp; }
  FILE* file() { return f; }

  struct Start {
    Address next = 1;         // the first free address (0 is the input)
    Address problem = 0;      // what the search counts
    Address reduced = -1;     // compares its count with that of the input, -1: it is the input
    Address determined = -1;  // says that `shown` determines `decided`, -1: they are the same
    std::set<int> shown;
    std::set<int> decided;    // the variables that the search may decide
    int64_t num_clauses = 0;
  };
  void start(const Start& s);

  // A clause by unit propagation over the clauses with these IDs, returns its ID. 1.. are those of the problem
  int64_t learn(const std::vector<int>& cl, const std::vector<int64_t>& hints);

  // A clause that the search left out of a component, as it was blocked on a hidden variable of it (BCE)
  struct Back {
    int64_t clause = -1;  // its place in the problem, -1: none
    int lit = 0;          // the pivot, a literal of it
    uint64_t seq = 0;     // when it was blocked
    bool sat = false;     // it was true under the trail when it was recorded: it comes back from above
    uint64_t falses = 0;  // bit k: its literal k was false then
    bool fresh = true;    // the trail is still the one where it was recorded (not passed above the literals of a side)
    std::vector<std::pair<int64_t, int>> sat_partners;  // clauses with the negated pivot that were true then, with a true literal
  };
  // One side of a decision, see "Branch" in the library
  struct Side {
    std::vector<int> lits;       // the clauses in hints give them
    std::vector<int> chosen;     // of hidden variables, any value will do
    std::vector<int> free;
    std::vector<int64_t> hints;  // IDs
    std::vector<int> kids;       // components without a common variable
    // If there are pre_backs: the children, with the variables pre_free, as free ones, and then these clauses, come first
    std::vector<int> pre_free;
    std::vector<Back> pre_backs;
    void clear() { lits.clear(); chosen.clear(); free.clear(); hints.clear(); kids.clear(); pre_free.clear(); pre_backs.clear(); }
  };
  // Components are numbered from 0. assumed: the literals that have to be false
  int split(const std::vector<int>& assumed, int decision, const Side& yes, const Side& no);
  int imply(const std::vector<int>& assumed, const Side& s);

  // The component with these clauses, latest blocked first. Those that it has already stay out
  int unblock(int component, const std::vector<Back>& backs);

  // A component of the cache that the search uses where some literals that its count assumes (`old`, those of the component)
  // are not false: the same with the assumption `assumed`, by weaken (library bce). `inside` has its variables. At the end, a
  // witness for the variables outside is found with CryptoMiniSat: a model of the clauses that are not inside
  // `blocked`: the clauses that BCE blocked on its hidden variables, as pairs clause, pivot, the earliest first
  int weaken(int component, const std::vector<int>& assumed, const std::vector<int>& inside, const std::vector<int>& old,
             const std::vector<int>& blocked);
  [[nodiscard]] bool knows_problem() const { return problem_known; }
  [[nodiscard]] size_t num_problem_clauses() const { return problem.size(); }
  [[nodiscard]] int problem_nvars() const { return problem_vars; }
  int64_t hole_confl = 1000000;  // conflicts for each witness
  // How weaken() went
  uint64_t blocked_failed = 0;
  uint64_t holes_logged = 0, holes_written = 0, witnesses = 0, witnesses_reused = 0, witness_vars = 0;
  bool holes_failed = false;     // a witness was not found: the certificate is not written, count again with --unicertholes 0
  std::string holes_why;

  // Arjun's part, which it wrote to `part`: copies it to the certificate, and finds the clauses of the problem at address
  // `problem` in it, as the checker has them, for unblock(). False if it cannot (they are then not known)
  bool take_arjun_part(std::FILE* part, const std::vector<std::vector<int>>& input, int64_t problem, int nvars);

  [[nodiscard]] const std::vector<int>* clause_of(const int64_t i) const { return i >= 0 && i < (int64_t)problem.size() ? &problem[i] : nullptr; }

  // The clauses of the problem, for unblock()
  void set_formula(std::vector<std::vector<int>> cls, int nvars) {
    problem = std::move(cls);
    problem_known = true;
    problem_vars = nvars;
    for (const auto& c : problem) for (const int l : c) problem_vars = std::max(problem_vars, std::abs(l));
  }

  // The end: all variables, no assumption. Writes what this needs
  void root(const Side& s);
  void no_model();
  // To its name. Exits if something is wrong
  void finish();

private:
  [[noreturn]] void fail(const std::string& m) const;
  // An argument: an entry, that is not needed after this if `last`
  struct Entry { Address a = 0; bool last = false; };
  void add(Entry x);
  void add(Address a) { add(Entry{a}); }
  void add(const std::string& data) { lines += data; }
  template <class... T> Address call(const char* fn, const T&... args);
  void forget(const std::vector<Address>& xs);
  void flush();
  void end(Address counted);

  int log(const std::vector<int>& assumed, int decision, const Side& yes, const Side* no);
  void log(const Side& s);
  // A record of the log
  struct Component {
    int inner = -1;              // >= 0: it is this one with the clauses of backs, or weakened
    bool weakened = false;       // then assumed is its assumption, and inside and old are those of weaken()
    std::vector<int> inside, old, blocked;
    std::vector<Back> backs;
    std::vector<int> assumed;
    int decision = 0;            // 0: only one side
    Side sides[2];
  };
  void read(Spool::Record r, int i, Component& to) const;
  void need_clauses(const Side& s);
  void write_clauses();
  void write_components();

  // --- for unblock(): the clauses that the component makes true, and its variables, as the checker has them. Only those
  // that unblock() looks at: the clauses that go back, those with their negated pivots, and their variables. Numbered densely
  struct Sets {
    std::vector<uint32_t> cls, vars;  // sorted
    std::vector<int> assumed;         // all of it
    std::vector<Back> pending;        // that could not go back yet
    std::unordered_map<int64_t, Back> went;  // blocked clauses that went back in this part, by clause
  };
  bool with_sets = false;
  std::vector<std::vector<int>> problem;
  bool problem_known = false;
  int problem_vars = 0;
  // The witnesses of the weakened components that are used, by component: the variables that are true
  std::unordered_map<int, std::vector<int>> witness_of;
  bool find_witnesses(const std::vector<int>& weakened);
  std::vector<int32_t> dense_cl, dense_var;  // -1: not looked at
  std::vector<std::vector<uint32_t>> occ;    // by literal + problem_vars: the dense clauses with it
  std::vector<Sets> sets;                    // of each component, while it is used
  std::vector<uint32_t> left;                // its uses that are not written yet
  std::set<int> opt;
  std::vector<int> alias;                    // of each component: it is the same as this one, -1: none
  std::vector<uint32_t> original;            // of each dense clause, its place in the problem
  std::vector<uint64_t> mark;                // by literal + problem_vars
  uint64_t stamp = 0;
  [[nodiscard]] uint32_t original_of(uint32_t d) const { return original[d]; }
  void prepare_sets(const std::vector<std::vector<Back>>& all);
  void add_side(const Side& s, Sets& to);
  // With its sets, if `out`
  Address write_component(const Component& c, Sets* out = nullptr);
  // The components of each side as one, with their sets in got. The next line has to use them
  void products(const Component& c, Entry (&to)[2], Sets (&got)[2]);
  void pre_stage(const Side& side, Entry& kid, Sets& got);
  void stage(Side& side, Entry& kid, Sets& got);
  void take(int component, Sets& to);
  // The argument of unblock for these backs, "" if none is needed; adds their clauses to st
  std::string backs_of(const std::vector<Back>& backs, Sets& st);
  // 0: it can go back, with this argument, and is then in st; 1: it is there already; 2: it cannot. A clause of the set that
  // went back earlier as a blocked clause, blocked before b, may leave the set again: it is then in requeue, and has to go back
  // after b. Without requeue, such clauses stay
  int try_back(const Back& b, Sets& st, std::string& item, std::vector<Back>* requeue = nullptr);
  std::unordered_map<int64_t, int> requeued;  // in this list of backs: how often each went back again (a few times at most)

 public:
  // How unblock() went
  uint64_t backs_written = 0, backs_present = 0, backs_failed = 0, pre_failed = 0, unblock_lines = 0, backs_dropped = 0;
  uint64_t missing = 0;  // clauses that did not go back: the certificate is not complete
  std::vector<int64_t> missing_cls;
  std::set<int64_t> failed_cls;  // that could not go back somewhere
  uint64_t unknown = 0;  // blocked clauses that are not in the problem
  // Then count again without BCE
  [[nodiscard]] bool without_bce() const { return missing > 0 || unknown > 0; }
 private:
  Entry use(int component);
  void add_side(std::string& to, const Side& s) const;

  const std::string name;
  const std::string temp;
  FILE* f = nullptr;
  std::string lines;             // not written yet
  Address next = 1;
  Start from;
  Address det = 0, index = 0, empty = 0;
  Address learnt = 0;            // all clauses so far
  bool complete = false;

  Spool clauses;
  Spool components;
  int64_t empty_clause = 0;      // its ID

  // At the end
  std::vector<int64_t> place;    // of each clause of the log in the certificate, -1: not needed
  std::vector<uint32_t> uses;    // of each component
  std::vector<Address> address;  // of each component
};

}
