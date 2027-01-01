// SPDX-License-Identifier: MIT

// Writes the certificate of `ganak --unicert`, in the language of github.com/chris-ai1/model-counting-proof-language. A
// certificate is a list of calls of functions of a library that is proven there; what a call returns has an address, by which
// later ones use it. Arjun writes its part itself, before the search. The search only logs its clauses and components: many of
// them are of branches that a later conflict discards. At the end, those that the count needs are written.

#pragma once

#include <cstdint>
#include <cstdio>
#include <functional>
#include <memory>
#include <optional>
#include <set>
#include <string>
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
  [[nodiscard]] Address search_problem() const { return from.problem; }

  // A clause by unit propagation over the clauses with these IDs, returns its ID. 1.. are those of the problem
  int64_t learn(const std::vector<int>& cl, const std::vector<int64_t>& hints);

  // One side of a decision, see "Branch" in the library
  struct Side {
    std::vector<int> lits;       // the clauses in hints give them
    std::vector<int> chosen;     // of hidden variables, any value will do
    std::vector<int> free;
    std::vector<int64_t> hints;  // IDs
    std::vector<int> kids;       // components without a common variable
    void clear() { lits.clear(); chosen.clear(); free.clear(); hints.clear(); kids.clear(); }
  };
  // Components are numbered from 0. assumed: the literals that have to be false
  int split(const std::vector<int>& assumed, int decision, const Side& yes, const Side& no);
  int imply(const std::vector<int>& assumed, const Side& s);

  // The end: all variables, no assumption. Writes what this needs
  void root(const Side& s);
  void no_model();
  // To its name. Exits if something is wrong
  void finish();

  // --- For a direct route, which counts instead of the search: see RouteCert.
  // An argument of a call: an entry, or data that is written in the call, such as "[1,2]", "true" or number(5)
  struct Arg {
    Arg(const Address a) : entry(a) {}
    Arg(std::string _data) : data(std::move(_data)) {}
    Arg(const char* _data) : data(_data) {}
    Address entry = -1;
    std::string data;
  };
  [[nodiscard]] static std::string number(const int64_t n) { return "=" + std::to_string(n); }
  // A call of a function of the library
  Address apply(const char* fn, const std::vector<Arg>& args);
  // Data for calls: it is no entry of the certificate, each call that gets it has it written inside. What this returns
  // is only for apply() and forget(). type: as the library names it, and the parameter has to have this type
  Address literal(const char* type, const std::string& value);
  // Data as an entry of the certificate, for what many calls use
  Address entry(const char* type, const std::string& value);
  // The input as an entry, for a route that counts it after Arjun's part, which has deleted entry 0 by then
  Address problem(uint32_t nvars, const std::vector<std::vector<int>>& cls, const std::set<int>& shown);
  // Entries and data that are not used again
  void forget(const std::vector<Address>& xs);
  // The end. counted: a Counted of the problem of start(), or of the input if there was no start(), or if of_input
  void end(Address counted, bool of_input = false);
  // A place in the certificate, and back to it: the lines since then are gone
  struct Mark { long at = 0; Address next = 0; std::string library; };
  Mark mark();
  void rewind(const Mark& m);
  // The library that the certificate is for, in its first line. "arjun" until a route needs functions of another one, which
  // has to import arjun. At most max_library characters
  void library(const std::string& lib);
  static constexpr size_t max_library = 24;
  // A set of variables, as the functions of the library take it: as an entry, and as data for one call
  Address set(const std::set<int>& vars);
  [[nodiscard]] static std::string set_data(const std::set<int>& vars);
  // After start(): the clauses of the problem that the search counts (an Implied), and that its shown variables determine
  // those that it may decide (a Determined)
  [[nodiscard]] bool started() const { return has_start; }
  [[nodiscard]] const Start& started_from() const { return from; }
  // The clauses of the problem of start(), literal by literal as the certificate has them, if Arjun wrote it: what Arjun
  // returns has the same clauses, but it may have taken one that was there before, with its literals in another order.
  // So this reads Arjun's part of the certificate again. input: the clauses of the input. Nothing if the problem is made
  // in a way that this does not know
  [[nodiscard]] std::optional<std::vector<std::vector<int>>> search_clauses(const std::vector<std::vector<int>>& input);
  [[nodiscard]] Address implied() const { return learnt; }
  [[nodiscard]] Address determined() const { return det; }

private:
  [[noreturn]] void fail(const std::string& m) const;
  // An argument: an entry, that is not needed after this if `last`
  struct Entry { Address a = 0; bool last = false; };
  void add(Entry x);
  void add(Address a) { add(Entry{a}); }
  void add(const std::string& data) { lines += data; }
  template <class... T> Address call(const char* fn, const T&... args);
  void flush();
  void header();

  int log(const std::vector<int>& assumed, int decision, const Side& yes, const Side* no);
  void log(const Side& s);
  // A record of the log
  struct Component {
    std::vector<int> assumed;
    int decision = 0;            // 0: only one side
    Side sides[2];
  };
  void read(Spool::Record r, int i, Component& to) const;
  void need_clauses(const Side& s);
  void write_clauses();
  void write_components();
  Address write_component(const Component& c);
  Entry use(int component);
  // The components of each side as one. The next line has to use them
  void products(const Component& c, Entry (&to)[2]);
  void add_side(std::string& to, const Side& s) const;

  const std::string name;
  const std::string temp;
  const bool gz;                 // the name ends in .gz: compressed at the end, as a route may take lines back
  FILE* f = nullptr;
  std::string lines;             // not written yet
  std::vector<std::string> data; // of literal(): what it returned is -2 - its place here
  std::vector<size_t> unused;    // places in data
  Address next = 1;
  Start from;
  bool has_start = false;
  std::string lib = "arjun";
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

// What a direct route gets of --unicert. A route that can prove its count writes the lines of the proof:
//
//   const auto p = cert.begin();           // the problem that the route counts, a Problem of the library
//   const auto c = cert.out.apply(...);    // ... its steps, up to a Counted of p
//   cert.done(c);                          // or cert.cancel(), which takes the lines back
//
// A route that cannot does nothing. Then the caller reports its count as uncertified, or, if `strict`, the route has to
// decline before it counts, so that the search counts and writes the certificate.
// The problem that the route counts, as the certificate has it: clause i is clause i there. Before Arjun the input, after
// Arjun what the search would count, which is over the variables of the input and is not the CNF that Ganak holds.
// decided: the variables that the search may decide, which the shown ones determine
struct RouteFormula {
  uint32_t nvars = 0;
  std::shared_ptr<const std::vector<std::vector<int>>> clauses;  // null: not known
  std::set<int> shown, decided;
};

class RouteCert {
public:
  using Address = UniCert::Address;
  using Formula = RouteFormula;
  // problem: the address of the problem that the route counts
  // formula: is only called if a route asks for it, and then once
  // of_input: after Arjun, but the problem is the input, which a route counts that kept it
  RouteCert(UniCert& _out, const bool _strict, std::function<Address()> _problem, std::function<Formula()> _formula = {},
            const bool _of_input = false)
    : out(_out), strict(_strict), of_input(_of_input), problem(std::move(_problem)), make_formula(std::move(_formula)) {}

  // The certificate has what UniCert::implied() and determined() give for the problem
  [[nodiscard]] bool after_start() const { return !of_input && out.started(); }

  const Formula& formula() {
    if (!made && make_formula) known = make_formula();
    made = true;
    return known;
  }

  Address begin() {
    from = out.mark();
    return problem();
  }
  void done(const Address counted) {
    out.end(counted, of_input);
    proven = true;
  }
  void cancel() { out.rewind(from); }
  // The certificate is that of a route
  [[nodiscard]] bool certified() const { return proven; }

  UniCert& out;
  const bool strict;
  const bool of_input;

private:
  const std::function<Address()> problem;
  const std::function<Formula()> make_formula;
  Formula known;
  bool made = false;
  UniCert::Mark from;
  bool proven = false;
};

}
