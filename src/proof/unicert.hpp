// SPDX-License-Identifier: MIT

// Writes the certificate of `ganak --unicert`, in the language of github.com/chris-ai1/model-counting-proof-language. A
// certificate is a list of calls of functions of a library that is proven there; what a call returns has an address, by which
// later ones use it. Arjun writes its part itself, before the search. The search only logs its clauses and components: many of
// them are of branches that a later conflict discards. At the end, those that the count needs are written.
//
// With weights, the certificate is for the library "warjun", and the lines of the search are those of "weights": wimply, wsplit
// and wproduct in place of imply, split and product. That library does not reduce the numbers it computes, so the number of a
// component is computed here, too, and written in lowest terms where that differs (wsame). After Arjun, the search counts
// Arjun's output with the weights of the input (wover), with all variables that it may decide shown; wreproject and wmove then
// take this count back to the input.
//
// With a factor in the input ('c MUST MULTIPLY BY'), the library is "scaled". The checker reads the input as [problem, factor]:
// the certificate takes the problem out of it first (unscaled), and its last line multiplies the count by the factor of the input
// (scaled).

#pragma once

#include <array>
#include <cstdint>
#include <cstdio>
#include <gmpxx.h>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#include "proof/spool.hpp"

namespace GanakInt {

class UniCert {
public:
  using Address = int64_t;

  // The number (re + im i) / den, with den > 0
  struct Num {
    mpz_class re = 1, im = 0, den = 1;
  };
  // Of each variable v, at v - 1: the weight of v and that of -v, as the checker reads them from the CNF
  using Weights = std::vector<std::array<Num, 2>>;

  // The file gets its name only when the certificate is complete
  explicit UniCert(const std::string& fname);
  ~UniCert();  // removes what is not complete
  UniCert(const UniCert&) = delete;
  UniCert& operator=(const UniCert&) = delete;

  // For temporary files, too
  [[nodiscard]] const std::string& temp_name() const { return temp; }
  FILE* file() { return f; }

  // The first lines. With weights, the count is a weighted one. With a factor, too: the input has a line 'c MUST MULTIPLY BY',
  // and this is what Ganak read from it
  void begin(std::unique_ptr<Weights> w = nullptr, std::unique_ptr<Num> factor = nullptr);
  [[nodiscard]] bool weighted() const { return weights != nullptr; }
  // The weighted problem of the input: the input, or what unscaled takes out of it. And the first free address after begin()
  [[nodiscard]] Address problem() const { return input; }
  [[nodiscard]] Address first_free() const { return next; }

  struct Start {
    Address next = 1;         // the first free address (0 is the input)
    Address problem = 0;      // what the search counts
    Address reduced = -1;     // compares its count with that of the input, -1: it is the input
    Address determined = -1;  // says that `shown` determines `decided`, -1: they are the same
    std::set<int> shown;
    std::set<int> decided;    // the variables that the search may decide
    int64_t num_clauses = 0;
    Address kept = -1;        // with weights and Arjun: the clauses of `problem`, as an Implied of the input
  };
  void start(const Start& s);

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
  // With weights, after root(): the count that the certificate proves, with the factor
  [[nodiscard]] Num count() const;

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
  // The components of each side as one. The next line has to use them. x: their numbers, with weights
  void products(const Component& c, Entry (&to)[2], Num (&x)[2]);
  // With weights: the number of a side whose components have the number x
  void times_side(Num& x, const Side& s) const;
  [[nodiscard]] const Num& weight(int lit) const;
  void add_side(std::string& to, const Side& s) const;

  const std::string name;
  const std::string temp;
  FILE* f = nullptr;
  std::string lines;             // not written yet
  Address next = 1;
  Start from;
  Address det = 0, index = 0, empty = 0;
  Address search = 0;            // with weights: the problem that the search counts
  std::unique_ptr<Weights> weights;
  std::unique_ptr<Num> factor;   // of the input, if it has one
  Address input = 0;
  std::unordered_map<int, Num> value;  // with weights: of each component that is written and still used
  Num last_value;                      // of the one that write_component() wrote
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
