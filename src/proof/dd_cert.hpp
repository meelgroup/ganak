// SPDX-License-Identifier: MIT

// The proof of a count by decision diagrams, for `ganak --unicert`: the functions ddClause, ddTrue, ddAnd, ddCofactor,
// ddExists and ddCount of diagrams.lib in github.com/chris-ai1/model-counting-proof-language, under the header
// `library ganak`. It is for the formulas that the polarity counter counts (direct_count/polarity): hidden variables that
// clauses force one way only. Like the proof by tables it does not follow the route. It starts from one diagram for each
// clause, takes the hidden variables out one by one, each after all diagrams with it are joined, and joins what is left,
// which are diagrams over the shown variables: the functions of the polarity counter. The polarity counter only gives the
// orders: that of the variables in the diagrams, and that in which the hidden ones leave, which is against the direction
// of the forcing clauses, so that a diagram never has more than the tests with the definitions below them.
//
// The certificate has every diagram and one step for each pair of nodes, so its size is the work of this proof.

#pragma once

#include <cstdint>
#include <optional>
#include <string>

#include "proof/unicert.hpp"

namespace GanakInt::dd_cert {

struct Limits {
  // Nodes and steps that the certificate may have, which is also the work of the checker. 0: no such proofs
  uint64_t steps = 1ULL << 27;
  uint64_t work = 2'000'000'000;  // to find the orders
  // The proof with the libraries horn and layers (horn_cert.hpp): the gates get their least values, and the count goes
  // layer by layer. These libraries have no proof yet, so such a certificate proves nothing: for measurements only
  int horn = 0;
};

struct Stats {
  uint64_t steps = 0;      // nodes and steps written
  uint64_t hidden = 0;     // of them, until the last hidden variable was out
  uint64_t relations = 0;  // diagrams written
  uint64_t taken_out = 0;  // hidden variables that were in a diagram
  uint64_t largest = 0;    // nodes of the largest diagram
  uint64_t last = 0;       // nodes of the last diagram, which is counted
  uint64_t work = 0;
  uint64_t relative = 0;   // horn: covered clauses
  uint64_t exact = 0;      // horn: gates that were shown to be exact
  uint64_t exact_tests = 0;  // horn: tests with forced literals
  std::string why;         // not proven
};

// Writes the proof that the problem of `cert` has the count that the diagrams give, and returns its Counted: for
// cert.done(), or cert.cancel() if the route does not count after all. Without a proof, nothing is written
std::optional<RouteCert::Address> prove(RouteCert& cert, const Limits& limits, Stats& stats);

}
