// SPDX-License-Identifier: MIT

// The proof of a count by tables, for `ganak --unicert`: the functions leaf, join, sumOut, anyOut and close of tables.lib in
// github.com/chris-ai1/model-counting-proof-language. It is for a direct route that counts a whole problem, and does not
// follow the route: it takes the variables out of the clauses of the problem one by one, in an order of its own, and the
// checker computes the numbers. So it is there for any route, but only if that order keeps the tables small.

#pragma once

#include <cstdint>
#include <optional>
#include <string>

#include "proof/unicert.hpp"

namespace GanakInt::table_cert {

// What the checker has to compute: its time and memory grow with the numbers in the tables, 2^width for one table. It
// takes about a second for 4 million numbers, so minutes at these limits
struct Limits {
  unsigned width = 22;             // variables of one table, at most max_width
  uint64_t cells = 1ULL << 30;     // numbers of all tables together
  uint64_t work = 2'000'000'000;   // steps to find the order
};
inline constexpr unsigned max_width = 40;

struct Stats {
  unsigned width = 0;
  uint64_t cells = 0, tables = 0, work = 0;
  std::string why;                 // not proven
};

// Writes the proof that the problem of `cert` has the count that the tables give, and returns its Counted: for
// cert.done(), or cert.cancel() if the route does not count after all. Without a proof, nothing is written
std::optional<RouteCert::Address> prove(RouteCert& cert, const Limits& limits, Stats& stats);

}
