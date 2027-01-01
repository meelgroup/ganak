// SPDX-License-Identifier: MIT

// The proof of a projected count by a witness cover, for `ganak --unicert`: the functions hideBlocked and covered of cover.lib
// in github.com/chris-ai1/model-counting-proof-language. It is for a direct route that counts a whole problem in which almost
// every way to set the shown variables is part of a model: all of them, or all outside of one cube. Like the proof by tables
// it does not follow the route. It takes out the clauses that are blocked on a hidden variable, finds a few ways to set the
// hidden variables that together give a model for each way to set the shown ones, and writes down the proof of a SAT solver
// that nothing is left out. If a few fixed ways are not enough, it takes strategies: ways to set the hidden variables that
// depend on the shown ones. These need no function of cover.lib: each hidden variable is defined as a circuit, with the
// functions that Arjun's part of the certificate uses (follows, define, reduce). A route may also hand over witnesses that
// are each for a cube of the shown variables, in families: then the proof is the function cubes of cubes.lib.

#pragma once

#include <cstdint>
#include <optional>
#include <string>

#include "proof/unicert.hpp"
#include "proof/witness_record.hpp"

namespace GanakInt::cover_cert {

struct Limits {
  unsigned witnesses = 64;         // at most that many, 0: no such proofs
  unsigned strategies = 64;        // if that many witnesses are not enough: ways that depend on the shown variables, 0: none
  uint64_t bytes = 4ULL << 30;     // of the steps of a proof with strategies
  uint64_t work = 400'000'000;     // literals looked at, and 1000 for each conflict of the SAT solver
  uint64_t cube_work = 8'000'000'000;  // the same, for the witnesses of a route that are guarded by cubes: there are many
};

struct Stats {
  uint64_t dropped = 0;            // clauses that are blocked on a hidden variable
  uint64_t kept = 0;               // the other clauses
  unsigned witnesses = 0;
  unsigned strategies = 0;
  uint64_t gates = 0;              // of the circuits of the strategies
  unsigned families = 0;           // of the witnesses of a route that are guarded by cubes
  uint64_t guarded = 0;            // these witnesses
  int cube = -1;                   // literals of the rejected cube, -1: there is none
  uint64_t steps = 0;              // of the proofs of the SAT solver
  uint64_t work = 0;
  std::string why;                 // not proven
};

// Writes the proof that the problem of `cert` has the count 2^shown, or that minus one cube, and returns its Counted: for
// cert.done(), or cert.cancel() if the route does not count after all. Without a proof, nothing is written.
// temp_file: for the proof of the SAT solver
// record: the witnesses of the route itself, which are then the strategies. Without it, this looks for witnesses
std::optional<RouteCert::Address> prove(RouteCert& cert, const Limits& limits, Stats& stats, const std::string& temp_file,
                                        const WitnessRecord* record = nullptr);

}
