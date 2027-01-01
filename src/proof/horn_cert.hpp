// SPDX-License-Identifier: MIT

// The proof of a count of the polarity counter (direct_count/polarity) for `ganak --unicert`, with the libraries horn.lib
// and layers.lib of github.com/chris-ai1/model-counting-proof-language. Each hidden variable is a gate that clauses force
// one way. The certificate has
//   - the function of each gate that is needed, over the shown variables, as a node of one list of decision diagrams
//     (hornForce); a gate that nothing reads gets none (hornLoose),
//   - one list of facts about 'and' and 'or' of two nodes, which all steps share (hornFacts),
//   - the other clauses in parts, one for what unit propagation does, one for each group of gates and one for each set of
//     variables of clauses without gates (hornClause, hornTrue, hornUpper),
//   - the count of all parts together, layer by layer through the shown variables (sweepStart, sweepStep, sweepEnd,
//     sweepCount): two numbers for each state, and no diagram of the whole.

#pragma once

#include <vector>

#include "direct_count/polarity/count.hpp"
#include "proof/dd_cert.hpp"
#include "proof/unicert.hpp"

namespace GanakInt::horn_cert {

struct Failure { const char* why; };

struct Input {
  RouteCert& cert;
  const dd_cert::Limits& limits;
  dd_cert::Stats& stats;
  const polarity::Order& order;
  const std::vector<uint32_t>& level;  // of each variable in the diagrams, 0 is the top
  const std::vector<int>& var_at;
  const std::vector<char>& skip;       // clauses that are left out: tautologies
  const std::vector<char>& visible;
  const std::vector<char>& used;       // variables that are in a clause
};

// Writes the proof and returns its Counted. Throws Failure if there is none; `begun` says whether something was written
RouteCert::Address write(const Input& in, bool& begun);

}
