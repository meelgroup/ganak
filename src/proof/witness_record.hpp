// SPDX-License-Identifier: MIT

// What a direct route that proves a projected count by witnesses hands to --unicert: for each witness, each hidden variable
// as a circuit over the shown ones. The route has convinced itself that for each way to set the shown variables one of the
// witnesses gives a model. The certificate proves that again from this (cover_cert.hpp), so nothing here is trusted.

#pragma once

#include <utility>
#include <vector>

namespace GanakInt {

struct WitnessRecord {
  // Literals of the circuit: 1 is true, a variable from 2 on is an input or a gate
  std::vector<int> inputs;                              // by variable of the circuit: the literal of the problem that it is, 0: none
  std::vector<std::pair<int, std::vector<int>>> gates;  // a variable, and the literals that it is the AND of. Inputs come before
  std::vector<std::vector<int>> values;                 // of each witness, by variable of the problem: its literal of the circuit, 0: none
  void clear() { inputs.clear(); gates.clear(); values.clear(); }
};

}
