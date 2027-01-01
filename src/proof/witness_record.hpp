// SPDX-License-Identifier: MIT

// What a direct route that proves a projected count by witnesses hands to --unicert: for each witness, each hidden variable
// as a circuit over the shown ones, or witnesses that are guarded by cubes. The route has convinced itself that for each way to set the shown variables one of the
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
  // Or witnesses that do not depend on the shown variables, each for a cube: where all literals of `cube` are true, the base
  // of its family and `lits` make all clauses true. No circuit then. The cubes leave no way to set the shown variables out
  struct Guarded {
    unsigned family;
    std::vector<int> cube;                              // literals of shown variables
    std::vector<int> lits;                              // literals of hidden variables that the base does not set
  };
  std::vector<std::vector<int>> bases;                  // of each family: literals of hidden variables, true in all its witnesses
  std::vector<Guarded> guarded;

  [[nodiscard]] bool empty() const { return values.empty() && guarded.empty(); }
  void clear() { inputs.clear(); gates.clear(); values.clear(); bases.clear(); guarded.clear(); }
};

}
