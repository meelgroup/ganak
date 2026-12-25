// SPDX-License-Identifier: MIT

// The proof for CNFs without a solution, taken over from CryptoMiniSat:
// the interface of sat_proof.cpp, used by --certify with and without --compile.

#pragma once

#include <cstdint>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

namespace CMSat { class SATSolver; }

namespace GanakInt {

// CryptoMiniSat's proof that a CNF has no solution, in a temporary file. Has to outlive the solver.
class SatProof {
public:
  SatProof() = default;
  SatProof(const SatProof&) = delete;
  SatProof& operator=(const SatProof&) = delete;
  ~SatProof();

  // Before the solver gets its first variable. num_clauses: how many it will be given. Without xors, all steps are Kind::clause
  void start(CMSat::SATSolver& solver, const std::string& temp_file, size_t num_clauses, bool xors = false);

  using Ids = std::vector<int64_t>;
  // An equation says that an odd number of its literals is true. It follows from clauses; a sum is a clause that follows
  // from the sum of the equations in its hints. Equations have their own IDs.
  enum class Kind { clause, sum, equation };
  using Add = std::function<void(int64_t id, const std::vector<int>& cl, const Ids& hints, Kind kind)>;
  // The steps up to the empty clause. The given clauses have the IDs 1.. in their order.
  void read(const Add& add);

private:
  std::string name;
  std::FILE* f = nullptr;
  bool with_xors = false;
};

}
