/******************************************
Copyright (C) 2023 Authors of GANAK, see AUTHORS file

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
***********************************************/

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

  // Before the solver gets its first variable. num_clauses: how many it will be given
  void start(CMSat::SATSolver& solver, const std::string& temp_file, size_t num_clauses);

  using Ids = std::vector<int64_t>;
  using Add = std::function<void(int64_t id, const std::vector<int>& cl, const Ids& hints)>;
  // The steps up to the empty clause. The given clauses have the IDs 1.. in their order.
  void read(const Add& add);

private:
  std::string name;
  std::FILE* f = nullptr;
};

}
