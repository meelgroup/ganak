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

// Lets CryptoMiniSat write its proof to a temporary file, and reads that back as steps with our own numbering,
// for CNFs that have no solution.

#include "sat_proof.hpp"

#include <cryptominisat5/cryptominisat.h>

#include <cstdlib>
#include <iostream>
#include <sstream>

using namespace GanakInt;

namespace {
[[noreturn]] void fail(const std::string& m) {
  std::cerr << "ERROR: CryptoMiniSat's proof " << m << std::endl;
  std::abort();
}
}

SatProof::~SatProof() {
  if (!f) return;
  std::fclose(f);
  std::remove(name.c_str());
}

void SatProof::start(CMSat::SATSolver& solver, const std::string& temp_file, const size_t num_clauses) {
  name = temp_file;
  f = std::fopen(name.c_str(), "w+b");
  if (!f) {
    std::cerr << "ERROR: --certify cannot create " << name << std::endl;
    std::exit(EXIT_FAILURE);
  }
  std::remove(name.c_str());  // now, so that a killed run leaves nothing; Windows does it at the end
  solver.set_find_xors(false);  // else the proof has XOR steps
  solver.set_xlrup(f);
  solver.reserve_input_clause_ids((uint32_t)num_clauses);
}

void SatProof::read(const Add& add) {
  std::rewind(f);
  std::string line;
  auto next_line = [&]() {
    line.clear();
    char buf[4096];
    while (std::fgets(buf, sizeof(buf), f)) {
      line += buf;
      if (line.back() == '\n') return true;
    }
    return !line.empty();
  };
  while (next_line()) {
    std::istringstream in(line);
    auto list = [&](auto& to) {
      to.clear();
      for (typename std::decay_t<decltype(to)>::value_type x; ; to.push_back(x)) {
        if (!(in >> x)) fail("has the unexpected line " + line);
        if (x == 0) return;
      }
    };
    // each unit is also written as an XOR, which nothing uses: a clause from an XOR starts with "i" and fails below
    if (line[0] == 'c' || line.compare(0, 4, "i x ") == 0 || line.compare(0, 2, "x ") == 0) continue;
    int64_t id;
    Ids ids;
    if (!(in >> id)) fail("has the unexpected line " + line);
    if ((in >> std::ws).peek() == 'd') continue;
    std::vector<int> cl;
    list(cl);
    list(ids);
    add(id, cl, ids);
    if (cl.empty()) return;
  }
  fail("does not reach the empty clause");
}
