// SPDX-License-Identifier: MIT

// Lets CryptoMiniSat write its proof to a temporary file, and reads that back as steps with our own numbering,
// for CNFs that have no solution.

#include "sat_proof.hpp"

#include <cryptominisat5/cryptominisat.h>

#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <unordered_map>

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

void SatProof::start(CMSat::SATSolver& solver, const std::string& temp_file, const size_t num_clauses, const bool xors) {
  // "x": never an existing file, it could be the user's
  for (int i = 0; !f && (i == 0 || errno == EEXIST); i++) {
    name = temp_file + (i == 0 ? "" : std::to_string(i));
    errno = 0;
    f = std::fopen(name.c_str(), "w+bx");
  }
  if (!f) {
    std::cerr << "ERROR: --certify cannot create " << name << std::endl;
    std::exit(EXIT_FAILURE);
  }
  std::remove(name.c_str());  // now, so that a killed run leaves nothing; Windows does it at the end
  with_xors = xors;
  solver.set_find_xors(xors);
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
  std::unordered_map<int64_t, Ids> sums;  // by ID, the equations from clauses that it is the sum of
  while (next_line()) {
    std::istringstream in(line);
    auto list = [&](auto& to) {
      to.clear();
      for (typename std::decay_t<decltype(to)>::value_type x; ; to.push_back(x)) {
        if (!(in >> x)) fail("has the unexpected line " + line);
        if (x == 0) return;
      }
    };
    if (line[0] == 'c') continue;
    std::string kind;
    while (std::isalpha((in >> std::ws).peek())) { kind += (char)in.get(); }
    // each unit is also written as an XOR, which nothing uses without XORs: a clause from one fails below
    if (!with_xors && (kind == "ix" || kind[0] == 'x')) continue;
    int64_t id;
    Ids ids;
    if (kind == "xd") {
      list(ids);
      for (const int64_t i : ids) sums.erase(i);
      continue;
    }
    if (!(in >> id)) fail("has the unexpected line " + line);
    if ((in >> std::ws).peek() == 'd') continue;
    std::vector<int> cl;
    list(cl);
    list(ids);
    if (kind == "ix") {
      sums[id] = {id};
      add(id, cl, ids, Kind::equation);
      continue;
    }
    if (kind == "x" || kind == "icx") {
      Ids all;
      for (const int64_t i : ids) {
        const auto it = sums.find(i);
        if (it == sums.end()) fail("uses the unknown equation " + std::to_string(i));
        all.insert(all.end(), it->second.begin(), it->second.end());
      }
      std::sort(all.begin(), all.end());
      Ids odd;
      for (const int64_t i : all)
        if (!odd.empty() && odd.back() == i) odd.pop_back();
        else odd.push_back(i);
      if (kind == "x") {
        sums[id] = std::move(odd);
        continue;
      }
      add(id, cl, odd, Kind::sum);
    } else if (kind.empty()) add(id, cl, ids, Kind::clause);
    else fail("has the unexpected line " + line);
    if (cl.empty()) return;
  }
  fail("does not reach the empty clause");
}
