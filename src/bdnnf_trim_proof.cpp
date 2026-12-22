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

// bdnnf trim-proof: drops the steps that the empty clause does not need, and deletions.

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "bdnnf.hpp"
#include "cnf_strict.hpp"
#include "proof_read.hpp"
#include "proof_write.hpp"

namespace {
using bdnnf::Error;

struct Trimmed { uint64_t steps = 0, kept = 0; };

Trimmed trim(const std::string& from, const std::string& to, const Cnf& cnf) {
  const auto m = (int64_t)cnf.clauses.size();
  // Step s has the hints from start[s] to start[s + 1], as steps, from 0; -1: a clause of the CNF
  std::vector<int64_t> ids, hints;
  std::vector<uint64_t> start{0};
  bool ended = false;
  const auto step_of = [&](int64_t id) {
    // IDs only grow
    const auto it = std::lower_bound(ids.begin(), ids.end(), id);
    if (it == ids.end() || *it != id) throw Error("no step has the ID " + std::to_string(id));
    return it - ids.begin();
  };
  read_proof(from, [&](const ProofLine& p) {
    if (p.kind == ProofLine::del || ended) return;
    if (p.id <= (ids.empty() ? m : ids.back())) throw Error("line " + std::to_string(p.line) + ": the ID does not grow");
    if (p.kind == ProofLine::add) for (const int64_t h : p.hints) hints.push_back(h <= m ? -1 : step_of(h));
    ids.push_back(p.id);
    start.push_back(hints.size());
    ended = p.kind == ProofLine::add && p.lits.empty();
  });
  if (!ended && !ids.empty()) throw Error("the proof does not end in the empty clause");

  std::vector<char> need(ids.size(), 0);
  for (size_t s = ids.size(); s-- > 0;) {
    if (s + 1 == ids.size()) need[s] = 1;
    if (!need[s]) continue;
    for (uint64_t h = start[s]; h < start[s + 1]; h++) if (hints[h] >= 0) need[(size_t)hints[h]] = 1;
  }

  ProofWriter out;
  if (!out.open(to, true, cnf.nvars, m)) throw Error("cannot write " + to);
  std::vector<int64_t> num(ids.size());
  Trimmed t;
  t.steps = ids.size();
  size_t s = 0;
  std::vector<int64_t> hs;
  read_proof(from, [&](const ProofLine& p) {
    if (p.kind == ProofLine::del || s == ids.size()) return;
    const size_t me = s++;
    if (!need[me]) return;
    t.kept++;
    if (p.kind == ProofLine::define) num[me] = out.define(p.node, (uint64_t)p.arc);
    else if (p.kind == ProofLine::not_root) num[me] = out.not_root();
    else {
      hs.clear();
      for (size_t i = 0; i < p.hints.size(); i++) {
        const int64_t h = hints[start[me] + i];
        hs.push_back(h < 0 ? p.hints[i] : num[(size_t)h]);
      }
      num[me] = out.add(p.lits, hs);
    }
  });
  out.close();
  if (out.failed) throw Error("writing " + to + " failed");
  return t;
}
}  // namespace

int bdnnf_trim_proof(int argc, char** argv) {
  if (argc != 5 || std::string(argv[2]) != "--cnf" || argv[1] == std::string(argv[4])) {
    std::cerr << "Usage: bdnnf trim-proof <proof> --cnf F <out>\n\n"
      "Drops the steps that are not needed.\n";
    return EXIT_FAILURE;
  }
  try {
    const Trimmed t = trim(argv[1], argv[4], read_cnf(argv[3]));
    std::cout << "c steps " << t.steps << " kept " << t.kept << "\n";
  } catch (const Error& e) {
    std::cerr << "bdnnf trim-proof: " << e.what() << "\n";
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
