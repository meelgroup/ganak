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

// Reads a CNF exactly as it is in the file, all clauses in order, and refuses anything unclear. For --certify and
// `bdnnf to-scpog`, where proofs name the clauses by their place in the file.
#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#include "../bdnnf/bdnnf.hpp"
#include "../bdnnf/line_file.hpp"

struct Cnf {
  uint32_t nvars = 0;
  std::vector<std::vector<int>> clauses;
  bool projected = false;
  std::vector<char> proj;  // by var: is it counted?
  [[nodiscard]] bool counted(int l) const { return proj[(size_t)std::abs(l)] != 0; }
};

// Strict: a certificate is only worth what was read as its CNF.
inline Cnf read_cnf(const std::string& path) {
  LineFile f(path);
  if (!f.good()) throw bdnnf::Error("cannot open " + path);
  Cnf c;
  uint64_t want = 0;
  bool header = false;
  std::vector<int> cl;
  std::string line;
  auto bad = [&](const std::string& m) { throw bdnnf::Error(path + ": " + m + ": " + line); };
  while (f.next(line)) {
    std::istringstream ss(line);
    std::string tok;
    if (!(ss >> tok)) continue;
    if (tok == "c") {
      std::string p, show;
      ss >> p;
      if (p == "ind") bad("'c ind' is not supported, use 'c p show'");
      if (p != "p" || !(ss >> show) || show != "show") continue;
      if (!header) bad("'c p show' before the header");
      if (c.projected) bad("a second 'c p show'");
      c.projected = true;
      c.proj.assign((size_t)c.nvars + 1, 0);
      long v = -1;
      while (ss >> v && v != 0) {
        if (v < 0 || v > (long)c.nvars) bad("bad variable");
        c.proj[(size_t)v] = 1;
      }
      std::string rest;
      if (!ss || v != 0 || ss >> rest) bad("'c p show' has to end in 0");
      continue;
    }
    if (tok[0] == 'c') continue;
    if (tok == "p") {
      std::string kind, rest;
      if (header || !(ss >> kind >> c.nvars >> want) || kind != "cnf" || ss >> rest) bad("bad header");
      header = true;
      c.proj.assign((size_t)c.nvars + 1, 1);
      continue;
    }
    if (!header) bad("clause before the header");
    do {
      char* end = nullptr;
      const long l = std::strtol(tok.c_str(), &end, 10);
      if (*end != 0 || std::labs(l) > (long)c.nvars) bad("bad literal");
      if (l != 0) { cl.push_back((int)l); continue; }
      c.clauses.push_back(cl);
      cl.clear();
    } while (ss >> tok);
  }
  if (f.broken()) throw bdnnf::Error(path + ": damaged gzip file");
  if (!header) throw bdnnf::Error(path + ": no header");
  if (!cl.empty()) throw bdnnf::Error(path + ": last clause does not end in 0");
  if (c.clauses.size() != want) throw bdnnf::Error(path + ": wrong number of clauses in the header");
  if (std::count(c.proj.begin(), c.proj.end(), 1) == (long)c.nvars + (c.projected ? 0 : 1)) c.projected = false;
  return c;
}
