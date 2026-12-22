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

#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

#include "bdnnf.hpp"
#include "line_file.hpp"

struct Cnf {
  uint32_t nvars = 0;
  std::vector<std::vector<int>> clauses;
};

// Strict: a certificate is only worth what was read as its CNF.
inline Cnf read_cnf(const std::string& path) {
  LineFile f(path);
  if (!f.good()) throw bdnnf::Error("cannot open " + path);
  Cnf c;
  uint64_t want = 0;
  bool header = false, has_show = false;
  std::vector<char> shown;
  std::vector<int> cl;
  std::string line;
  auto bad = [&](const std::string& m) { throw bdnnf::Error(path + ": " + m + ": " + line); };
  while (f.next(line)) {
    std::istringstream ss(line);
    std::string tok;
    if (!(ss >> tok)) continue;
    if (tok == "c") {
      std::string p, show;
      if (!(ss >> p >> show) || p != "p" || show != "show") continue;
      if (!header) bad("'c p show' before the header");
      has_show = true;
      long v;
      while (ss >> v && v != 0) {
        if (v < 0 || v > (long)c.nvars) bad("bad variable");
        shown[(size_t)v] = 1;
      }
      continue;
    }
    if (tok[0] == 'c') continue;
    if (tok == "p") {
      std::string kind, rest;
      if (header || !(ss >> kind >> c.nvars >> want) || kind != "cnf" || ss >> rest) bad("bad header");
      header = true;
      shown.assign((size_t)c.nvars + 1, 0);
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
  if (has_show && std::count(shown.begin(), shown.end(), 1) != (long)c.nvars)
    throw bdnnf::Error(path + ": projected CNFs are not supported yet");
  return c;
}
