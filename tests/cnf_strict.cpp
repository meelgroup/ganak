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

// Unit test of cnf_strict.hpp:
// what read_cnf() makes of `c p show` lines, right and wrong ones.

#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "bdnnf/bdnnf.hpp"
#include "bdnnf/cnf_strict.hpp"

namespace {
int failures = 0;

void expect(const std::string& what, const std::string& out, const std::string& want) {
  if (out.find(want) != std::string::npos) return;
  std::cerr << "FAILED: " << what << ": no '" << want << "' in:\n" << out << "\n";
  failures++;
}

// what read_cnf() says about the text: the shown variables, or its error
std::string shown(const std::string& path) {
  try {
    const Cnf c = read_cnf(path);
    std::string r = c.projected ? "shows" : "all";
    if (c.projected) for (uint32_t v = 1; v <= c.nvars; v++) if (c.counted((int)v)) r += " " + std::to_string(v);
    return r;
  } catch (const bdnnf::Error& e) { return e.what(); }
}
const std::vector<std::pair<const char*, const char*>> show_lines = {
  {"p cnf 3 0\n", "all"},
  {"p cnf 3 0\nc p show 3 1 0\n", "shows 1 3"},
  {"p cnf 3 0\nc p show 1 2 3 0\n", "all"},
  {"p cnf 3 0\nc p show 0\n", "shows"},
  {"p cnf 3 0\nc p optshow 1 2 0\nc p weight 1 0.5 0\nc a comment\n", "all"},
  {"p cnf 3 0\nc p show 1\n", "has to end in 0"},
  {"p cnf 3 0\nc p show 1 0 2 0\n", "has to end in 0"},
  {"p cnf 3 0\nc p show 1 x 0\n", "has to end in 0"},
  {"p cnf 3 0\nc p show 4 0\n", "bad variable"},
  {"p cnf 3 0\nc p show -1 0\n", "bad variable"},
  {"p cnf 3 0\nc p show 1 0\nc p show 1 0\n", "a second 'c p show'"},
  {"c p show 1 0\np cnf 3 0\n", "before the header"},
  {"p cnf 3 0\nc ind 1 0\n", "'c ind' is not supported"},
};
}  // namespace

int main() {
  const std::string cnf = "cnf_strict.cnf";
  for (const auto& [text, want] : show_lines) {
    std::ofstream(cnf) << text;
    const auto out = shown(cnf);
    if (std::string(want).rfind("all", 0) == 0 || std::string(want).rfind("shows", 0) == 0) {
      if (out != want) { std::cerr << "FAILED: " << text << out << "\n"; failures++; }
    } else expect(text, out, want);
  }
  std::remove(cnf.c_str());
  if (failures) return 1;
  std::cout << show_lines.size() << " cases OK\n";
  return 0;
}
