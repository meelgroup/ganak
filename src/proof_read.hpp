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

#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#include "bdnnf.hpp"

// The numbers and one-letter words of a text file, line by line
class LineReader {
public:
  uint64_t line = 0;
  explicit LineReader(const std::string& _path) : path(_path), f(_path) {
    if (!f.good()) throw bdnnf::Error("cannot open " + path);
  }
  // to the next line with something on it
  bool next() {
    while (std::getline(f, s)) {
      line++;
      at = s.c_str();
      if (more()) return true;
    }
    return false;
  }
  [[noreturn]] void bad(const std::string& m) const {
    throw bdnnf::Error(path + " line " + std::to_string(line) + ": " + m);
  }
  bool more() {
    while (space(*at)) at++;
    return *at != 0;
  }
  void end() {
    if (more()) bad("text after the end");
  }
  // 0 if there is a number next
  char letter() {
    if (!more() || *at < 'a' || *at > 'z') return 0;
    if (at[1] != 0 && !space(at[1])) bad("unknown word");
    return *at++;
  }
  int64_t num() {
    if (!more()) bad("the line ends too early");
    char* to = nullptr;
    errno = 0;
    const long long x = std::strtoll(at, &to, 10);
    if (to == at || errno != 0 || (*to != 0 && !space(*to))) bad("not a number");
    at = to;
    return x;
  }
  int lit() {
    const int64_t x = num();
    if (x > std::numeric_limits<int>::max() || x < -std::numeric_limits<int>::max()) bad("literal too large");
    return (int)x;
  }
  void lits(std::vector<int>& to) {
    to.clear();
    for (int x; (x = lit()) != 0;) to.push_back(x);
  }
  void ids(std::vector<int64_t>& to) {
    to.clear();
    for (int64_t x; (x = num()) != 0;) {
      if (x < 0) bad("negative ID");
      to.push_back(x);
    }
  }

private:
  std::string path, s;
  std::ifstream f;
  const char* at = nullptr;
  static bool space(char c) { return c == ' ' || c == '\t' || c == '\r'; }
};

// A line of a --lrat or --certify proof, see lean/Certify/Parse.lean
struct ProofLine {
  enum Kind { add, define, not_root, del } kind = add;
  uint64_t line = 0;
  int64_t id = 0;
  std::vector<int> lits;
  std::vector<int64_t> hints;  // del: the deleted clauses
  int64_t node = 0, arc = 0;   // define
};

template <class Fn> void read_proof(const std::string& path, Fn&& fn) {
  LineReader in(path);
  ProofLine p;
  while (in.next()) {
    p.line = in.line;
    p.id = in.num();
    p.lits.clear();
    p.hints.clear();
    const char c = in.letter();
    if (c == 'd') {
      p.kind = ProofLine::del;
      in.ids(p.hints);
    } else if (c == 'n') {
      p.kind = ProofLine::define;
      p.node = in.num();
      p.arc = in.num();
      if (in.num() != 0) in.bad("no 0 at the end");
    } else if (c == 'r') {
      p.kind = ProofLine::not_root;
      if (in.num() != 0) in.bad("no 0 at the end");
    } else if (c == 0) {
      p.kind = ProofLine::add;
      in.lits(p.lits);
      in.ids(p.hints);
    } else in.bad(std::string("unknown step '") + c + "'");
    in.end();
    fn(p);
  }
}
