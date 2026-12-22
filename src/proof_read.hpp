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

#include <array>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#include "bdnnf.hpp"
#include "proof_write.hpp"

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

// A step of a proof, see spec-proof.md. line: of the text form, also if it is binary
struct ProofLine {
  enum Kind { add, define, not_root, del } kind = add;
  uint64_t line = 0;
  int64_t id = 0;
  std::vector<int> lits;
  std::vector<int64_t> hints;  // del: the deleted clauses
  int64_t node = 0, arc = 0;   // define
};

class BinaryProof {
public:
  explicit BinaryProof(const std::string& _path) : path(_path), f(_path, std::ios::binary), b(*f.rdbuf()) {
    if (!f.good()) throw bdnnf::Error("cannot open " + path);
  }
  // false: not a binary proof
  bool header() {
    char m[8];
    if (b.sgetn(m, 8) != 8 || std::string(m, 8) != ProofWriter::magic) return false;
    nvars = (int64_t)varint(1ULL << 31);
    num_input = last = (int64_t)varint(1ULL << 62);
    return true;
  }
  bool next(ProofLine& p) {
    if (b.sgetc() == std::char_traits<char>::eof()) return false;
    p.line++;
    line = p.line;
    p.lits.clear();
    p.hints.clear();
    const uint64_t x = varint();
    const uint64_t rest = x >> 2;
    p.kind = std::array{ProofLine::add, ProofLine::define, ProofLine::not_root, ProofLine::del}[x & 3];
    p.id = p.kind == ProofLine::del ? last : ++last;
    if (p.kind == ProofLine::define) {
      p.node = next_node(rest);
      p.arc = (int64_t)varint(1ULL << 62);
      return true;
    }
    if (p.kind != ProofLine::add && rest != 0) bad("unknown step");
    if (p.kind == ProofLine::not_root) return true;
    if (p.kind == ProofLine::add) for (uint64_t i = 0; i < rest; i++) {
      const uint64_t l = varint();
      const int64_t v = l & 1 ? next_node(l >> 2) + nvars - 1 : (int64_t)(l >> 2);
      if (v <= 0 || v > std::numeric_limits<int>::max()) bad("literal out of range");
      p.lits.push_back(l & 2 ? (int)-v : (int)v);
    }
    const int64_t now = last + (p.kind == ProofLine::del);
    for (uint64_t n = varint(); n > 0; n--) {
      const uint64_t h = varint();
      const auto id = (int64_t)(h >> 1);
      p.hints.push_back(h & 1 ? id : now - id);
      if (p.hints.back() <= 0) bad("ID out of range");
    }
    return true;
  }

private:
  std::string path;
  std::ifstream f;
  std::streambuf& b;
  uint64_t line = 0;
  int64_t nvars = 0, num_input = 0, last = 0, node = 0;

  [[noreturn]] void bad(const std::string& m) const {
    throw bdnnf::Error(path + " line " + std::to_string(line) + ": " + m);
  }
  uint64_t varint(uint64_t max = ~0ULL) {
    uint64_t x = 0;
    for (int shift = 0; shift < 64; shift += 7) {
      const int c = b.sbumpc();
      if (c == std::char_traits<char>::eof()) bad("the file ends too early");
      x |= (uint64_t)(c & 127) << shift;
      if (c < 128) {
        if (x > max) bad("number too large");
        return x;
      }
    }
    bad("number too large");
  }
  int64_t next_node(uint64_t d) {
    node += (int64_t)(d >> 1) ^ -(int64_t)(d & 1);
    if (node < 2 || node > std::numeric_limits<int>::max()) bad("no such node");
    return node;
  }
};

template <class Fn> void read_proof(const std::string& path, Fn&& fn) {
  {
    BinaryProof in(path);
    if (in.header()) {
      ProofLine p;
      while (in.next(p)) fn(p);
      return;
    }
  }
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

inline void proof_to_text(const std::string& from, const std::string& to) {
  ProofWriter out;
  if (to == "-") out.text_to_stdout();
  else if (!out.open(to, false, 0, 0)) throw bdnnf::Error("cannot write " + to);
  read_proof(from, [&](const ProofLine& p) {
    out.set_last(p.kind == ProofLine::del ? p.id : p.id - 1);
    if (p.kind == ProofLine::del) out.del(p.hints);
    else if (p.kind == ProofLine::define) out.define(p.node, (uint64_t)p.arc);
    else if (p.kind == ProofLine::not_root) out.not_root();
    else out.add(p.lits, p.hints);
  });
  out.close();
  if (out.failed) throw bdnnf::Error("writing " + to + " failed");
}
