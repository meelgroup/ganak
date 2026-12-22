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

// Reads the binary proof of `ganak --compile --certify`, for `bdnnf dump-proof` and `bdnnf to-scpog`.
// Only converts: the checking is done by lean/.
#pragma once

#include <array>
#include <cstdint>
#include <fstream>
#include <limits>
#include <ostream>
#include <string>
#include <vector>

#include "../bdnnf/bdnnf.hpp"
#include "proof_write.hpp"

// A step of a proof, see spec-proof.md. line: of the text form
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
  // false: not a proof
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
  BinaryProof in(path);
  if (!in.header()) throw bdnnf::Error(path + " is not a proof of ganak --certify");
  ProofLine p;
  while (in.next(p)) fn(p);
}

// Returns the number of steps
inline uint64_t proof_to_text(const std::string& from, std::ostream& out) {
  uint64_t steps = 0;
  read_proof(from, [&](const ProofLine& p) {
    steps++;
    out << p.id;
    if (p.kind == ProofLine::define) out << " n " << p.node << ' ' << p.arc;
    else if (p.kind == ProofLine::not_root) out << " r";
    else {
      if (p.kind == ProofLine::del) out << " d";
      else {
        for (const int l : p.lits) out << ' ' << l;
        out << " 0";
      }
      for (const int64_t h : p.hints) out << ' ' << h;
    }
    out << " 0\n";
  });
  return steps;
}
