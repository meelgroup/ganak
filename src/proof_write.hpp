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

#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "bdnnf.hpp"

// Proofs of --lrat, --certify and bdnnf certify, as text or in the binary form of
// spec-proof.md. The IDs of the steps follow those of the CNF's clauses, without gaps.
class ProofWriter {
public:
  static constexpr char magic[9] = "GNKPROOF";
  bool failed = false;

  ProofWriter() = default;
  ProofWriter(const ProofWriter&) = delete;
  ProofWriter& operator=(const ProofWriter&) = delete;
  ~ProofWriter() { close(); }

  bool open(const std::string& path, bool _binary, uint32_t _nvars, int64_t _num_input) {
    f = std::fopen(path.c_str(), "wb");
    binary = _binary;
    nvars = _nvars;
    num_input = last = _num_input;
    if (f && binary) {
      buf.assign(magic, magic + 8);
      put(nvars);
      put((uint64_t)num_input);
      flush();
    }
    return f != nullptr;
  }
  void text_to_stdout() { f = stdout; }
  [[nodiscard]] bool is_open() const { return f != nullptr; }
  void set_last(int64_t id) { last = id; }  // text only
  void close() {
    if (!f) return;
    failed |= std::ferror(f) != 0;
    failed |= (f == stdout ? std::fflush(f) : std::fclose(f)) != 0;
    f = nullptr;
  }

  // Node i, from 2, is the var nvars + i - 1
  int64_t add(const std::vector<int>& cl, const std::vector<int64_t>& hints) {
    last++;
    if (!binary) {
      std::fprintf(f, "%" PRId64, last);
      for (int l : cl) std::fprintf(f, " %d", l);
      std::fputs(" 0", f);
      put_text(hints);
      return last;
    }
    put((uint64_t)cl.size() << 2);
    for (int l : cl) {
      const uint64_t neg = l < 0 ? 2 : 0;
      const int64_t v = std::abs((int64_t)l);
      if (v <= (int64_t)nvars) put((uint64_t)v << 2 | neg);
      else put(node_diff(v - (int64_t)nvars + 1) << 2 | neg | 1);
    }
    put_ids(hints, last);
    flush();
    return last;
  }
  // "the node, or not its arc"
  int64_t define(int64_t nd, uint64_t arc) {
    last++;
    if (!binary) std::fprintf(f, "%" PRId64 " n %" PRId64 " %" PRIu64 " 0\n", last, nd, arc);
    else {
      put(node_diff(nd) << 2 | 1);
      put(arc);
      flush();
    }
    return last;
  }
  int64_t not_root() {
    last++;
    if (!binary) std::fprintf(f, "%" PRId64 " r 0\n", last);
    else {
      put(2);
      flush();
    }
    return last;
  }
  void del(const std::vector<int64_t>& ids) {
    if (!binary) {
      std::fprintf(f, "%" PRId64 " d", last);
      put_text(ids);
      return;
    }
    put(3);
    put_ids(ids, last + 1);
    flush();
  }

private:
  FILE* f = nullptr;
  bool binary = false;
  uint32_t nvars = 0;
  int64_t num_input = 0, last = 0, node = 0;
  std::vector<uint8_t> buf;

  void put(uint64_t x) { bdnnf::put_varint(buf, x); }
  void flush() {
    std::fwrite(buf.data(), 1, buf.size(), f);
    buf.clear();
  }
  uint64_t node_diff(int64_t to) {
    const int64_t d = to - node;
    node = to;
    return ((uint64_t)d << 1) ^ (uint64_t)(d >> 63);
  }
  void put_ids(const std::vector<int64_t>& ids, int64_t now) {
    put(ids.size());
    for (int64_t h : ids) put(h <= num_input ? (uint64_t)h << 1 | 1 : (uint64_t)(now - h) << 1);
  }
  void put_text(const std::vector<int64_t>& ids) {
    for (int64_t h : ids) std::fprintf(f, " %" PRId64, h);
    std::fputs(" 0\n", f);
  }
};
