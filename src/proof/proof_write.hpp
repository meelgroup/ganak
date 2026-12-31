// SPDX-License-Identifier: MIT

// Writes the binary proof of `ganak --compile --certify`, step by step.
// The format is in spec-proof.md, lean/Certify/Parse.lean reads it.

#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "../bdnnf/bdnnf.hpp"

// Proofs of --certify, in the binary form of spec-proof.md. The IDs of the steps follow those of the CNF's clauses, without gaps.
class ProofWriter {
public:
  static constexpr char magic[9] = "GNKPROOF";
  bool failed = false;
  // About 1 MB of steps, for proof_deletes.hpp. last: the ID before its first step
  struct Block { uint64_t offset; int64_t last; };
  std::vector<Block> blocks;

  ProofWriter() = default;
  ProofWriter(const ProofWriter&) = delete;
  ProofWriter& operator=(const ProofWriter&) = delete;
  ~ProofWriter() { close(); }

  bool open(const std::string& path, uint32_t _nvars, int64_t _num_input) {
    f = std::fopen(path.c_str(), "wb");
    nvars = _nvars;
    num_input = last = _num_input;
    if (f) {
      buf.assign(magic, magic + 8);
      put(nvars);
      put((uint64_t)num_input);
      flush();
      blocks.push_back({written, last});
    }
    return f != nullptr;
  }
  [[nodiscard]] bool is_open() const { return f != nullptr; }
  void close() {
    if (!f) return;
    failed |= std::ferror(f) != 0;
    failed |= std::fclose(f) != 0;
    f = nullptr;
  }

  // Node i, from 2, is the var nvars + i - 1
  int64_t add(std::vector<int> cl, const std::vector<int64_t>& hints) {
    last++;
    put((uint64_t)cl.size() << 2);
    std::sort(cl.begin(), cl.end(), [](int a, int b) { return std::abs(a) < std::abs(b); });
    int64_t before = 0;
    for (int l : cl) {
      const uint64_t neg = l < 0 ? 2 : 0;
      const int64_t v = std::abs((int64_t)l);
      if (v <= (int64_t)nvars) {
        put((uint64_t)(v - before) << 2 | neg);
        before = v;
      } else put(node_diff(v - (int64_t)nvars + 1) << 2 | neg | 1);
    }
    put_ids(hints, last);
    flush();
    return last;
  }
  // "the node, or not its arc"
  int64_t define(int64_t nd, uint64_t arc) {
    last++;
    put(node_diff(nd) << 2 | 1);
    put(arc);
    flush();
    return last;
  }
  int64_t not_root() {
    last++;
    put(2);
    flush();
    return last;
  }

private:
  FILE* f = nullptr;
  uint32_t nvars = 0;
  int64_t num_input = 0, last = 0, node = 0;
  uint64_t written = 0;
  std::vector<uint8_t> buf;

  void put(uint64_t x) { bdnnf::put_varint(buf, x); }
  void flush() {
    std::fwrite(buf.data(), 1, buf.size(), f);
    written += buf.size();
    buf.clear();
    if (!blocks.empty() && written - blocks.back().offset >= (1 << 20)) blocks.push_back({written, last});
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
};
