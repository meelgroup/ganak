// SPDX-License-Identifier: MIT

// A list of records that can get larger than the memory: they are only added, and later read from the first to the last or
// back. For the log of --unicert.

#pragma once

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

namespace GanakInt {

class Spool {
public:
  // The file is only made if it is needed. It has no name any more once it is open, so that a killed run leaves nothing
  explicit Spool(std::string _fname, const size_t _block = 1U << 26) : fname(std::move(_fname)), block(_block) {}
  ~Spool() {
    if (!f) return;
    std::fclose(f);
    std::remove(fname.c_str());  // for Windows, that cannot do it before
  }
  Spool(const Spool&) = delete;
  Spool& operator=(const Spool&) = delete;

  bool failed = false;

  // --- a record is a list of numbers
  void num(uint64_t n) {
    for (; n > 0x7f; n >>= 7) buf.push_back((uint8_t)(0x80 | (n & 0x7f)));
    buf.push_back((uint8_t)n);
  }
  void literal(const int l) { num(2 * (uint64_t)std::abs((int64_t)l) + (l < 0)); }
  void literals(const std::vector<int>& ls) {
    num(ls.size());
    for (const int l : ls) literal(l);
  }
  void end_record() {
    const auto len = (uint32_t)(buf.size() - start);
    const size_t at = buf.size();
    buf.resize(at + sizeof(len));
    std::memcpy(buf.data() + at, &len, sizeof(len));
    start = buf.size();
    count++;
    if (buf.size() >= block) write();
  }

  class Record {
  public:
    explicit Record(const uint8_t* _at) : at(_at) {}
    uint64_t num() {
      uint64_t n = 0;
      for (unsigned shift = 0; ; shift += 7) {
        n |= (uint64_t)(*at & 0x7f) << shift;
        if (!(*at++ & 0x80)) return n;
      }
    }
    int literal() {
      const uint64_t n = num();
      return n & 1 ? -(int)(n >> 1) : (int)(n >> 1);
    }
    void literals(std::vector<int>& to) {
      to.clear();
      for (uint64_t n = num(); n > 0; n--) to.push_back(literal());
    }
  private:
    const uint8_t* at;
  };

  [[nodiscard]] uint64_t size() const { return count; }

  // fn(i, record)
  template <class Fn> void forward(Fn&& fn) {
    uint64_t i = 0;
    for (size_t b = 0; b < num_blocks(); b++) {
      if (!load(b)) return;
      // the lengths are at the ends
      std::vector<size_t> starts;
      for (size_t end = data->size(); end > 0; end = starts.back()) starts.push_back(record_start(end));
      for (auto it = starts.rbegin(); it != starts.rend(); ++it) fn(i++, Record(data->data() + *it));
    }
  }
  template <class Fn> void backward(Fn&& fn) {
    uint64_t i = count;
    for (size_t b = num_blocks(); b-- > 0;) {
      if (!load(b)) return;
      for (size_t end = data->size(); end > 0;) {
        end = record_start(end);
        fn(--i, Record(data->data() + end));
      }
    }
  }

private:
  const std::string fname;
  const size_t block;
  FILE* f = nullptr;
  std::vector<uint8_t> buf;      // the last block
  size_t start = 0;              // of the current record
  uint64_t count = 0;
  std::vector<uint64_t> ends;    // of the blocks in the file. A record is in one block
  std::vector<uint8_t> loaded;
  const std::vector<uint8_t>* data = nullptr;

  void write() {
    if (!f) {
      f = std::fopen(fname.c_str(), "w+b");
      if (f) std::remove(fname.c_str());
    }
    if (!f || std::fwrite(buf.data(), 1, buf.size(), f) != buf.size()) failed = true;
    ends.push_back((ends.empty() ? 0 : ends.back()) + buf.size());
    buf.clear();
    start = 0;
  }
  [[nodiscard]] size_t num_blocks() const { return ends.size() + 1; }
  bool load(const size_t b) {
    if (failed) return false;
    data = &buf;
    if (b == ends.size()) return true;
    const uint64_t from = b == 0 ? 0 : ends[b - 1];
    loaded.resize(ends[b] - from);
    data = &loaded;
#ifdef _WIN32
    const bool there = _fseeki64(f, (int64_t)from, SEEK_SET) == 0;
#else
    const bool there = fseeko(f, (off_t)from, SEEK_SET) == 0;
#endif
    failed = !there || std::fread(loaded.data(), 1, loaded.size(), f) != loaded.size();
    return !failed;
  }
  [[nodiscard]] size_t record_start(const size_t end) const {
    uint32_t len;
    std::memcpy(&len, data->data() + end - sizeof(len), sizeof(len));
    return end - sizeof(len) - len;
  }
};

}
