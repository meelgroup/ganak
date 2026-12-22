// SPDX-License-Identifier: MIT

// Reads a text file line by line, gzipped or not.
// Used for the CNFs that `bdnnf` and --certify read.

#pragma once

#include <string>
#ifdef USE_ZLIB
#include <cstring>
#include <vector>
#include <zlib.h>
#else
#include <fstream>
#endif

// The lines of a text file, gzipped or not.
class LineFile {
public:
  explicit LineFile(const std::string& path) {
#ifdef USE_ZLIB
    f = gzopen(path.c_str(), "rb");
#else
    f.open(path);
#endif
  }
  LineFile(const LineFile&) = delete;
  LineFile& operator=(const LineFile&) = delete;
#ifdef USE_ZLIB
  ~LineFile() { if (f) gzclose(f); }
  [[nodiscard]] bool good() const { return f != nullptr; }
  bool next(std::string& line) {
    line.clear();
    while (true) {
      if (at == end) {
        const int n = gzread(f, buf.data(), (unsigned)buf.size());
        if (n <= 0) return !line.empty();
        at = 0;
        end = (size_t)n;
      }
      const char* b = buf.data() + at;
      const auto* nl = static_cast<const char*>(std::memchr(b, '\n', end - at));
      line.append(b, nl ? (size_t)(nl - b) : end - at);
      at = nl ? (size_t)(nl - buf.data()) + 1 : end;
      if (nl) return true;
    }
  }
  // After the last line: was the file cut short, or damaged?
  [[nodiscard]] bool broken() const {
    int e = Z_OK;
    gzerror(f, &e);
    return e != Z_OK && e != Z_STREAM_END;
  }

private:
  gzFile f = nullptr;
  std::vector<char> buf = std::vector<char>(1 << 16);
  size_t at = 0, end = 0;
#else
  [[nodiscard]] bool good() const { return f.good(); }
  bool next(std::string& line) { return bool(std::getline(f, line)); }
  [[nodiscard]] bool broken() const { return f.bad(); }

private:
  std::ifstream f;
#endif
};
