// SPDX-License-Identifier: MIT

// What all `bdnnf` commands share: errors for wrong arguments, reading numbers from the
// command line, --verb, and output files that say what was written.

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <stdexcept>
#include <string>
#include <system_error>

#include "bdnnf.hpp"

namespace bdnnf {

inline int verb = 1;  // --verb: 0 prints only answers and errors

// main adds the command's usage
struct UsageError : std::runtime_error {
  using std::runtime_error::runtime_error;
};

[[noreturn]] inline void bad_arg(const std::string& a) {
  throw UsageError((a.size() > 1 && a[0] == '-' ? "unknown option " : "unexpected argument ") + a);
}

// For commands without options: at most `max` files.
inline void files_only(int argc, char** argv, int max) {
  for (int i = 1; i < argc; i++)
    if (i > max || (argv[i][0] == '-' && argv[i][1] != 0)) bad_arg(argv[i]);
}

// The value of option argv[i]; moves i on to it.
inline std::string opt_value(int argc, char** argv, int& i) {
  if (i + 1 >= argc) throw UsageError(std::string(argv[i]) + " needs a value");
  return argv[++i];
}

inline bool all_digits(const std::string& s) {
  return !s.empty() && std::all_of(s.begin(), s.end(), [](char c) { return c >= '0' && c <= '9'; });
}

inline std::string digits_value(int argc, char** argv, int& i) {
  const std::string name = argv[i];
  const std::string s = opt_value(argc, argv, i);
  if (!all_digits(s)) throw UsageError(name + " needs a non-negative integer, not '" + s + "'");
  return s;
}

inline uint64_t uint_value(int argc, char** argv, int& i, uint64_t max = UINT64_MAX) {
  const std::string name = argv[i];
  const std::string s = digits_value(argc, argv, i);
  uint64_t x = 0;
  for (char c : s) {
    const uint64_t d = (uint64_t)(c - '0');
    if (x > (max - d) / 10) throw UsageError(name + " " + s + " is too large");
    x = 10 * x + d;
  }
  return x;
}

inline double gb_value(int argc, char** argv, int& i) {
  const std::string name = argv[i];
  const std::string s = opt_value(argc, argv, i);
  char* end = nullptr;
  const double x = std::strtod(s.c_str(), &end);
  if (s.empty() || *end != 0 || !std::isfinite(x) || x < 0) throw UsageError(name + " needs a number of GB, not '" + s + "'");
  return x;
}

inline void say_written(const std::string& path, const std::string& what) {
  if (verb == 0) return;
  std::error_code ec;
  const auto size = std::filesystem::file_size(path, ec);  // fails for a device
  std::cerr << "c o wrote " << path << ": " << what;
  if (!ec) std::cerr << ", " << size << " bytes";
  std::cerr << "\n";
}

// A text output: stdout for "-".
class OutFile {
public:
  OutFile(const std::string& _path, std::initializer_list<std::string> inputs) : path(_path) {
    if (path == "-") return;
    for (const auto& in : inputs)
      if (path == in || same_file(path, in)) throw Error("input and output must differ");
    f.open(path);
    if (!f.good()) throw Error("cannot write " + path);
  }
  std::ostream& stream() { return path == "-" ? std::cout : f; }
  void finish(const std::string& what) {
    stream().flush();
    if (!stream()) throw Error(path == "-" ? "cannot write to stdout" : "cannot write " + path);
    if (path != "-") say_written(path, what);
  }
private:
  std::string path;
  std::ofstream f;
};

}  // namespace bdnnf
