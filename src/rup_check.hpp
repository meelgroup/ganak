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

#include <cstdint>
#include <cstdlib>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

// Checks clause additions by unit propagation over the given hints, in order.
class RupChecker {
public:
  std::string err;  // of the first failure
  uint64_t num_checked = 0;
  bool have_empty = false;
  bool strict = false;  // each hint before the conflict gives a new literal

  void add_input(int64_t id, const std::vector<int>& cl) { store(id, cl); }

  bool add_derived(int64_t id, const std::vector<int>& cl, const std::vector<int64_t>& hints) {
    if (!err.empty()) return false;
    if (!follows(cl, hints)) {
      err = "clause " + std::to_string(id) + " is not implied by its hints: " + why;
      return false;
    }
    num_checked++;
    store(id, cl);
    return err.empty();
  }

  bool del(int64_t id) { return db.erase(id) != 0; }
  [[nodiscard]] const std::vector<int>* find(int64_t id) const {
    const auto it = db.find(id);
    return it == db.end() ? nullptr : &it->second;
  }
  [[nodiscard]] size_t size() const { return db.size(); }

  // Does the clause follow, without adding it? If not, reason() says what is wrong.
  bool follows(const std::vector<int>& cl, const std::vector<int64_t>& hints) {
    const bool ok = implied(cl, hints);
    for (int v : trail) val[(size_t)v] = 0;
    trail.clear();
    return ok;
  }
  [[nodiscard]] const std::string& reason() const { return why; }

private:
  std::unordered_map<int64_t, std::vector<int>> db;
  std::vector<signed char> val;
  std::vector<int> trail;
  std::string why;

  bool no(const std::string& m) {
    why = m;
    return false;
  }

  void store(int64_t id, const std::vector<int>& cl) {
    if (!db.emplace(id, cl).second && err.empty()) err = "clause ID " + std::to_string(id) + " is used twice";
    if (cl.empty()) have_empty = true;
  }

  int value(int l) {
    const auto v = (size_t)std::abs(l);
    if (v >= val.size()) val.resize(v + v / 2 + 1, 0);
    return l > 0 ? val[v] : -val[v];
  }
  void set_true(int l) {
    val[(size_t)std::abs(l)] = l > 0 ? 1 : -1;
    trail.push_back(std::abs(l));
  }

  bool implied(const std::vector<int>& cl, const std::vector<int64_t>& hints) {
    for (int l : cl) {
      const int x = value(l);
      if (x > 0) return true;  // tautology
      if (x == 0) set_true(-l);
    }
    for (int64_t h : hints) {
      const auto it = db.find(h);
      if (it == db.end()) return no("hint " + std::to_string(h) + " does not exist");
      int unit = 0;
      for (int l : it->second) {
        const int x = value(l);
        if (x < 0 || l == unit) continue;
        if (unit != 0) return no("hint " + std::to_string(h) + " is not unit");
        unit = l;
      }
      if (unit == 0) return true;
      // CaDiCaL lists units that the clause itself already assumes
      if (value(unit) == 0) set_true(unit);
      else if (strict) return no("hint " + std::to_string(h) + " is already true");
    }
    return no("no conflict at the end");
  }
};
