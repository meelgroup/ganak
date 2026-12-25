// SPDX-License-Identifier: MIT

// With SLOW_DEBUG: follows each step of a --certify --compile proof when it is logged, and aborts at the first wrong
// one, while the search that made it is still on the stack.

#pragma once

#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace GanakInt {

class StepCheck {
public:
  // cnf: the clauses with the first IDs. Without them nothing is checked
  explicit StepCheck(const std::vector<std::vector<int>>& cnf) : on(!cnf.empty()) {
    if (!on) return;
    clauses.emplace_back();
    clauses.insert(clauses.end(), cnf.begin(), cnf.end());
  }

  // "the node, or not this arc", which define() can then use
  void arc(const int node, const size_t at, std::vector<int> clause) {
    if (on) arcs[{node, at}] = std::move(clause);
  }
  void define(const int64_t id, const int node, const size_t at) {
    if (!on) return;
    const auto it = arcs.find({node, at});
    if (it == arcs.end()) fail(id, "node " + std::to_string(node) + " has no arc " + std::to_string(at));
    append(id, it->second);
  }
  void add(const int64_t id, const std::vector<int>& cl, const std::vector<int64_t>& hints) {
    if (!on) return;
    for (const int l : cl) {
      if (value(l) != 0) fail(id, "literal " + std::to_string(l) + " is there twice, or negated too");
      set(-l);
    }
    bool conflict = false;
    for (const int64_t h : hints) {
      if (h <= 0 || h >= (int64_t)clauses.size()) fail(id, "no clause has the ID " + std::to_string(h));
      int unit = 0;
      for (const int l : clauses[h]) {
        if (value(l) < 0 || l == unit) continue;
        if (unit != 0) fail(id, "hint " + std::to_string(h) + " is not unit:" + with_values(clauses[h]));
        unit = l;
      }
      conflict = unit == 0;
      if (conflict) break;
      set(unit);
    }
    if (!conflict) fail(id, "the hints give no conflict");
    for (const int l : trail) val[std::abs(l)] = 0;
    trail.clear();
    append(id, cl);
  }

private:
  const bool on;
  std::vector<std::vector<int>> clauses;  // by ID
  std::map<std::pair<int, size_t>, std::vector<int>> arcs;
  std::vector<signed char> val;  // by var
  std::vector<int> trail;

  int value(const int l) {
    const size_t v = std::abs(l);
    if (v >= val.size()) val.resize(2 * v + 1, 0);
    return l > 0 ? val[v] : -val[v];
  }
  std::string with_values(const std::vector<int>& cl) {
    std::string r;
    for (const int l : cl) r += " " + std::to_string(l) + (value(l) > 0 ? "=true" : value(l) < 0 ? "=false" : "");
    return r;
  }
  void set(const int l) {
    val[std::abs(l)] = l > 0 ? 1 : -1;
    trail.push_back(l);
  }
  void append(const int64_t id, const std::vector<int>& cl) {
    if (id != (int64_t)clauses.size()) fail(id, "the ID should be " + std::to_string(clauses.size()));
    clauses.push_back(cl);
  }
  [[noreturn]] static void fail(const int64_t id, const std::string& m) {
    std::cerr << "*** PROOF CHECK FAILED at step " << id << ": " << m << std::endl;
    std::abort();
  }
};

}
