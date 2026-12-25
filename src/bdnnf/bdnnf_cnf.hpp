// SPDX-License-Identifier: MIT

// The CNF that belongs to a circuit, for all `bdnnf` commands with --cnf: clauses exactly as in the file, the shown
// variables and the weights. Read by CryptoMiniSat's parser, which needs all the functions of Cnf.

#pragma once

#include <cstdint>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <arjun/arjun.h>
#include <gmpxx.h>

#include "../utils/file_read_helper.hpp"

struct Cnf {
  using Lits = std::vector<CMSat::Lit>;
  using Vars = std::vector<uint32_t>;
  uint32_t nvars = 0;
  std::vector<std::vector<int>> clauses;
  std::vector<char> shown;  // by var: is it counted?
  bool projected = false;   // not all are
  bool weighted = false;
  bool multiplied = false;
  std::map<int, mpq_class> weights;  // by literal; the one that is not given is 1 - the other

  explicit Cnf(const std::string& path) {
    parse_cnf_file(path, this, std::make_unique<ArjunNS::FGenMpq>());
    shown.assign((size_t)nvars + 1, !has_show);
    for (const auto v : show) {
      if (v >= nvars) throw std::runtime_error(path + ": 'c p show' has variable " + std::to_string(v + 1) + ", there are only " + std::to_string(nvars));
      shown[v + 1] = 1;
    }
    for (uint32_t v = 1; v <= nvars; v++) projected |= !shown[v];
  }
  [[nodiscard]] bool counted(int l) const { return shown[(size_t)std::abs(l)] != 0; }

  [[nodiscard]] uint32_t nVars() const { return nvars; }
  void new_vars(uint32_t n) { nvars += n; }
  void new_var() { nvars++; }
  void add_clause(const Lits& cl) {
    clauses.emplace_back();
    for (const auto& l : cl) clauses.back().push_back(to_int(l));
  }
  void add_red_clause(const Lits&) {}
  void add_xor_clause(const Lits&, bool) { throw std::runtime_error("XOR lines are not supported"); }
  void set_sampl_vars(const Vars& vars) {
    if (has_show) throw std::runtime_error("a second 'c p show'");
    has_show = true;
    show = vars;
  }
  void set_opt_sampl_vars(const Vars&) {}
  void set_weighted(bool) {}
  void set_projected(bool) {}
  void set_lit_weight(const CMSat::Lit& lit, const std::unique_ptr<CMSat::Field>& w) {
    const int l = to_int(lit);
    const mpq_class& x = static_cast<const ArjunNS::FMpq&>(*w).val;
    weighted = true;
    if (!weights.count(-l)) weights[-l] = 1 - x;
    weights[l] = x;
  }
  void set_multiplier_weight(const std::unique_ptr<CMSat::Field>& w) { multiplied = !w->is_one(); }

private:
  static int to_int(const CMSat::Lit& l) { return l.sign() ? -(int)l.var() - 1 : (int)l.var() + 1; }

  Vars show;
  bool has_show = false;
};
