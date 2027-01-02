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
#include <memory>
#include <string>
#include <vector>

#include "direct_count/frontier/frontier.hpp"
#include "structures.hpp"

namespace GanakInt {

class Counter;

// A component counted by the clause-frontier sweep, to be compiled from its states
struct SweptComp {
  uint64_t comp;                      // on the comp stack
  const uint32_t* vars;               // local var -> var
  unsigned nvars;
  frontier::Trace trace;
  std::string count;                  // empty if weighted
  // per clause, only filled for --certify
  struct Cl {
    std::vector<Lit> lits;            // all its lits but those false at level 0
    std::vector<int64_t> hints;       // its level-0 units, then its ID
  };
  std::vector<Cl> cls;
};

// --unicert: a component counted by the sweeps, for its proof
struct SweptCert {
  uint64_t comp;                      // on the comp stack
  const uint32_t* vars;               // local var -> var, ascending
  unsigned nvars;
  const std::vector<frontier::Clause>* clauses;  // over the local vars
  const std::vector<std::vector<Lit>>* lits;     // of each clause, all of them: those outside the component are false
  const std::vector<int64_t>* ids;    // of each clause, in the proof
  uint64_t count;                     // what the sweep counted
  uint64_t budget;                    // work of the proof
};

// Observer the counting engine notifies at every search event relevant to
// d-DNNF compilation. Default NullCompiler is a no-op; the public hooks are
// non-virtual inline wrappers that short-circuit on `active_`, so with
// --compile off the steady-state loop pays only one not-taken branch per
// event. With --compile on, DDNNFCompiler (compiler.cpp) drives a DDNNFCircuit.
struct Compiler {
  virtual ~Compiler() = default;

  [[nodiscard]] bool active() const { return active_; }
  // Compiler needs the full DPLL tree, so it disallows the small-formula CMS shortcut.
  [[nodiscard]] bool allows_cms_shortcut() const { return !active_; }

  // ---- search events ----
  void new_decision_level()    { if (active_) do_new_decision_level(); }
  void save_left_lits()        { if (active_) do_save_left_lits(); }
  void build_level_node()      { if (active_) do_build_level_node(); }
  void record_comp_node()      { if (active_) do_record_comp_node(); }
  void attach_to_parent()      { if (active_) do_attach_to_parent(); }
  void branch_reset()          { if (active_) do_branch_reset(); }
  void comps_split()           { if (active_) do_comps_split(); }
  void free_var(uint32_t v)    { if (active_) do_free_var(v); }
  void free_proj_var(uint32_t v) { if (active_) do_free_proj_var(v); }
  void swept(const SweptComp& c) { if (active_) do_swept(c); }
  // false: no proof within the budget
  bool swept_cert(const SweptCert& c) { return active_ && do_swept_cert(c); }
  void cache_hit(int node)     { if (active_) do_cache_hit(node); }
  // --certify: is the proof of this node valid under the current assignment?
  virtual bool node_usable(int /*node*/) { return true; }
  // --certify: forget the proofs of all other nodes
  virtual void keep_nodes(const std::vector<int>& /*nodes*/) {}
  void sat_witness_capture(int sat_start_dec_level) {
    if (active_) do_sat_witness_capture(sat_start_dec_level);
  }
  void sat_witness_apply()     { if (active_) do_sat_witness_apply(); }

  // ---- lifecycle ----
  void finalize_root()                 { if (active_) do_finalize_root(); }
  void finalize_and_write(bool unsat)  { if (active_) do_finalize_and_write(unsat); }

protected:
  // Set to true by DDNNFCompiler; stays false for NullCompiler.
  bool active_ = false;

  // Subclasses override these; only called when `active_` is true.
  virtual void do_new_decision_level() {}
  virtual void do_save_left_lits() {}
  virtual void do_build_level_node() {}
  virtual void do_record_comp_node() {}
  virtual void do_attach_to_parent() {}
  virtual void do_branch_reset() {}
  virtual void do_comps_split() {}
  virtual void do_free_var(uint32_t /*v*/) {}
  virtual void do_free_proj_var(uint32_t /*v*/) {}
  virtual void do_cache_hit(int /*node*/) {}
  virtual void do_swept(const SweptComp& /*c*/) {}
  virtual bool do_swept_cert(const SweptCert& /*c*/) { return false; }
  virtual void do_sat_witness_capture(int /*sat_start_dec_level*/) {}
  virtual void do_sat_witness_apply() {}
  virtual void do_finalize_root() {}
  virtual void do_finalize_and_write(bool /*unsat*/) {}
};

std::unique_ptr<Compiler> make_null_compiler();
std::unique_ptr<Compiler> make_ddnnf_compiler(Counter& counter, const std::string& fname);
std::unique_ptr<Compiler> make_unicert_compiler(Counter& counter);

}
