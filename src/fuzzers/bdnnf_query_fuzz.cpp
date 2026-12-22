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

// Fuzzer of the bdnnf queries on random circuits (bdnnf_gen.hpp), with random
// weights, projection and --assume: count, lits and batch against an exact
// evaluator here; core, atomic, enum, opt, sample, twise, twise-check and
// stream against it and against each other.
// Usage: bdnnf-query-fuzz [--num N] [--seed S] [--bdnnf PATH]   (no --num: forever)

#include <gmpxx.h>
#ifndef _WIN32
#include <sys/wait.h>
#endif
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "bdnnf_gen.hpp"

namespace {

using bdnnf_gen::Gen;
using bdnnf_gen::u128;
using bdnnf_gen::vbit;

size_t li(int l) { return 2 * (size_t)std::abs(l) + (l < 0 ? 1 : 0); }

struct Res {
  int code = 0;
  std::string out;
};

Res sh(const std::string& cmd) {
  Res r;
  FILE* p = popen(cmd.c_str(), "r");
  if (!p) {
    perror("popen");
    exit(EXIT_FAILURE);
  }
  char buf[1 << 16];
  size_t k;
  while ((k = fread(buf, 1, sizeof buf, p)) > 0) r.out.append(buf, k);
  const int st = pclose(p);
#ifdef _WIN32
  r.code = st;
#else
  r.code = WIFEXITED(st) ? WEXITSTATUS(st) : 128;
#endif
  return r;
}

std::string slurp(const std::string& p) {
  std::ifstream f(p, std::ios::binary);
  return {std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>()};
}

std::vector<std::string> model_lines(const std::string& s) {
  std::vector<std::string> v;
  std::istringstream ss(s);
  for (std::string line; std::getline(ss, line);)
    if (!line.empty() && line[0] != 'c') v.push_back(line);
  return v;
}

std::string cut(const std::string& s) { return s.size() > 3000 ? s.substr(0, 3000) + "..." : s; }

// for X ~ Bin(n, p): the smaller of P(X <= k) and P(X >= k)
double binom_tail(uint64_t n, double p, uint64_t k) {
  if (p <= 0) return k == 0 ? 1 : 0;
  if (p >= 1) return k == n ? 1 : 0;
  double lo = 0, hi = 0;
  const double ln = std::lgamma((double)n + 1), lp = std::log(p), lq = std::log1p(-p);
  for (uint64_t i = 0; i <= n; i++) {
    const double x = std::exp(ln - std::lgamma((double)i + 1) - std::lgamma((double)(n - i) + 1) +
                              (double)i * lp + (double)(n - i) * lq);
    if (i <= k) lo += x;
    if (i >= k) hi += x;
  }
  return std::min(lo, hi);
}

std::string join(const std::vector<int>& ls, const char* sep) {
  std::string s;
  for (size_t i = 0; i < ls.size(); i++) s += (i ? sep : "") + std::to_string(ls[i]);
  return s;
}

// How often a sampling test ran, and why it was skipped otherwise
struct Tally {
  uint64_t run = 0, weighted = 0, models = 0, neg = 0, unsat = 0, zero = 0;
  std::string str(const char* name, bool with_models) const {
    return std::string(name) + ": " + std::to_string(run) + " run (" + std::to_string(weighted) + " weighted" +
           (with_models ? ", " + std::to_string(models) + " models" : "") + "), skipped: " + std::to_string(neg) +
           " negative weight, " + std::to_string(unsat) + " no models, " + std::to_string(zero) + " zero weight";
  }
};
Tally freq_tally, dist_tally;
uint64_t defs_only_cases = 0;

struct Fuzz {
  const Gen& g;
  std::mt19937_64& rng;
  uint64_t seed;
  std::string bin, argv0, tag, fin;
  uint32_t nv = 0;
  size_t n = 0;  // node ids 0..n-1
  std::vector<uint32_t> pv;
  std::vector<char> inp;
  std::vector<mpq_class> wt, ones;  // per literal; 1 off the projection
  std::string cnf_arg, as_arg, last_cmd;
  std::vector<int> assume;
  std::vector<mpq_class> lit_cnt;  // per literal, under assume: from check_lits

  Fuzz(const Gen& g_, std::mt19937_64& r, uint64_t s, std::string b, std::string a0, std::string t)
      : g(g_), rng(r), seed(s), bin(std::move(b)), argv0(std::move(a0)), tag(std::move(t)) {
    fin = tag + "_in.bdnnf";
    nv = g.nvars;
    n = g.nodes.size() + 2;
    inp.assign(nv + 1, 0);
    for (uint32_t v = 1; v <= nv; v++)
      if (g.proj & vbit((int)v)) { inp[v] = 1; pv.push_back(v); }
    ones.assign(2 * (size_t)nv + 2, 1);
    wt = ones;
  }

  uint64_t rnd(uint64_t k) { return k ? rng() % k : 0; }

  [[noreturn]] void fail(const std::string& msg) {
    std::cout << "FAIL (case seed " << seed << "): " << msg << "\n  last command: " << last_cmd
              << "\n  files kept: " << tag << "_*\n  rerun: " << argv0 << " --num 1 --seed " << seed << std::endl;
    exit(EXIT_FAILURE);
  }

  Res q(const std::string& cmd, const std::string& args) {
    last_cmd = bin + " " + cmd + " " + fin + args + (rnd(3) == 0 ? " --cache 0" : "");
    return sh(last_cmd + " 2>" + tag + "_err.txt");
  }
  std::string ok(const std::string& cmd, const std::string& args) {
    Res r = q(cmd, args);
    if (r.code != 0) fail("exit code " + std::to_string(r.code) + ", stderr: " + slurp(tag + "_err.txt"));
    return r.out;
  }
  void bad(const std::string& cmd, const std::string& args, const std::string& why) {
    if (q(cmd, args).code == 0) fail("succeeded, expected an error: " + why);
  }
  void same(const std::string& got, const std::string& want, const std::string& what) {
    if (got != want) fail(what + "\n  expected: " + cut(want) + "\n  got:      " + cut(got));
  }

  // weighted count over the projection, the vars in `as` assumed
  mpq_class count(const std::vector<mpq_class>& w0, const std::vector<int>& as) const {
    std::vector<mpq_class> w = w0;
    for (int l : as) w[li(-l)] = 0;
    auto both = [&](uint32_t v) -> mpq_class { return w[2 * (size_t)v] + w[2 * (size_t)v + 1]; };
    std::vector<mpq_class> val(n);
    std::vector<u128> sc(n, 0);
    val[0] = 0;
    val[1] = 1;
    std::vector<u128> arc_sc;
    for (size_t id = 2; id < n; id++) {
      const auto& nd = g.nodes[id - 2];
      mpq_class x;
      u128 m = 0;
      if (nd.kind == bdnnf::K_AND) {
        x = 1;
        for (uint64_t k : nd.kids) { x *= val[k]; m |= sc[k]; }
        for (int l : nd.units) { x *= w[li(l)]; m |= vbit(l) & g.proj; }
        for (uint32_t v : nd.free) if (inp[v]) { x *= both(v); m |= vbit((int)v); }
      } else {
        arc_sc.assign(nd.arcs.size(), 0);
        for (size_t i = 0; i < nd.arcs.size(); i++) {
          arc_sc[i] = sc[nd.arcs[i].child];
          for (int l : nd.arcs[i].lits) arc_sc[i] |= vbit(l) & g.proj;
          m |= arc_sc[i];
        }
        x = 0;
        for (size_t i = 0; i < nd.arcs.size(); i++) {
          mpq_class y = val[nd.arcs[i].child];
          for (int l : nd.arcs[i].lits) y *= w[li(l)];
          u128 gap = m & ~arc_sc[i];
          for (int v = 1; gap; v++, gap >>= 1) if (gap & 1) y *= both((uint32_t)v);
          x += y;
        }
      }
      val[id] = x;
      sc[id] = m;
    }
    mpq_class r = val[g.root];
    for (uint32_t v : pv) if (!(sc[g.root] & vbit((int)v))) r *= both(v);
    return r;
  }
  std::vector<int> plus(std::vector<int> as, std::initializer_list<int> more) const {
    as.insert(as.end(), more);
    return as;
  }

  // a model with the projection literals `as` (vars off it are existential)
  bool sat(const std::vector<int>& as) const {
    std::vector<char> kill(2 * (size_t)nv + 2, 0);
    for (int l : as) kill[li(-l)] = 1;
    for (int l : as) if (kill[li(l)]) return false;
    std::vector<char> s{0, 1};
    s.resize(n, 0);
    for (size_t id = 2; id < n; id++) {
      const auto& nd = g.nodes[id - 2];
      bool x;
      if (nd.kind == bdnnf::K_AND) {
        x = true;
        for (int l : nd.units) x &= !kill[li(l)];
        for (uint64_t k : nd.kids) x &= s[k] != 0;
      } else {
        x = false;
        for (const auto& a : nd.arcs) {
          bool y = s[a.child] != 0;
          for (int l : a.lits) y &= !kill[li(l)];
          x |= y;
        }
      }
      s[id] = x;
    }
    return s[g.root];
  }

  // a full assignment (by var, +-1) is a model of the circuit and its definitions
  bool is_model(const std::vector<signed char>& a) const {
    auto tr = [&](int l) { return a[(size_t)std::abs(l)] == (l > 0 ? 1 : -1); };
    std::vector<char> s{0, 1};
    s.resize(n, 0);
    for (size_t id = 2; id < n; id++) {
      const auto& nd = g.nodes[id - 2];
      bool x;
      if (nd.kind == bdnnf::K_AND) {
        x = true;
        for (int l : nd.units) x &= tr(l);
        for (uint64_t k : nd.kids) x &= s[k] != 0;
      } else {
        x = false;
        for (const auto& ar : nd.arcs) {
          bool y = s[ar.child] != 0;
          for (int l : ar.lits) y &= tr(l);
          x |= y;
        }
      }
      s[id] = x;
    }
    if (!s[g.root]) return false;
    std::vector<char> nodev(g.defs.nodes.size());
    auto ref = [&](uint64_t r) {
      const uint64_t k = r >> 1;
      const bool y = k == 0 ? true : k <= nv ? a[k] > 0 : nodev[k - nv - 1] != 0;
      return (r & 1) ? !y : y;
    };
    for (size_t j = 0; j < g.defs.nodes.size(); j++)
      nodev[j] = ref(g.defs.nodes[j].first) && ref(g.defs.nodes[j].second);
    for (const auto& [v, r] : g.defs.defs) if ((a[v] > 0) != ref(r)) return false;
    return true;
  }

  // the literals of a model line over `vars`, in order
  std::vector<int> parse(const std::string& line, const std::vector<uint32_t>& vars) {
    std::istringstream ss(line);
    std::vector<int> ls;
    long x;
    bool end = false;
    while (ss >> x) {
      if (x == 0) { end = true; break; }
      ls.push_back((int)x);
    }
    std::string rest;
    if (!end || (ss >> rest)) fail("model line not ended by a single 0: " + line);
    if (ls.size() != vars.size()) fail("model line has " + std::to_string(ls.size()) + " literals, not " +
                                       std::to_string(vars.size()) + ": " + line);
    for (size_t i = 0; i < ls.size(); i++)
      if ((uint32_t)std::abs(ls[i]) != vars[i]) fail("model line not over the vars in order: " + line);
    return ls;
  }
  std::vector<uint32_t> all_vars() const {
    std::vector<uint32_t> v;
    for (uint32_t i = 1; i <= nv; i++) v.push_back(i);
    return v;
  }
  bool assumed(const std::vector<int>& ls) const {
    std::set<int> s(ls.begin(), ls.end());
    for (int l : assume) if (!s.count(l)) return false;
    return true;
  }
  // checks a model line (full or over the projection); returns its projection
  std::vector<int> check_model(const std::string& line, bool full, const std::string& what) {
    std::vector<int> ls = parse(line, full ? all_vars() : pv);
    if (!assumed(ls)) fail(what + " violates --assume: " + line);
    if (full) {
      std::vector<signed char> a(nv + 1, 0);
      for (int l : ls) a[(size_t)std::abs(l)] = l > 0 ? 1 : -1;
      if (!is_model(a)) fail(what + " is not a model: " + line);
      std::vector<int> p;
      for (int l : ls) if (inp[(size_t)std::abs(l)]) p.push_back(l);
      return p;
    }
    if (!sat(ls)) fail(what + " is not a projected model: " + line);
    return ls;
  }

  int rlit() { return rnd(2) ? (int)pv[rnd(pv.size())] : -(int)pv[rnd(pv.size())]; }

  // a weight: its text in the CNF and its value
  std::pair<std::string, mpq_class> rweight(bool neg) {
    switch (rnd(neg ? 5 : 4)) {
      case 0: {
        const long x = (long)rnd(4);
        return {std::to_string(x), x};
      }
      case 1: {
        const long a = (long)rnd(7), b = 1 + (long)rnd(6);
        mpq_class r(a, b);
        r.canonicalize();
        return {std::to_string(a) + "/" + std::to_string(b), r};
      }
      case 2: {
        const long x = (long)rnd(300);
        std::string f = std::to_string(x % 100);
        if (f.size() < 2) f = "0" + f;
        mpq_class r(x, 100);
        r.canonicalize();
        return {std::to_string(x / 100) + "." + f, r};
      }
      case 3: return {"1", 1};
      default: {
        const long x = -1 - (long)rnd(3);
        if (rnd(2)) return {std::to_string(x), x};
        mpq_class r(x, 2);
        r.canonicalize();
        return {std::to_string(x) + "/2", r};
      }
    }
  }

  void setup() {
    const uint64_t mode = rnd(3);  // no CNF, a CNF without weights, weighted
    if (mode == 0) return;
    const std::string path = tag + ".cnf";
    std::ofstream f(path);
    f << "p cnf " << nv << " 0\n";
    if (g.projected) {
      f << (mode == 1 && rnd(4) == 0 ? "c ind" : "c p show");
      for (uint32_t v : pv) f << " " << v;
      f << " 0\n";
    }
    if (mode == 2) {
      const bool neg = rnd(4) == 0;
      for (uint32_t v = 1; v <= nv; v++) {
        if (rnd(3) == 0) continue;
        const int l = rnd(2) ? (int)v : -(int)v;
        const auto [s1, x1] = rweight(neg);
        f << "c p weight " << l << " " << s1 << " 0\n";
        mpq_class xl = x1, xn = 1 - x1;
        if (rnd(2) || (!neg && x1 > 1)) {  // else 1 - x1 < 0, a negative weight nobody asked for
          const auto [s2, x2] = rweight(neg);
          f << "c p weight " << -l << " " << s2 << " 0\n";
          xn = x2;
        }
        if (inp[v]) {
          wt[li(l)] = xl;
          wt[li(-l)] = xn;
        }
      }
    }
    cnf_arg = " --cnf " + path;
  }

  void check_count() {
    same(ok("count", cnf_arg + as_arg), count(wt, assume).get_str() + "\n", "count");
  }

  void check_lits() {
    std::string want;
    lit_cnt.assign(2 * (size_t)nv + 2, 0);
    for (uint32_t v : pv) {
      lit_cnt[li((int)v)] = count(wt, plus(assume, {(int)v}));
      lit_cnt[li(-(int)v)] = count(wt, plus(assume, {-(int)v}));
      want += std::to_string(v) + " " + lit_cnt[li((int)v)].get_str() + "\n-" + std::to_string(v) + " " +
              lit_cnt[li(-(int)v)].get_str() + "\n";
    }
    same(ok("lits", cnf_arg + as_arg), want, "lits");
  }

  void check_core(const mpq_class& U) {
    if (U == 0) return bad("core", cnf_arg + as_arg, "no model");
    std::string want;
    for (uint32_t v : pv) {
      if (count(ones, plus(assume, {(int)v})) == U) want += std::to_string(v) + " ";
      else if (count(ones, plus(assume, {-(int)v})) == U) want += "-" + std::to_string(v) + " ";
    }
    same(ok("core", cnf_arg + as_arg), want + "0\n", "core");
  }

  void check_batch() {
    const std::string qf = tag + "_q.txt";
    std::vector<std::vector<int>> qs;
    {
      std::ofstream f(qf);
      const uint64_t nq = rnd(4) == 0 ? 60 + rnd(100) : rnd(20);
      for (uint64_t i = 0; i < nq; i++) {
        if (rnd(10) == 0) f << "c a comment\n";
        std::vector<int> qq;
        for (uint64_t j = 0, k = pv.empty() ? 0 : rnd(5); j < k; j++) qq.push_back(rlit());
        f << join(qq, " ") << (qq.empty() ? "" : " ") << (rnd(5) == 0 ? "" : "0") << "\n";
        qs.push_back(qq);
      }
    }
    std::string want, want_sat;
    for (const auto& qq : qs) {
      std::vector<int> as = assume;
      as.insert(as.end(), qq.begin(), qq.end());
      want += count(wt, as).get_str() + "\n";
      want_sat += sat(as) ? "SAT\n" : "UNSAT\n";
    }
    same(ok("batch", " " + qf + cnf_arg + as_arg), want, "batch");
    same(ok("batch", " " + qf + " --sat" + cnf_arg + as_arg), want_sat, "batch --sat");
  }

  // returns the projections of all models (empty if U is too big to list)
  std::vector<std::vector<int>> check_enum(const mpq_class& U) {
    std::vector<std::vector<int>> models;
    const std::string ca = rnd(2) ? cnf_arg : "";
    if (U > 3000) {
      const uint64_t st = rnd(1000);
      const auto ls = model_lines(ok("enum", " -n 20 --start " + std::to_string(st) + ca + as_arg));
      if (ls.size() != 20) fail("enum -n 20 gave " + std::to_string(ls.size()) + " models");
      std::set<std::vector<int>> seen;
      for (const auto& l : ls)
        if (!seen.insert(check_model(l, false, "enum model")).second) fail("enum repeats a model: " + l);
      return models;
    }
    const uint64_t u = U.get_num().get_ui();
    const auto ls = model_lines(ok("enum", " --full" + ca + as_arg));
    if (ls.size() != u) fail("enum gave " + std::to_string(ls.size()) + " models, the count is " + U.get_str());
    std::set<std::vector<int>> seen;
    for (const auto& l : ls) {
      models.push_back(check_model(l, true, "enum model"));
      if (!seen.insert(models.back()).second) fail("enum repeats a model: " + l);
    }
    const uint64_t st = rnd(u + 2), k = rnd(10);
    std::string want;
    for (uint64_t i = st; i < std::min(u, st + k); i++) want += join(models[i], " ") + (models[i].empty() ? "0\n" : " 0\n");
    same(ok("enum", " --start " + std::to_string(st) + " -n " + std::to_string(k) + ca + as_arg), want,
         "enum --start -n");
    return models;
  }

  void check_opt(const mpq_class& U, const std::vector<std::vector<int>>& models) {
    const std::string of = tag + "_obj.txt";
    std::map<int, mpq_class> obj;
    {
      std::ofstream f(of);
      if (rnd(3) == 0) f << "c objective\n";
      for (uint32_t v = 1; v <= nv; v++)
        for (int l : {(int)v, -(int)v}) {
          if (rnd(3) != 0) continue;
          std::string s;
          mpq_class x;
          if (rnd(4) == 0) {
            const long a = (long)rnd(9) - 4, b = 1 + (long)rnd(3);
            s = std::to_string(a) + "/" + std::to_string(b);
            x = mpq_class(a, b);
            x.canonicalize();
          } else {
            const long a = (long)rnd(11) - 5;
            s = std::to_string(a);
            x = a;
          }
          f << l << " " << s << "\n";
          if (inp[v]) obj[l] = x;
        }
    }
    const uint64_t k = 1 + rnd(6);
    const bool mn = rnd(2), full = rnd(2);
    const std::string args = " --obj " + of + " -k " + std::to_string(k) + (mn ? " --min" : "") +
                             (full ? " --full" : "") + cnf_arg + as_arg;
    if (U == 0) return bad("opt", args, "no model");
    if (models.empty()) return;
    auto value = [&](const std::vector<int>& m) {
      mpq_class x = 0;
      for (int l : m) {
        auto it = obj.find(l);
        if (it != obj.end()) x += it->second;
      }
      return x;
    };
    std::vector<mpq_class> vals;
    for (const auto& m : models) vals.push_back(value(m));
    std::sort(vals.begin(), vals.end());
    if (!mn) std::reverse(vals.begin(), vals.end());
    vals.resize(std::min<size_t>(k, vals.size()));
    std::istringstream ss(ok("opt", args));
    std::vector<std::string> got;
    std::set<std::vector<int>> seen;
    for (std::string vl, ml; std::getline(ss, vl);) {
      if (vl.rfind("c value ", 0) != 0 || !std::getline(ss, ml)) fail("opt output malformed at: " + vl);
      const std::string printed = vl.substr(8);
      const auto m = check_model(ml, full, "opt model");
      if (value(m).get_str() != printed) fail("opt model has value " + value(m).get_str() + ", printed " + printed);
      if (!seen.insert(m).second) fail("opt repeats a model: " + ml);
      got.push_back(printed);
    }
    std::string w, gs;
    for (const auto& x : vals) w += x.get_str() + " ";
    for (const auto& x : got) gs += x + " ";
    same(gs, w, "opt values");
  }

  void check_sample() {
    std::vector<mpq_class> w = wt;
    for (int l : assume) w[li(-l)] = 0;
    bool neg = false;
    for (uint32_t v : pv) neg |= w[2 * (size_t)v] < 0 || w[2 * (size_t)v + 1] < 0;
    const bool full = rnd(2);
    const uint64_t ns = 2000;
    const std::string args =
        " -n " + std::to_string(ns) + " --seed " + std::to_string(rnd(1000)) + (full ? " --full" : "") + cnf_arg + as_arg;
    if (neg) {
      freq_tally.neg++;
      return bad("sample", args, "a negative weight");
    }
    const mpq_class total = count(wt, assume);
    if (total == 0) {
      (count(ones, assume) == 0 ? freq_tally.unsat : freq_tally.zero)++;
      return bad("sample", args, "no model of non-zero weight");
    }
    const auto ls = model_lines(ok("sample", args));
    if (ls.size() != ns) fail("sample -n " + std::to_string(ns) + " gave " + std::to_string(ls.size()) + " models");
    std::vector<uint64_t> hits(2 * (size_t)nv + 2, 0);
    for (const auto& l : ls) {
      mpq_class p = 1;
      for (int x : check_model(l, full, "sample")) {
        p *= w[li(x)];
        hits[li(x)]++;
      }
      if (p == 0) fail("sample of weight 0: " + l);
    }
    // each literal's frequency against its exact share
    const double alpha = 1e-7 / (double)std::max<size_t>(1, pv.size());
    for (uint32_t v : pv) {
      const mpq_class share = lit_cnt[li((int)v)] / total;
      if (binom_tail(ns, share.get_d(), hits[li((int)v)]) < alpha)
        fail("sample: literal " + std::to_string(v) + " in " + std::to_string(hits[li((int)v)]) + " of " +
             std::to_string(ns) + " samples, its share is " + share.get_str());
    }
    freq_tally.run++;
    freq_tally.weighted += weighted();
  }

  bool weighted() const {
    for (uint32_t v : pv)
      if (wt[2 * (size_t)v] != 1 || wt[2 * (size_t)v + 1] != 1) return true;
    return false;
  }

  // Sampling against the exact distribution: assumptions narrow the models to
  // a few, enumerated, each drawn with probability weight / total weight.
  void check_dist() {
    for (uint32_t v : pv)
      if (wt[2 * (size_t)v] < 0 || wt[2 * (size_t)v + 1] < 0) {
        dist_tally.neg++;
        return;
      }
    std::vector<int> B;
    if (count(ones, B) == 0) {
      dist_tally.unsat++;
      return;
    }
    std::vector<uint32_t> order = pv;
    std::shuffle(order.begin(), order.end(), rng);
    for (uint32_t v : order) {
      if (count(ones, B) <= 16) break;
      int l = rnd(2) ? (int)v : -(int)v;
      if (count(ones, plus(B, {l})) == 0) l = -l;
      B.push_back(l);
    }
    const mpq_class total = count(wt, B);
    const std::string ba = B.empty() ? "" : " --assume " + join(B, ",");
    const uint64_t ns = 4000;
    const std::string sargs = " -n " + std::to_string(ns) + " --seed " + std::to_string(rnd(1000)) + cnf_arg + ba;
    if (total == 0) {
      dist_tally.zero++;
      return bad("sample", sargs, "no model of non-zero weight");
    }
    std::map<std::vector<int>, size_t> idx;
    std::vector<mpq_class> mw;
    mpq_class sum = 0;
    for (const auto& l : model_lines(ok("enum", ba))) {
      const auto m = parse(l, pv);
      mpq_class x = 1;
      for (int y : m) x *= wt[li(y)];
      if (!idx.emplace(m, mw.size()).second) fail("enum repeats a model: " + l);
      mw.push_back(x);
      sum += x;
    }
    if (sum != total) fail("the models of enum" + ba + " weigh " + sum.get_str() + ", the count is " + total.get_str());
    std::vector<uint64_t> hits(mw.size(), 0);
    for (const auto& l : model_lines(ok("sample", sargs))) {
      auto it = idx.find(parse(l, pv));
      if (it == idx.end()) fail("sample" + ba + " gave a model enum" + ba + " does not list: " + l);
      hits[it->second]++;
    }
    const double alpha = 1e-7 / (double)mw.size();
    for (size_t i = 0; i < mw.size(); i++) {
      const mpq_class p = mw[i] / total;
      if (binom_tail(ns, p.get_d(), hits[i]) < alpha)
        fail("sample" + ba + ": a model in " + std::to_string(hits[i]) + " of " + std::to_string(ns) +
             " samples, its probability is " + p.get_str());
    }
    dist_tally.run++;
    dist_tally.weighted += weighted();
    dist_tally.models += mw.size();
  }

  void check_atomic(const mpq_class& U) {
    const bool cross = rnd(2);
    const std::string args = std::string(cross ? " --cross" : "") + cnf_arg + as_arg;
    if (U == 0) return bad("atomic", args, "no model");
    const size_t p = pv.size();
    std::vector<size_t> par(p);
    std::vector<char> flip(p, 0);  // relative to the parent
    for (size_t i = 0; i < p; i++) par[i] = i;
    auto find = [&](size_t i) {
      char f = 0;
      while (par[i] != i) { f ^= flip[i]; i = par[i]; }
      return std::make_pair(i, f);
    };
    for (size_t i = 0; i < p; i++)
      for (size_t j = i + 1; j < p; j++) {
        const int u = (int)pv[i], v = (int)pv[j];
        const auto [ri, fi] = find(i);
        const auto [rj, fj] = find(j);
        if (ri == rj) continue;
        char f;
        if (!sat(plus(assume, {u, -v})) && !sat(plus(assume, {-u, v}))) f = 0;
        else if (cross && !sat(plus(assume, {u, v})) && !sat(plus(assume, {-u, -v}))) f = 1;
        else continue;
        par[rj] = ri;
        flip[rj] = (char)(fi ^ fj ^ f);
      }
    std::map<size_t, std::vector<int>> cl;
    for (size_t i = 0; i < p; i++) {
      const auto [r, f] = find(i);
      cl[r].push_back(f ? -(int)pv[i] : (int)pv[i]);
    }
    std::vector<std::vector<int>> sets;
    for (auto& [r, s] : cl) {
      if (s.size() < 2) continue;
      if (s[0] < 0) for (int& l : s) l = -l;
      sets.push_back(s);
    }
    std::sort(sets.begin(), sets.end(), [](const auto& a, const auto& b) { return a[0] < b[0]; });
    std::string want;
    for (const auto& s : sets) want += join(s, " ") + " 0\n";
    same(ok("atomic", args), want, std::string("atomic") + (cross ? " --cross" : ""));
  }

  // t-tuples of projection literals: (uncovered by `samples`, of them satisfiable)
  std::pair<uint64_t, uint64_t> uncovered(const std::vector<std::vector<int>>& samples, uint32_t t) {
    std::vector<std::set<int>> ss;
    for (const auto& s : samples) ss.emplace_back(s.begin(), s.end());
    uint64_t unc = 0, bad_ = 0;
    std::vector<int> tup;
    std::function<void(size_t)> rec = [&](size_t from) {
      if (tup.size() == t) {
        for (uint32_t pol = 0; pol < (1U << t); pol++) {
          std::vector<int> q;
          for (uint32_t i = 0; i < t; i++) q.push_back((pol >> i) & 1 ? -tup[i] : tup[i]);
          bool cov = false;
          for (const auto& s : ss) {
            bool all = true;
            for (int l : q) all &= s.count(l) != 0;
            if (all) { cov = true; break; }
          }
          if (cov) continue;
          unc++;
          std::vector<int> as = assume;
          as.insert(as.end(), q.begin(), q.end());
          if (sat(as)) bad_++;
        }
        return;
      }
      for (size_t i = from; i < pv.size(); i++) {
        tup.push_back((int)pv[i]);
        rec(i + 1);
        tup.pop_back();
      }
    };
    if (t > 0) rec(0);
    return {unc, bad_};
  }

  void check_twise(const mpq_class& U) {
    if (pv.size() > 40) return;
    const uint32_t t = 1 + (uint32_t)rnd(pv.size() <= 12 ? 3 : 2);
    const bool full = rnd(2);
    const std::string sf = tag + "_s.txt", rf = tag + "_r.txt";
    const std::string args = " -t " + std::to_string(t) + " --seed " + std::to_string(rnd(1000)) + " -o " + sf +
                             (full ? " --full" : "") + cnf_arg + as_arg;
    if (U == 0) return bad("twise", args, "no model");
    ok("twise", args);
    const auto ls = model_lines(slurp(sf));
    std::vector<std::vector<int>> samples;
    for (const auto& l : ls) samples.push_back(check_model(l, full, "twise sample"));
    const uint32_t te = std::min<uint32_t>(t, (uint32_t)pv.size());
    if (uncovered(samples, te).second) fail("twise leaves a satisfiable " + std::to_string(t) + "-tuple uncovered");
    auto check = [&](const std::string& file, const std::vector<std::vector<int>>& ss) {
      const auto [unc, b] = uncovered(ss, te);
      const std::string want = std::to_string(ss.size()) + " samples, " + std::to_string(unc) + " uncovered " +
                               std::to_string(te) + "-tuples, " + std::to_string(b) + " of them satisfiable";
      const Res r = q("twise-check", " " + file + " -t " + std::to_string(t) + cnf_arg + as_arg);
      if ((r.code != 0) != (b != 0)) fail("twise-check exit code " + std::to_string(r.code) + " with " +
                                          std::to_string(b) + " satisfiable uncovered tuples");
      same(r.out.substr(0, std::min(r.out.size(), want.size())), want, "twise-check");
    };
    check(sf, samples);
    if (samples.empty()) return;
    std::vector<std::vector<int>> fewer;
    {
      std::ofstream f(rf);
      const size_t drop = rnd(samples.size());
      for (size_t i = 0; i < ls.size(); i++)
        if (i != drop && rnd(4) != 0) { f << ls[i] << "\n"; fewer.push_back(samples[i]); }
    }
    check(rf, fewer);
  }

  void check_stream() {
    const std::string sf = tag + "_stream.txt";
    struct L { std::string line, cmd, args; };
    std::vector<L> ls;
    const std::string qf = tag + "_q.txt";
    for (uint64_t i = 0, k = 1 + rnd(6); i < k; i++) {
      switch (rnd(7)) {
        case 0: ls.push_back({"count" + as_arg, "count", as_arg}); break;
        case 1: ls.push_back({"lits" + as_arg, "lits", as_arg}); break;
        case 2: ls.push_back({"core" + as_arg, "core", as_arg}); break;
        case 3: ls.push_back({"batch " + qf + as_arg, "batch", " " + qf + as_arg}); break;
        case 4: ls.push_back({"enum -n 3" + as_arg, "enum", " -n 3" + as_arg}); break;
        case 5: ls.push_back({"sample -n 2 --seed 7" + as_arg, "sample", " -n 2 --seed 7" + as_arg}); break;
        default: ls.push_back({"bogus", "", ""});
      }
    }
    {
      std::ofstream f(sf);
      for (const auto& l : ls) f << l.line << "\n";
      if (rnd(3) == 0) f << "\nexit\ncount\n";
    }
    std::vector<Res> direct;
    for (const auto& l : ls) direct.push_back(l.cmd.empty() ? Res{1, ""} : q(l.cmd, l.args + cnf_arg));
    last_cmd = bin + " stream " + fin + cnf_arg + (rnd(2) ? " --cache 0" : "") + " < " + sf;
    const Res r = sh(last_cmd + " 2>" + tag + "_err.txt");
    if (r.code != 0) fail("stream exit code " + std::to_string(r.code));
    std::vector<std::string> blocks;
    std::string cur;
    std::istringstream ss(r.out);
    for (std::string line; std::getline(ss, line);) {
      if (line == "c done") { blocks.push_back(cur); cur.clear(); }
      else cur += line + "\n";
    }
    if (!cur.empty() || blocks.size() != ls.size())
      fail("stream gave " + std::to_string(blocks.size()) + " answers to " + std::to_string(ls.size()) + " queries");
    for (size_t i = 0; i < ls.size(); i++) {
      if (direct[i].code == 0) {
        same(blocks[i], direct[i].out, "stream answer to: " + ls[i].line);
        continue;
      }
      const auto p = blocks[i].rfind("c error ", blocks[i].size() >= 2 ? blocks[i].size() - 2 : 0);
      if (p == std::string::npos || (p != 0 && blocks[i][p - 1] != '\n'))
        fail("stream did not report the error of: " + ls[i].line + "\n  got: " + cut(blocks[i]));
    }
  }

  void run() {
    if (!g.defs.defs.empty() && !g.projected) {
      defs_only_cases++;
      return bad("count", "", "defined vars counted over");
    }
    setup();
    if (!pv.empty() && rnd(3) != 0) {
      for (uint64_t i = 0, k = 1 + rnd(3); i < k; i++) assume.push_back(rlit());
      if (rnd(10) == 0) assume.push_back(-assume[0]);
      as_arg = " --assume " + join(assume, ",");
    }
    const mpq_class U = count(ones, assume);
    check_count();
    check_lits();
    check_core(U);
    check_batch();
    const auto models = check_enum(U);
    check_opt(U, models);
    check_sample();
    check_dist();
    check_atomic(U);
    check_twise(U);
    check_stream();
  }
};

}  // namespace

int main(int argc, char** argv) {
  uint64_t num = UINT64_MAX, seed = std::random_device{}();
  const std::string exe = argv[0];
  std::string bdnnf_bin = exe.substr(0, exe.find_last_of('/') + 1) + "bdnnf";
  for (int i = 1; i < argc; i++) {
    const std::string a = argv[i];
    if (a == "--num" && i + 1 < argc) num = std::stoull(argv[++i]);
    else if (a == "--seed" && i + 1 < argc) seed = std::stoull(argv[++i]);
    else if (a == "--bdnnf" && i + 1 < argc) bdnnf_bin = argv[++i];
    else {
      std::cerr << "Usage: bdnnf-query-fuzz [--num N] [--seed S] [--bdnnf PATH]\n";
      return EXIT_FAILURE;
    }
  }
  const char* td = getenv("TMPDIR");
  const std::string tag = std::string(td && *td ? td : "/tmp") + "/query_fuzz_" + std::to_string(getpid());
  std::cout << "bdnnf-query-fuzz: seed " << seed << std::endl;
  uint64_t nodes = 0;
  auto report = [&](uint64_t cases) {
    std::cout << cases << " cases OK, " << nodes << " nodes, " << defs_only_cases
              << " only check that defined vars are refused\n  " << freq_tally.str("literal frequency test", false)
              << "\n  " << dist_tally.str("distribution test", true) << std::endl;
  };
  for (uint64_t t = 0; t < num; t++) {
    const uint64_t s = seed + t;
    std::mt19937_64 rng(s);
    const Gen g = bdnnf_gen::generate(rng);
    Fuzz f(g, rng, s, bdnnf_bin, argv[0], tag);
    bdnnf_gen::write(g, f.fin, rng);
    f.run();
    nodes += g.nodes.size();
    if ((t + 1) % 100 == 0) report(t + 1);
  }
  std::cout << "bdnnf-query-fuzz: ";
  report(num);
  for (const char* sfx : {"_in.bdnnf", ".cnf", "_q.txt", "_obj.txt", "_s.txt", "_r.txt", "_stream.txt", "_err.txt"})
    unlink((tag + sfx).c_str());
  return EXIT_SUCCESS;
}
