// SPDX-License-Identifier: MIT

#include "unicert.hpp"

#include <arjun/arjun.h>

#include <charconv>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>

using namespace GanakInt;

namespace {
constexpr size_t max_line = 1U << 20;

void add_num(std::string& to, const int64_t n) {
  char num[24];
  to.append(num, std::to_chars(num, num + sizeof(num), n).ptr);
}

template <class T> void add_list(std::string& to, const T& xs) {
  to += '[';
  bool first = true;
  for (const auto x : xs) {
    if (!first) to += ',';
    first = false;
    add_num(to, x);
  }
  to += ']';
}

// Sets of variables are numbers: the sum of 2^v
std::string bits(const std::set<int>& vars) {
  mpz_class s;
  for (const int v : vars) mpz_setbit(s.get_mpz_t(), (mp_bitcnt_t)v);
  return "=" + s.get_str();
}

using Num = UniCert::Num;

// As numMul and numAdd of the library: nothing is reduced
Num times(const Num& a, const Num& b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re, a.den * b.den}; }
Num plus(const Num& a, const Num& b) { return {a.re * b.den + b.re * a.den, a.im * b.den + b.im * a.den, a.den * b.den}; }

// To lowest terms. False if it was like that
bool reduce(Num& x) {
  mpz_class g;
  mpz_gcd(g.get_mpz_t(), x.re.get_mpz_t(), x.im.get_mpz_t());
  mpz_gcd(g.get_mpz_t(), g.get_mpz_t(), x.den.get_mpz_t());
  if (g == 1) return false;
  x.re /= g;
  x.im /= g;
  x.den /= g;
  return true;
}

std::string text(const Num& x) { return "[" + x.re.get_str() + "," + x.im.get_str() + "," + x.den.get_str() + "]"; }
}

// Arjun writes the file, through gzip for .gz. Without its UniCert main() refuses --unicert, so these are never called
#ifdef GANAK_UNICERT
static std::FILE* open_file(const std::string& name, const std::string& temp) { return ArjunNS::Arjun::UniCert::open(name, temp); }
static bool close_file(const std::string& name, std::FILE* f) { return ArjunNS::Arjun::UniCert::close(name, f); }
#else
static std::FILE* open_file(const std::string&, const std::string&) { return nullptr; }
static bool close_file(const std::string&, std::FILE* f) { return std::fclose(f) == 0; }
#endif

UniCert::UniCert(const std::string& fname) : name(fname), temp(fname + ".tmp"), clauses(temp + ".clauses"), components(temp + ".components") {
  std::remove(name.c_str());
  f = open_file(name, temp);
  if (!f) fail("cannot write " + temp);
}

void UniCert::begin(std::unique_ptr<Weights> w, std::unique_ptr<Num> fac) {
  weights = std::move(w);
  factor = std::move(fac);
  if (factor && !weights) fail("a factor needs weights");
  std::fputs(factor ? "library scaled input\n" : weights ? "library warjun input\n" : "library arjun input\n", f);
  if (factor) {
    input = call("unscaled", Address{0});
    flush();
  }
}

UniCert::Num UniCert::count() const { return factor ? times(*factor, last_value) : last_value; }

UniCert::~UniCert() {
  if (f) (void)close_file(name, f);
  if (!complete) std::remove(temp.c_str());
}

void UniCert::fail(const std::string& m) const {
  std::cerr << "ERROR: --unicert: " << m << std::endl;
  std::exit(EXIT_FAILURE);
}

// The last entry is -1, the one before it -2, .. , and the checker deletes what is named like this
void UniCert::add(const Entry x) { add_num(lines, x.last ? x.a - next : x.a); }

template <class... T> UniCert::Address UniCert::call(const char* fn, const T&... args) {
  lines += fn;
  ((lines += ' ', add(args)), ...);
  lines += '\n';
  return next++;
}

void UniCert::forget(const std::vector<Address>& xs) {
  if (xs.empty()) return;
  lines += "delete";
  for (const auto x : xs) { lines += ' '; add_num(lines, x); }
  lines += '\n';
}

void UniCert::flush() {
  std::fwrite(lines.data(), 1, lines.size(), f);
  if (std::ferror(f)) fail("cannot write " + temp);
  lines.clear();
}

void UniCert::start(const Start& s) {
  from = s;
  next = s.next;
  if (weights) {
    // The search of the library "weights" decides only shown variables. Without Arjun it counts the input. After Arjun, it counts
    // Arjun's output, where the variables that it may decide are shown, with the weights of the input
    search = s.problem;
    if (s.reduced != -1) {
      if (s.kept == -1) fail("Arjun did not write the clauses of its output");
      const Address g = call("formula", s.problem);
      std::string dec;
      add_list(dec, s.decided);
      search = call("wover", Entry{g, true}, dec, input);
      forget({s.problem});
    } else if (s.determined != -1 || s.shown != s.decided) fail("with weights, the search can decide only shown variables");
    const Address formula = call("wformula", search);
    learnt = call("start", formula);
    index = call("index", learnt);
    const Address w = call("weights", search);
    empty = call("wempty", learnt, bits(s.decided), w);
    forget({formula, w});
    return;
  }
  const Address formula = call("formula", s.problem);
  learnt = call("start", formula);
  index = call("index", learnt);
  const std::string shown = bits(s.shown);
  empty = call("empty", learnt, shown, bits(s.decided));
  det = s.determined == -1 ? call("same", formula, shown) : s.determined;
  forget({formula});
}

// --- the log

int64_t UniCert::learn(const std::vector<int>& cl, const std::vector<int64_t>& hints) {
  const int64_t id = from.num_clauses + (int64_t)clauses.size() + 1;
  if (cl.empty() && empty_clause == 0) empty_clause = id;
  clauses.literals(cl);
  clauses.num(hints.size());
  for (const auto h : hints) clauses.num(h);
  clauses.end_record();
  return id;
}

void UniCert::log(const Side& s) {
  components.literals(s.lits);
  components.literals(s.chosen);
  components.literals(s.free);
  components.num(s.hints.size());
  for (const auto h : s.hints) components.num(h);
  components.num(s.kids.size());
  for (const int k : s.kids) components.num(components.size() - k);
}

int UniCert::log(const std::vector<int>& assumed, const int decision, const Side& yes, const Side* no) {
  const uint64_t i = components.size();
  if (i >= INT32_MAX) fail("too many components");
  components.literals(assumed);
  components.literal(decision);
  log(yes);
  if (no) log(*no);
  components.end_record();
  return (int)i;
}

int UniCert::split(const std::vector<int>& assumed, const int decision, const Side& yes, const Side& no) {
  return log(assumed, decision, yes, &no);
}
int UniCert::imply(const std::vector<int>& assumed, const Side& s) { return log(assumed, 0, s, nullptr); }

void UniCert::read(Spool::Record r, const int i, Component& to) const {
  r.literals(to.assumed);
  to.decision = r.literal();
  for (int b = 0; b < (to.decision == 0 ? 1 : 2); b++) {
    Side& s = to.sides[b];
    s.clear();
    r.literals(s.lits);
    r.literals(s.chosen);
    r.literals(s.free);
    for (uint64_t n = r.num(); n > 0; n--) s.hints.push_back((int64_t)r.num());
    for (uint64_t n = r.num(); n > 0; n--) s.kids.push_back(i - (int)r.num());
  }
}

// --- the end

void UniCert::need_clauses(const Side& s) {
  for (const auto h : s.hints) if (h > from.num_clauses) place[h - from.num_clauses - 1] = 0;
}

void UniCert::write_clauses() {
  const int64_t n = from.num_clauses;
  clauses.backward([&](const uint64_t i, Spool::Record r) {
    if (place[i] == -1) return;
    for (uint64_t k = r.num(); k > 0; k--) (void)r.num();
    for (uint64_t k = r.num(); k > 0; k--) if (const auto h = (int64_t)r.num(); h > n) place[h - n - 1] = 0;
  });
  // The clauses of the problem have the numbers 0 .. n-1 there, those that are learnt the next ones
  auto place_of = [&](const int64_t id) { return id <= n ? id - 1 : place[id - n - 1]; };
  int64_t at = n;
  std::string steps;
  auto write = [&] {
    if (steps.empty()) return;
    learnt = call("learn", Entry{learnt, true}, "[" + steps + "]");
    steps.clear();
    flush();
  };
  std::vector<int> cl;
  std::vector<int64_t> hints;
  clauses.forward([&](const uint64_t i, Spool::Record r) {
    if (place[i] == -1) return;
    r.literals(cl);
    hints.clear();
    for (uint64_t k = r.num(); k > 0; k--) hints.push_back(place_of((int64_t)r.num()));
    place[i] = at++;
    if (!steps.empty()) steps += ',';
    steps += '[';
    add_list(steps, cl);
    steps += ',';
    add_list(steps, hints);
    steps += ']';
    if (steps.size() > max_line) write();
  });
  write();
  if (clauses.failed) fail("cannot use " + temp + ".clauses");
}

UniCert::Entry UniCert::use(const int component) {
  const bool last = --uses[component] == 0;
  if (last && weights) value.erase(component);
  return {address[component], last};
}

void UniCert::products(const Component& c, Entry (&to)[2], Num (&x)[2]) {
  const int sides = c.decision == 0 ? 1 : 2;
  const char* fn = weights ? "wproduct" : "product";
  for (int b = 0; b < sides; b++) {
    const auto& kids = c.sides[b].kids;
    to[b] = {empty};
    x[b] = Num();
    if (weights) for (const int k : kids) x[b] = kids.size() == 1 ? value.at(k) : times(x[b], value.at(k));
    if (kids.size() < 2) continue;
    to[b] = use(kids[0]);
    for (size_t i = 1; i < kids.size(); i++) to[b] = {call(fn, to[b], use(kids[i])), true};
  }
  // These are used in the next line, so after the ones above
  for (int b = 0; b < sides; b++) if (c.sides[b].kids.size() == 1) to[b] = use(c.sides[b].kids[0]);
}

// 1 for a variable that is not shown
const Num& UniCert::weight(const int lit) const {
  static const Num one;
  const int v = std::abs(lit);
  return from.decided.count(v) ? (*weights)[v - 1][lit < 0] : one;
}

// As "factor" of the library: the weights of the literals, and for a free variable the sum of its two
void UniCert::times_side(Num& x, const Side& s) const {
  Num f;
  for (const int l : s.lits) f = times(f, weight(l));
  for (const int v : s.free) if (from.decided.count(v)) f = times(f, plus(weight(v), weight(-v)));
  x = times(x, f);
}

void UniCert::add_side(std::string& to, const Side& s) const {
  to += '[';
  add_list(to, s.lits);
  to += ',';
  add_list(to, s.chosen);
  to += ',';
  add_list(to, s.free);
  to += ",[";
  bool first = true;
  for (const auto h : s.hints) {
    if (!first) to += ',';
    first = false;
    add_num(to, h <= from.num_clauses ? h - 1 : place[h - from.num_clauses - 1]);
  }
  to += "]]";
}

UniCert::Address UniCert::write_component(const Component& c) {
  Entry kids[2];
  Num x[2];
  products(c, kids, x);
  std::string s;
  Address r;
  if (c.decision == 0) {
    std::string assumed;
    add_list(assumed, c.assumed);
    add_side(s, c.sides[0]);
    r = call(weights ? "wimply" : "imply", learnt, index, kids[0], assumed, s);
  } else {
    s = '[';
    add_list(s, c.assumed);
    s += ',';
    add_num(s, c.decision);
    s += ',';
    add_side(s, c.sides[0]);
    s += ',';
    add_side(s, c.sides[1]);
    s += ']';
    r = call(weights ? "wsplit" : "split", learnt, index, kids[0], kids[1], s);
  }
  if (weights) {
    times_side(x[0], c.sides[0]);
    if (c.decision != 0) {
      times_side(x[1], c.sides[1]);
      x[0] = plus(x[0], x[1]);
    }
    if (reduce(x[0])) r = call("wsame", Entry{r, true}, text(x[0]));
    last_value = std::move(x[0]);
  }
  if (lines.size() > max_line) flush();
  return r;
}

// The answer is about the input
void UniCert::end(Address counted) {
  if (weights) {
    // The search may have decided variables that the shown ones determine, with the weights 1 and 1. Then Arjun's steps
    if (from.determined != -1) {
      std::string shown;
      add_list(shown, from.shown);
      counted = call("wreproject", Entry{from.determined, true}, Entry{counted, true}, shown);
    }
    if (from.reduced != -1) counted = call("wmove", Entry{from.reduced, true}, Entry{from.kept, true}, Entry{counted, true}, input);
    // The factor is that of the input, at address 0
    if (factor) (void)call("scaled", Entry{counted, true}, Address{0});
  } else if (from.reduced != -1) (void)call("back", from.reduced, counted);
  flush();
  complete = true;
}

void UniCert::root(const Side& s) {
  uses.assign(components.size(), 0);
  address.assign(components.size(), -1);
  place.assign(clauses.size(), -1);
  for (const int k : s.kids) uses[k]++;
  need_clauses(s);
  Component c;
  components.backward([&](const uint64_t i, const Spool::Record& r) {
    if (uses[i] == 0) return;
    read(r, (int)i, c);
    for (int b = 0; b < (c.decision == 0 ? 1 : 2); b++) {
      for (const int k : c.sides[b].kids) uses[k]++;
      need_clauses(c.sides[b]);
    }
  });
  write_clauses();
  components.forward([&](const uint64_t i, const Spool::Record& r) {
    if (uses[i] == 0) return;
    read(r, (int)i, c);
    address[i] = write_component(c);
    if (weights) value[(int)i] = std::move(last_value);
  });
  if (components.failed) fail("cannot use " + temp + ".components");
  c.assumed.clear();
  c.decision = 0;
  c.sides[0] = s;
  const Address all = write_component(c);
  end(weights ? call("wwhole", Entry{all, true}, search) : call("whole", all, det, from.problem));
}

void UniCert::no_model() {
  if (empty_clause == 0) fail("the search did not finish");
  place.assign(clauses.size(), -1);
  Side s;
  s.hints.push_back(empty_clause);
  need_clauses(s);
  write_clauses();
  if (weights) last_value = Num{0, 0, 1};
  end(call(weights ? "wunsat" : "unsat", learnt, "=" + std::to_string(place[empty_clause - from.num_clauses - 1]), weights ? search : from.problem));
}

void UniCert::finish() {
  if (!complete) fail("the search did not finish");
  complete = false;
  const bool ok = close_file(name, f);
  f = nullptr;
  if (!ok || std::rename(temp.c_str(), name.c_str()) != 0) fail("cannot write " + name);
  complete = true;
}
