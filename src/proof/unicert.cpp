// SPDX-License-Identifier: MIT

#include "unicert.hpp"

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
  return s.get_str();
}
}

UniCert::UniCert(const std::string& fname) : name(fname), temp(fname + ".tmp"), clauses(temp + ".clauses"), components(temp + ".components") {
  std::remove(name.c_str());
  f = std::fopen(temp.c_str(), "wb");
  if (!f) fail("cannot write " + temp);
  std::fputs("library arjun\n", f);
}

UniCert::~UniCert() {
  if (f) std::fclose(f);
  if (!complete) std::remove(temp.c_str());
}

void UniCert::fail(const std::string& m) const {
  std::cerr << "ERROR: --unicert: " << m << std::endl;
  std::exit(EXIT_FAILURE);
}

template <class... T> UniCert::Address UniCert::call(const char* fn, const T... args) {
  add_num(lines, next);
  lines += " := ";
  lines += fn;
  ((lines += ' ', add_num(lines, args)), ...);
  lines += '\n';
  return next++;
}

UniCert::Address UniCert::literal(const char* type, const std::string& value) {
  add_num(lines, next);
  lines += " := literal ";
  lines += type;
  lines += ' ';
  lines += value;
  lines += '\n';
  return next++;
}

void UniCert::forget(const std::vector<Address>& xs) {
  if (xs.empty()) return;
  lines += "delete";
  for (const auto x : xs) { lines += ' '; add_num(lines, x); }
  lines += '\n';
}

UniCert::Address UniCert::problem(const uint32_t nvars, const std::vector<std::vector<int>>& cls, const std::set<int>& shown) {
  std::string p = "[[";
  add_num(p, nvars);
  p += ",[";
  for (size_t i = 0; i < cls.size(); i++) {
    if (i > 0) p += ',';
    add_list(p, cls[i]);
  }
  p += "]],";
  add_list(p, shown);
  p += ']';
  return literal("Problem", p);
}

void UniCert::flush() {
  std::fwrite(lines.data(), 1, lines.size(), f);
  if (std::ferror(f)) fail("cannot write " + temp);
  lines.clear();
}

void UniCert::start(const Start& s) {
  from = s;
  next = s.next;
  const Address formula = call("formula", s.problem);
  learnt = call("start", formula);
  index = call("index", learnt);
  const Address shown = literal("int", bits(s.shown)), decided = literal("int", bits(s.decided));
  empty = call("empty", learnt, shown, decided);
  det = s.determined == -1 ? call("same", formula, shown) : s.determined;
  forget({formula, shown, decided});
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
    const Address x = literal("list(Rup)", "[" + steps + "]");
    const Address d = call("learn", learnt, x);
    forget({learnt, x});
    learnt = d;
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

UniCert::Address UniCert::product(const std::vector<int>& kids, std::vector<Address>& made) {
  if (kids.empty()) return empty;
  Address x = address[kids[0]];
  for (size_t i = 1; i < kids.size(); i++) {
    x = call("product", x, address[kids[i]]);
    made.push_back(x);
  }
  return x;
}

void UniCert::add_side(const Side& s) {
  lines += '[';
  add_list(lines, s.lits);
  lines += ',';
  add_list(lines, s.chosen);
  lines += ',';
  add_list(lines, s.free);
  lines += ",[";
  bool first = true;
  for (const auto h : s.hints) {
    if (!first) lines += ',';
    first = false;
    add_num(lines, h <= from.num_clauses ? h - 1 : place[h - from.num_clauses - 1]);
  }
  lines += "]]";
}

UniCert::Address UniCert::write_component(const Component& c) {
  std::vector<Address> done;
  const Address p = product(c.sides[0].kids, done);
  Address r;
  if (c.decision == 0) {
    std::string a;
    add_list(a, c.assumed);
    const Address x = literal("list(int)", a), y = next++;
    add_num(lines, y);
    lines += " := literal Branch ";
    add_side(c.sides[0]);
    lines += '\n';
    r = call("imply", learnt, index, p, x, y);
    done.push_back(x);
    done.push_back(y);
  } else {
    const Address q = product(c.sides[1].kids, done), s = next++;
    add_num(lines, s);
    lines += " := literal Split [";
    add_list(lines, c.assumed);
    lines += ',';
    add_num(lines, c.decision);
    lines += ',';
    add_side(c.sides[0]);
    lines += ',';
    add_side(c.sides[1]);
    lines += "]\n";
    r = call("split", learnt, index, p, q, s);
    done.push_back(s);
  }
  for (int b = 0; b < (c.decision == 0 ? 1 : 2); b++)
    for (const int k : c.sides[b].kids) if (--uses[k] == 0) done.push_back(address[k]);
  forget(done);
  if (lines.size() > max_line) flush();
  return r;
}

// The answer is about the input
void UniCert::end(const Address counted) {
  if (from.reduced != -1) (void)call("back", from.reduced, counted);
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
  });
  if (components.failed) fail("cannot use " + temp + ".components");
  c.assumed.clear();
  c.decision = 0;
  c.sides[0] = s;
  end(call("whole", write_component(c), det, from.problem));
}

void UniCert::no_model() {
  if (empty_clause == 0) fail("the search did not finish");
  place.assign(clauses.size(), -1);
  Side s;
  s.hints.push_back(empty_clause);
  need_clauses(s);
  write_clauses();
  const Address i = literal("int", std::to_string(place[empty_clause - from.num_clauses - 1]));
  end(call("unsat", learnt, i, from.problem));
}

void UniCert::finish() {
  if (!complete) fail("the search did not finish");
  complete = false;
  const bool ok = std::ferror(f) == 0 && std::fclose(f) == 0;
  f = nullptr;
  if (!ok || std::rename(temp.c_str(), name.c_str()) != 0) fail("cannot write " + name);
  complete = true;
}
