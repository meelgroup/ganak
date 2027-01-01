// SPDX-License-Identifier: MIT

#include "unicert.hpp"

#include <arjun/arjun.h>

#include <charconv>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#ifdef _WIN32
#include <io.h>
#else
#include <unistd.h>
#endif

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
}

static bool is_gz(const std::string& name) { return name.size() > 3 && name.compare(name.size() - 3, 3, ".gz") == 0; }

// The temporary file is plain text also for a .gz: a direct route may take its lines back, which a pipe to gzip cannot do
UniCert::UniCert(const std::string& fname) : name(fname), temp(fname + ".tmp"), gz(is_gz(fname)), clauses(temp + ".clauses"), components(temp + ".components") {
  std::remove(name.c_str());
  if (gz) {
    // Fails now if it cannot be compressed at the end
    FILE* z = ArjunNS::Arjun::UniCert::open(name, temp);
    if (!z || !ArjunNS::Arjun::UniCert::close(name, z)) fail("cannot write " + temp + " with gzip");
  }
  f = std::fopen(temp.c_str(), "wb");
  if (!f) fail("cannot write " + temp);
  std::fputs("library arjun input\n", f);
}

UniCert::~UniCert() {
  if (f) std::fclose(f);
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

UniCert::Address UniCert::apply(const char* fn, const std::vector<Arg>& args) {
  lines += fn;
  for (const auto& a : args) {
    lines += ' ';
    if (a.entry >= 0) add_num(lines, a.entry);
    else if (a.entry == -1) lines += a.data;
    else lines += data.at((size_t)(-2 - a.entry));
  }
  lines += '\n';
  if (lines.size() > max_line) flush();
  return next++;
}

UniCert::Address UniCert::literal(const char* type, const std::string& value) {
  // A number needs a mark, so that it is not read as an entry
  std::string text = std::string(type) == "int" ? "=" + value : value;
  size_t at = data.size();
  if (unused.empty()) data.emplace_back();
  else { at = unused.back(); unused.pop_back(); }
  data[at] = std::move(text);
  return -2 - (Address)at;
}

UniCert::Address UniCert::entry(const char* type, const std::string& value) {
  lines += "literal ";
  lines += type;
  lines += ' ';
  lines += value;
  lines += '\n';
  return next++;
}

void UniCert::forget(const std::vector<Address>& xs) {
  bool any = false;
  for (const auto x : xs) {
    if (x >= 0) {
      if (!any) lines += "delete";
      any = true;
      lines += ' ';
      add_num(lines, x);
    } else if (x <= -2) {
      const auto at = (size_t)(-2 - x);
      std::string().swap(data.at(at));
      unused.push_back(at);
    }
  }
  if (any) lines += '\n';
}

void UniCert::flush() {
  std::fwrite(lines.data(), 1, lines.size(), f);
  if (std::ferror(f)) fail("cannot write " + temp);
  lines.clear();
}

UniCert::Mark UniCert::mark() {
  flush();
  const long at = std::ftell(f);
  if (at < 0) fail("cannot use " + temp);
  return {at, next};
}

void UniCert::rewind(const Mark& m) {
  lines.clear();
#ifdef _WIN32
  const bool cut = std::fflush(f) == 0 && _chsize_s(_fileno(f), m.at) == 0;
#else
  const bool cut = std::fflush(f) == 0 && ftruncate(fileno(f), m.at) == 0;
#endif
  if (!cut || std::fseek(f, m.at, SEEK_SET) != 0) fail("cannot use " + temp);
  next = m.next;
  complete = false;
}

void UniCert::start(const Start& s) {
  from = s;
  next = s.next;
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

UniCert::Entry UniCert::use(const int component) { return {address[component], --uses[component] == 0}; }

void UniCert::products(const Component& c, Entry (&to)[2]) {
  const int sides = c.decision == 0 ? 1 : 2;
  for (int b = 0; b < sides; b++) {
    const auto& kids = c.sides[b].kids;
    to[b] = {empty};
    if (kids.size() < 2) continue;
    to[b] = use(kids[0]);
    for (size_t i = 1; i < kids.size(); i++) to[b] = {call("product", to[b], use(kids[i])), true};
  }
  // These are used in the next line, so after the ones above
  for (int b = 0; b < sides; b++) if (c.sides[b].kids.size() == 1) to[b] = use(c.sides[b].kids[0]);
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
  products(c, kids);
  std::string s;
  Address r;
  if (c.decision == 0) {
    std::string assumed;
    add_list(assumed, c.assumed);
    add_side(s, c.sides[0]);
    r = call("imply", learnt, index, kids[0], assumed, s);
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
    r = call("split", learnt, index, kids[0], kids[1], s);
  }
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
  end(call("unsat", learnt, "=" + std::to_string(place[empty_clause - from.num_clauses - 1]), from.problem));
}

void UniCert::finish() {
  if (!complete) fail("the search did not finish");
  complete = false;
  bool ok = std::fflush(f) == 0 && std::ferror(f) == 0;
  ok = std::fclose(f) == 0 && ok;
  f = nullptr;
  if (ok && gz) {
    // Through gzip now, to another temporary file
    const std::string packed = temp + ".gz";
    FILE* in = std::fopen(temp.c_str(), "rb");
    FILE* out = in ? ArjunNS::Arjun::UniCert::open(name, packed) : nullptr;
    ok = in && out;
    std::vector<char> buf(1 << 16);
    while (ok) {
      const size_t n = std::fread(buf.data(), 1, buf.size(), in);
      if (n == 0) break;
      ok = std::fwrite(buf.data(), 1, n, out) == n;
    }
    if (in) { ok = std::ferror(in) == 0 && ok; std::fclose(in); }
    if (out) ok = ArjunNS::Arjun::UniCert::close(name, out) && ok;
    ok = ok && std::rename(packed.c_str(), name.c_str()) == 0;
    if (!ok) std::remove(packed.c_str());
    std::remove(temp.c_str());
  } else ok = ok && std::rename(temp.c_str(), name.c_str()) == 0;
  if (!ok) fail("cannot write " + name);
  complete = true;
}
