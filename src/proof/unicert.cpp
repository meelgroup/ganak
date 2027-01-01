// SPDX-License-Identifier: MIT

#include "unicert.hpp"

#include <arjun/arjun.h>

#include <charconv>
#include <cstdlib>
#include <gmpxx.h>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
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
  header();
}

// The first line has the same length for all libraries, so that it can be written again
void UniCert::header() {
  std::string line = "library " + lib + " input";
  line.resize(8 + max_library + 6, ' ');
  line += '\n';
  std::fwrite(line.data(), 1, line.size(), f);
}

void UniCert::library(const std::string& l) {
  if (l == lib) return;
  if (l.empty() || l.size() > max_library) fail("no name of a library: " + l);
  lib = l;
  flush();
  const bool ok = std::fseek(f, 0, SEEK_SET) == 0 && (header(), std::fseek(f, 0, SEEK_END) == 0);
  if (!ok || std::ferror(f)) fail("cannot write " + temp);
}

UniCert::Address UniCert::set(const std::set<int>& vars) { return entry("int", bits(vars).substr(1)); }
std::string UniCert::set_data(const std::set<int>& vars) { return bits(vars); }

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
  return entry("Problem", p);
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
  return {at, next, lib};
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
  library(m.library);
}

void UniCert::start(const Start& s) {
  from = s;
  has_start = true;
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
void UniCert::end(const Address counted, const bool of_input) {
  if (from.reduced != -1 && !of_input) (void)call("back", from.reduced, counted);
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

// --- Arjun's part, read again

namespace {
// What a list of steps adds to the clauses that it starts from
struct Learnt {
  std::shared_ptr<const Learnt> before;
  std::vector<std::vector<int>> clauses;
};

// The numbers of a text, in its order
bool numbers(const std::string& text, std::vector<int64_t>& to) {
  for (size_t i = 0; i < text.size(); i++) {
    const char c = text[i];
    if (c != '-' && (c < '0' || c > '9')) continue;
    int64_t x = 0;
    const auto r = std::from_chars(text.data() + i, text.data() + text.size(), x);
    if (r.ec != std::errc()) return false;
    to.push_back(x);
    i = (size_t)(r.ptr - text.data()) - 1;
  }
  return true;
}

// A line of a certificate: `ADDRESS := ` is optional, then a word, then arguments. An argument is an entry (a number, or
// -n for the n-th last one), or data: a list in brackets, =number, true or false
struct Line {
  std::string fn;
  std::vector<std::string> args;
  bool parse(const std::string& line, const int64_t k) {
    size_t i = line.find_first_not_of(' ');
    if (i == std::string::npos || line[i] == '#') return true;
    if (line[i] >= '0' && line[i] <= '9') {
      int64_t a = 0;
      const auto r = std::from_chars(line.data() + i, line.data() + line.size(), a);
      i = (size_t)(r.ptr - line.data());
      if (r.ec != std::errc() || a != k || line.compare(i, 4, " := ") != 0) return false;
      i += 4;
    }
    const size_t end = std::min(line.find(' ', i), line.size());
    fn = line.substr(i, end - i);
    int depth = 0;
    std::string arg;
    for (i = end; i <= line.size(); i++) {
      const char c = i < line.size() ? line[i] : ' ';
      if (c == ' ' && depth == 0) {
        if (!arg.empty()) args.push_back(std::move(arg));
        arg.clear();
        continue;
      }
      if (c == '[') depth++;
      if (c == ']') depth--;
      arg += c;
    }
    return depth == 0 && !fn.empty();
  }
  [[nodiscard]] static bool is_data(const std::string& arg) { return arg[0] == '[' || arg[0] == '=' || arg[0] == 't' || arg[0] == 'f'; }
  // The entry that argument i names, -1: it is none
  [[nodiscard]] int64_t entry(const size_t i, const int64_t k) const {
    if (i >= args.size() || is_data(args[i])) return -1;
    int64_t a = 0;
    const auto r = std::from_chars(args[i].data(), args[i].data() + args[i].size(), a);
    if (r.ec != std::errc() || r.ptr != args[i].data() + args[i].size()) return -1;
    return a < 0 ? k + a : a;
  }
};
}

std::optional<std::vector<std::vector<int>>> UniCert::search_clauses(const std::vector<std::vector<int>>& input) {
  if (!has_start) return std::nullopt;
  flush();
  if (std::fflush(f) != 0) fail("cannot write " + temp);
  std::ifstream in(temp, std::ios::binary);
  if (!in) return std::nullopt;

  std::set<Address> problems = {0};              // those with the formula of the input, which is entry 0
  std::set<Address> reductions;                  // to such a problem
  std::set<Address> formulas;                    // that of the input
  std::map<Address, std::shared_ptr<const Learnt>> implied;  // from a start of the formula of the input
  std::map<Address, std::string> lists;          // data that is an entry, as it is written
  std::string line;
  std::getline(in, line);
  Address k = 1;                                 // of what the next line makes
  while (std::getline(in, line)) {
    Line l;
    if (!l.parse(line, k)) return std::nullopt;
    if (l.fn.empty()) continue;
    // Data: the text of an entry, or what the call has
    auto data = [&](const size_t i) -> const std::string* {
      if (i >= l.args.size()) return nullptr;
      if (Line::is_data(l.args[i])) return &l.args[i];
      const auto it = lists.find(l.entry(i, k));
      return it == lists.end() ? nullptr : &it->second;
    };
    auto gone = [&](const Address a) { implied.erase(a); lists.erase(a); };
    if (l.fn == "delete") {
      for (size_t i = 0; i < l.args.size(); i++) gone(l.entry(i, k));
      continue;
    }
    const Address a = k++;
    const Address first = l.entry(0, a), second = l.entry(1, a);
    if (l.fn == "literal" || l.fn == "list(int)" || l.fn == "list(Rup)") {
      // `literal TYPE VALUE`, or without the word
      const size_t value = l.fn == "literal" ? 1 : 0;
      if (value < l.args.size()) lists[a] = l.args[value];
    } else if (l.fn == "formula") {
      if (l.args.size() == 1 && problems.count(first)) formulas.insert(a);
    } else if (l.fn == "reproject" || l.fn == "flips") {
      if (l.args.size() >= 2 && problems.count(second)) reductions.insert(a);
    } else if (l.fn == "left") {
      if (l.args.size() == 1 && reductions.count(first)) problems.insert(a);
    } else if (l.fn == "start") {
      if (l.args.size() == 1 && formulas.count(first)) implied[a] = std::make_shared<Learnt>();
    } else if (l.fn == "learn") {
      if (l.args.size() != 2) return std::nullopt;
      const auto from_it = implied.find(first);
      if (from_it != implied.end()) {
        const std::string* steps = data(1);
        if (!steps) return std::nullopt;
        auto more = std::make_shared<Learnt>();
        more->before = from_it->second;
        // [[clause, hints], ..]: the clauses are at depth 3, and the first list of their step
        int depth = 0;
        bool in_clause = false, clause_done = false;
        for (size_t i = 0; i < steps->size(); i++) {
          const char c = (*steps)[i];
          if (c == '[') {
            depth++;
            if (depth == 2) clause_done = false;
            if (depth == 3 && !clause_done) { in_clause = true; more->clauses.emplace_back(); }
          } else if (c == ']') {
            if (depth == 3 && in_clause) { in_clause = false; clause_done = true; }
            depth--;
          } else if (in_clause && (c == '-' || (c >= '0' && c <= '9'))) {
            int lit = 0;
            const auto r = std::from_chars(steps->data() + i, steps->data() + steps->size(), lit);
            if (r.ec != std::errc()) return std::nullopt;
            more->clauses.back().push_back(lit);
            i = (size_t)(r.ptr - steps->data()) - 1;
          }
        }
        implied[a] = std::move(more);
      }
    } else if (l.fn == "pick" && a == from.problem) {
      if (l.args.size() != 3) return std::nullopt;
      const auto of = implied.find(first);
      const std::string* ids = data(1);
      if (of == implied.end() || !ids) return std::nullopt;
      // The clauses of the input, then what was learnt, in that order
      std::vector<const Learnt*> parts;
      for (const Learnt* p = of->second.get(); p; p = p->before.get()) parts.push_back(p);
      std::vector<const std::vector<int>*> all;
      for (const auto& c : input) all.push_back(&c);
      for (auto it = parts.rbegin(); it != parts.rend(); ++it) for (const auto& c : (*it)->clauses) all.push_back(&c);
      std::vector<int64_t> places;
      if (!numbers(*ids, places)) return std::nullopt;
      std::vector<std::vector<int>> cls;
      for (const auto id : places) {
        if (id < 0 || (size_t)id >= all.size()) return std::nullopt;
        cls.push_back(*all[id]);
      }
      if ((int64_t)cls.size() != from.num_clauses) return std::nullopt;
      return cls;
    }
    // An entry that was named from its end is not there after the line
    for (size_t i = 0; i < l.args.size(); i++) if (!Line::is_data(l.args[i]) && l.args[i][0] == '-') gone(l.entry(i, a));
  }
  return std::nullopt;
}
