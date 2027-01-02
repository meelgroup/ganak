// SPDX-License-Identifier: MIT

#include "unicert.hpp"

#include <arjun/arjun.h>
#include <cryptominisat5/cryptominisat.h>

#include <algorithm>
#include <charconv>
#include <iterator>
#include <cstdlib>
#include <gmpxx.h>
#include <cstring>
#include <iostream>
#include <unordered_map>

using namespace GanakInt;

namespace {
void normalize(std::vector<uint32_t>& xs) {
  std::sort(xs.begin(), xs.end());
  xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
}
bool in_sorted(const std::vector<uint32_t>& xs, const int32_t x) { return x >= 0 && std::binary_search(xs.begin(), xs.end(), (uint32_t)x); }
}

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
  std::fputs("library bce input\n", f);
}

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

namespace {
// The numbers of a list such as [[1,-2],[3]], in order, and where each list at depth `depth` ends (ends[i]: the count so far)
void parse_ints(const std::string& t, size_t& i, std::vector<int64_t>& out) {
  while (i < t.size() && (t[i] == '-' || (t[i] >= '0' && t[i] <= '9'))) {
    int64_t x = 0;
    const bool neg = t[i] == '-';
    if (neg) i++;
    while (i < t.size() && t[i] >= '0' && t[i] <= '9') x = 10 * x + (t[i++] - '0');
    out.push_back(neg ? -x : x);
    if (i < t.size() && t[i] == ',') i++;
    else break;
  }
}
// [[clause,[hints]],...]: the clauses
bool parse_steps(const std::string& t, std::vector<std::vector<int>>& to) {
  size_t i = 0;
  if (t.empty() || t[i++] != '[') return false;
  std::vector<int64_t> xs;
  while (i < t.size() && t[i] == '[') {
    i++;
    if (i >= t.size() || t[i++] != '[') return false;
    xs.clear();
    parse_ints(t, i, xs);
    if (i >= t.size() || t[i++] != ']') return false;
    to.emplace_back(xs.begin(), xs.end());
    while (i < t.size() && t[i] != ']') i++;  // the hints
    i += 2;                                    // "]]"
    if (i < t.size() && t[i] == ',') i++;
  }
  return i < t.size() && t[i] == ']';
}
bool parse_list(const std::string& t, std::vector<int64_t>& to) {
  size_t i = 0;
  if (t.empty() || t[i++] != '[') return false;
  parse_ints(t, i, to);
  return i < t.size() && t[i] == ']';
}
}

bool UniCert::take_arjun_part(std::FILE* part, const std::vector<std::vector<int>>& input, const int64_t problem_at, const int nvars) {
  std::rewind(part);
  // Of each address that matters here: what it is
  struct Def { int kind = 0; int64_t from = -1; std::vector<std::vector<int>> cls; std::vector<int64_t> places; };
  std::unordered_map<int64_t, Def> what;  // kind 1: formula, 2: start, 3: learn, 4: pick
  std::string line;
  std::vector<char> buf(1 << 16);
  int64_t at = 1;
  bool ok = true;
  auto handle = [&] {
    if (line.empty() || line.starts_with("library") || line.starts_with("delete")) return;
    size_t i = 0;
    if (const auto eq = line.find(" := "); eq != std::string::npos && eq < 24) {
      at = std::stoll(line.substr(0, eq));
      i = eq + 4;
    }
    const int64_t here = at++;
    std::vector<std::string> args;
    for (size_t j = i; j <= line.size(); j++) if (j == line.size() || line[j] == ' ') {
      args.push_back(line.substr(i, j - i));
      i = j + 1;
    }
    if (args.empty()) return;
    auto at_of = [&](const std::string& a) { const int64_t x = std::stoll(a); return x < 0 ? here + x : x; };
    Def e;
    if (args[0] == "formula" && args.size() == 2) e = {1, at_of(args[1]), {}, {}};
    else if (args[0] == "start" && args.size() == 2) e = {2, at_of(args[1]), {}, {}};
    else if (args[0] == "learn" && args.size() == 3) {
      e = {3, at_of(args[1]), {}, {}};
      ok &= parse_steps(args[2], e.cls);
    } else if (args[0] == "pick" && args.size() == 4) {
      e = {4, at_of(args[1]), {}, {}};
      ok &= parse_list(args[2], e.places);
    } else return;
    what[here] = std::move(e);
  };
  while (std::fgets(buf.data(), (int)buf.size(), part)) {
    const size_t len = std::strlen(buf.data());
    std::fwrite(buf.data(), 1, len, f);
    line.append(buf.data(), len);
    if (len > 0 && buf[len - 1] == '\n') {
      line.pop_back();
      handle();
      line.clear();
    }
  }
  handle();
  if (std::ferror(part) || std::ferror(f)) fail("cannot copy Arjun's part");
  std::fclose(part);
  // The problem: the input, or clauses picked from clauses that follow from it
  problem.clear();
  problem_vars = 0;
  if (!ok) return false;
  std::vector<std::vector<int>> cls;
  if (problem_at == 0) cls = input;
  else {
    const auto p = what.find(problem_at);
    if (p == what.end() || p->second.kind != 4) return false;
    std::vector<const Def*> chain;
    int64_t d = p->second.from;
    for (;;) {
      const auto it = what.find(d);
      if (it == what.end()) return false;
      if (it->second.kind == 3) { chain.push_back(&it->second); d = it->second.from; continue; }
      if (it->second.kind != 2) return false;
      const auto fo = what.find(it->second.from);
      if (fo == what.end() || fo->second.kind != 1 || fo->second.from != 0) return false;
      break;
    }
    std::vector<std::vector<int>> all = input;
    for (auto c = chain.rbegin(); c != chain.rend(); ++c) all.insert(all.end(), (*c)->cls.begin(), (*c)->cls.end());
    for (const int64_t k : p->second.places) {
      if (k < 0 || k >= (int64_t)all.size()) return false;
      cls.push_back(all[k]);
    }
  }
  set_formula(std::move(cls), nvars);
  return true;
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
  components.literals(s.pre_free);
  components.num(s.pre_backs.size());
  for (const auto& b : s.pre_backs) {
    components.num((uint64_t)(b.clause + 1));
    components.literal(b.lit);
    components.num(b.seq * 2 + b.sat);
    components.num(b.falses);
    components.num(b.sat_partners.size());
    for (const auto& [x, k] : b.sat_partners) { components.num((uint64_t)x); components.num((uint64_t)k); }
  }
}

int UniCert::log(const std::vector<int>& assumed, const int decision, const Side& yes, const Side* no) {
  const uint64_t i = components.size();
  if (i >= INT32_MAX) fail("too many components");
  components.num(0);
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

int UniCert::unblock(const int component, const std::vector<Back>& backs) {
  const uint64_t i = components.size();
  if (i >= INT32_MAX) fail("too many components");
  components.num(2 * (i - component));
  components.num(backs.size());
  for (const auto& b : backs) {
    components.num((uint64_t)(b.clause + 1));
    components.literal(b.lit);
    components.num(b.seq * 2 + b.sat);
    components.num(b.falses);
    components.num(b.sat_partners.size());
    for (const auto& [x, k] : b.sat_partners) { components.num((uint64_t)x); components.num((uint64_t)k); }
  }
  components.end_record();
  return (int)i;
}

int UniCert::weaken(const int component, const std::vector<int>& assumed, const std::vector<int>& inside, const std::vector<int>& old,
                    const std::vector<int>& blocked) {
  const uint64_t i = components.size();
  if (i >= INT32_MAX) fail("too many components");
  components.num(2 * (i - component) + 1);
  components.literals(assumed);
  components.literals(inside);
  components.literals(old);
  components.literals(blocked);
  components.end_record();
  holes_logged++;
  return (int)i;
}

void UniCert::read(Spool::Record r, const int i, Component& to) const {
  to.backs.clear();
  to.weakened = false;
  if (const uint64_t w = r.num(); w != 0) {
    to.inner = i - (int)(w >> 1);
    if (w & 1) {
      to.weakened = true;
      r.literals(to.assumed);
      r.literals(to.inside);
      r.literals(to.old);
      r.literals(to.blocked);
      return;
    }
    for (uint64_t n = r.num(); n > 0; n--) {
      Back b;
      b.clause = (int64_t)r.num() - 1;
      b.lit = r.literal();
      b.seq = r.num();
      b.sat = b.seq & 1;
      b.seq >>= 1;
      b.falses = r.num();
      for (uint64_t k = r.num(); k > 0; k--) { const auto x = (int64_t)r.num(); b.sat_partners.push_back({x, (int)r.num()}); }
      to.backs.push_back(b);
    }
    return;
  }
  to.inner = -1;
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
    r.literals(s.pre_free);
    for (uint64_t n = r.num(); n > 0; n--) {
      Back x;
      x.clause = (int64_t)r.num() - 1;
      x.lit = r.literal();
      x.seq = r.num();
      x.sat = x.seq & 1;
      x.seq >>= 1;
      x.falses = r.num();
      for (uint64_t k = r.num(); k > 0; k--) { const auto y = (int64_t)r.num(); x.sat_partners.push_back({y, (int)r.num()}); }
      s.pre_backs.push_back(x);
    }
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

UniCert::Entry UniCert::use(int component) {
  while (alias[component] != -1) component = alias[component];
  return {address[component], --uses[component] == 0};
}

void UniCert::products(const Component& c, Entry (&to)[2], Sets (&got)[2]) {
  const int sides = c.decision == 0 ? 1 : 2;
  for (int b = 0; b < sides; b++) {
    const auto& kids = c.sides[b].kids;
    const bool pre = !c.sides[b].pre_backs.empty();
    to[b] = {empty};
    if (kids.size() < 2 && !(pre && kids.size() == 1)) {
      if (pre) pre_stage(c.sides[b], to[b], got[b]);
      continue;
    }
    to[b] = use(kids[0]);
    for (size_t i = 1; i < kids.size(); i++) to[b] = {call("product", to[b], use(kids[i])), true};
    if (pre) pre_stage(c.sides[b], to[b], got[b]);
    else if (with_sets && !got[b].pending.empty()) {
      // What could not go back in one child may need a variable of another one. Here, before the literals of the side come in,
      // the clauses that they make true are not in the way yet
      const std::string arg = backs_of({}, got[b]);
      if (!arg.empty()) {
        to[b] = {call("unblock", index, to[b], arg), true};
        unblock_lines++;
      }
    }
  }
  // These are used in the next line, so after the ones above
  for (int b = 0; b < sides; b++) if (c.sides[b].kids.size() == 1 && c.sides[b].pre_backs.empty()) to[b] = use(c.sides[b].kids[0]);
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

// The free variables of a side with pre_backs alone first, where no clause of the children is in the way. Those that need a
// variable of the children go back after the product with them, kid
void UniCert::pre_stage(const Side& side, Entry& kid, Sets& got) {
  std::string arg = "[[],[],";
  add_list(arg, side.pre_free);
  arg += ",[]]";
  Address p = call("imply", learnt, index, empty, "[]", arg);
  Sets alone;
  const int n = problem_vars;
  for (const int v : side.pre_free) if (v > 0 && v <= n && dense_var[v] >= 0) alone.vars.push_back((uint32_t)dense_var[v]);
  normalize(alone.vars);
  bool joined = false;
  std::string backs, item;
  auto flush_backs = [&] {
    if (backs.empty()) return;
    p = call("unblock", index, Entry{p, true}, backs + "]");
    unblock_lines++;
    backs.clear();
  };
  auto join = [&] {
    flush_backs();
    if (side.kids.empty()) return;
    p = call("product", Entry{p, true}, kid);
    alone.cls.insert(alone.cls.end(), got.cls.begin(), got.cls.end());
    alone.vars.insert(alone.vars.end(), got.vars.begin(), got.vars.end());
    for (const auto& [k, v] : got.went) alone.went[k] = v;
    normalize(alone.cls);
    normalize(alone.vars);
    joined = true;
  };
  // Those that need the children go back after the product with them
  std::vector<Back> later;
  for (int phase = 0; phase < 2; phase++) {
    if (phase == 1) {
      // with those that the children could not take back
      later.insert(later.end(), got.pending.begin(), got.pending.end());
      got.pending.clear();
      if (later.empty()) break;
      join();
    }
    std::vector<Back> these = phase == 0 ? side.pre_backs : later;
    std::stable_sort(these.begin(), these.end(), [](const Back& x, const Back& y) { return x.seq > y.seq; });
    requeued.clear();
    std::vector<Back> again;
    for (size_t i = 0; i < these.size(); i++) {
      const Back x = these[i];
      again.clear();
      const int r = try_back(x, alone, item, &again);
      if (r == 0 && !again.empty()) {
        these.insert(these.end(), again.begin(), again.end());
        std::stable_sort(these.begin() + (ptrdiff_t)i + 1, these.end(), [](const Back& a, const Back& b) { return a.seq > b.seq; });
      }
      if (r == 1) { backs_present++; continue; }
      if (r == 2) {
        if (phase == 0) { later.push_back(x); continue; }
        backs_failed++; pre_failed++; alone.pending.push_back(x); failed_cls.insert(x.clause); continue;
      }
      backs += backs.empty() ? "[" : ",";
      backs += item;
      backs_written++;
    }
  }
  if (!joined) join();
  flush_backs();
  alone.assumed = std::move(got.assumed);
  alone.pending.insert(alone.pending.end(), got.pending.begin(), got.pending.end());
  got = std::move(alone);
  kid = {p, true};
}

// Clauses that the children could not take back may need the free or chosen variables of the side. These come in first, in
// their own imply, where the literals of the side do not make other clauses true yet. They leave the side
void UniCert::stage(Side& side, Entry& kid, Sets& got) {
  auto step = [&](std::vector<int>& chosen, std::vector<int>& free) {
    std::string assumed, arg = "[[],";
    add_list(assumed, got.assumed);
    add_list(arg, chosen);
    arg += ',';
    add_list(arg, free);
    arg += ",[]]";
    kid = {call("imply", learnt, index, kid, assumed, arg), true};
    Side t;
    t.chosen = chosen;
    t.free = free;
    add_side(t, got);
    chosen.clear();
    free.clear();
    const std::string a = backs_of({}, got);
    if (!a.empty()) {
      kid = {call("unblock", index, kid, a), true};
      unblock_lines++;
    }
  };
  std::vector<int> none;
  if (!got.pending.empty() && !side.free.empty()) step(none, side.free);
  if (!got.pending.empty() && !side.chosen.empty()) step(side.chosen, none);
}

UniCert::Address UniCert::write_component(const Component& orig, Sets* out) {
  Entry kids[2];
  const int sides = orig.decision == 0 ? 1 : 2;
  Sets got[2];
  if (out) for (int b = 0; b < sides; b++) for (const int k : orig.sides[b].kids) take(k, got[b]);
  products(orig, kids, got);
  Component staged;
  const bool any = out && (!got[0].pending.empty() || (sides == 2 && !got[1].pending.empty()));
  if (any) {
    staged = orig;
    for (int b = 0; b < sides; b++) stage(staged.sides[b], kids[b], got[b]);
  }
  const Component& c = any ? staged : orig;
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
  if (out) {
    for (int b = 0; b < sides; b++) add_side(orig.sides[b], got[b]);
    *out = std::move(got[0]);
    if (sides == 2) {
      std::vector<uint32_t> both;
      std::set_intersection(out->cls.begin(), out->cls.end(), got[1].cls.begin(), got[1].cls.end(), std::back_inserter(both));
      out->cls = std::move(both);
    }
    out->assumed = c.assumed;
    if (sides == 2) out->pending.insert(out->pending.end(), got[1].pending.begin(), got[1].pending.end());
    if (sides == 2) for (const auto& [k, v] : got[1].went) out->went[k] = v;
    // Above the literals of the sides, the trail is shorter than when they were recorded
    for (auto& b : out->pending) b.fresh = false;
    // What could not go back below
    if (!out->pending.empty()) {
      const std::string arg = backs_of({}, *out);
      if (!arg.empty()) {
        r = call("unblock", index, Entry{r, true}, arg);
        unblock_lines++;
      }
    }
  }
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
  alias.assign(components.size(), -1);
  place.assign(clauses.size(), -1);
  for (const int k : s.kids) uses[k]++;
  need_clauses(s);
  Component c;
  std::vector<std::vector<Back>> all_backs;
  std::vector<int> weak;  // the weakened components that are used
  if (!s.pre_backs.empty()) all_backs.push_back(s.pre_backs);
  components.backward([&](const uint64_t i, const Spool::Record& r) {
    if (uses[i] == 0) return;
    read(r, (int)i, c);
    if (c.inner >= 0) {
      uses[c.inner]++;
      if (c.weakened) weak.push_back((int)i);
      else all_backs.push_back(c.backs);
      return;
    }
    for (int b = 0; b < (c.decision == 0 ? 1 : 2); b++) {
      for (const int k : c.sides[b].kids) uses[k]++;
      need_clauses(c.sides[b]);
      if (!c.sides[b].pre_backs.empty()) all_backs.push_back(c.sides[b].pre_backs);
    }
  });
  // Without a witness for each, there is no certificate
  if (!weak.empty() && !find_witnesses(weak)) return;
  write_clauses();
  with_sets = !all_backs.empty();
  if (with_sets) prepare_sets(all_backs);
  all_backs.clear();
  components.forward([&](const uint64_t i, const Spool::Record& r) {
    if (uses[i] == 0) return;
    read(r, (int)i, c);
    if (c.inner >= 0 && c.weakened) {
      std::string a, in, w;
      add_list(a, c.assumed);
      add_list(in, c.inside);
      add_list(w, witness_of.at((int)i));
      std::string bs = "[";
      {
        std::set<int64_t> seen;
        for (size_t k = 0; k + 1 < c.blocked.size(); k += 2) {
          const auto& pc = problem[c.blocked[k]];
          if (!seen.insert(c.blocked[k]).second) continue;
          if (bs.size() > 1) bs += ',';
          bs += '[';
          add_num(bs, c.blocked[k]);
          bs += ',';
          add_num(bs, std::find(pc.begin(), pc.end(), c.blocked[k + 1]) - pc.begin());
          bs += ']';
        }
      }
      bs += ']';
      address[i] = call("weaken", use(c.inner), a, in, w, bs);
      holes_written++;
      if (lines.size() > max_line) flush();
      if (with_sets) {
        Sets st;
        take(c.inner, st);
        st.assumed = c.assumed;
        sets[i] = std::move(st);
      }
      return;
    }
    if (c.inner >= 0) {
      Sets st;
      take(c.inner, st);
      std::string arg = backs_of(c.backs, st);
      if (arg.empty()) {
        int in = c.inner;
        while (alias[in] != -1) in = alias[in];
        alias[i] = in;
        uses[in] += uses[i] - 1;
        address[i] = address[in];
      } else {
        address[i] = call("unblock", index, use(c.inner), arg);
        unblock_lines++;
        if (lines.size() > max_line) flush();
      }
      sets[i] = std::move(st);
      return;
    }
    address[i] = write_component(c, with_sets ? &sets[i] : nullptr);
  });
  if (components.failed) fail("cannot use " + temp + ".components");
  c.inner = -1;
  c.assumed.clear();
  c.decision = 0;
  c.sides[0] = s;
  Sets st;
  const Address r = write_component(c, with_sets ? &st : nullptr);
  if (with_sets) {
    // Each clause that BCE saw has to be there, else whole() refuses
    auto tautology = [](const std::vector<int>& cl) {
      for (size_t i = 0; i < cl.size(); i++) for (size_t k = 0; k < i; k++) if (cl[i] == -cl[k]) return true;
      return false;
    };
    for (uint32_t d = 0; d < original.size(); d++)
      if (!std::binary_search(st.cls.begin(), st.cls.end(), d) && !tautology(problem[original[d]])) {
        missing++;
        missing_cls.push_back(original[d]);
      }
  }
  end(call("whole", r, det, from.problem));
}

// --- the sets of unblock()

void UniCert::prepare_sets(const std::vector<std::vector<Back>>& all) {
  const int n = problem_vars;
  std::vector<char> in(problem.size(), 0), negated(2 * (size_t)n + 1, 0);
  for (const auto& bs : all) for (const auto& b : bs) {
    if (b.clause < 0 || b.clause >= (int64_t)problem.size() || std::abs(b.lit) > n || b.lit == 0) continue;
    in[b.clause] = 1;
    negated[n - b.lit] = 1;
  }
  for (size_t i = 0; i < problem.size(); i++) for (const int l : problem[i]) if (negated[n + l]) in[i] = 1;
  dense_cl.assign(problem.size(), -1);
  dense_var.assign((size_t)n + 1, -1);
  occ.assign(2 * (size_t)n + 1, {});
  original.clear();
  uint32_t nc = 0, nv = 0;
  for (size_t i = 0; i < problem.size(); i++) {
    if (!in[i]) continue;
    dense_cl[i] = (int32_t)nc;
    original.push_back((uint32_t)i);
    for (const int l : problem[i]) {
      if (occ[n + l].empty() || occ[n + l].back() != nc) occ[n + l].push_back(nc);
      if (dense_var[std::abs(l)] == -1) dense_var[std::abs(l)] = (int32_t)nv++;
    }
    nc++;
  }
  opt.clear();
  opt.insert(from.decided.begin(), from.decided.end());
  sets.assign(components.size(), {});
  left = uses;
}


void UniCert::take(int component, Sets& to) {
  const Sets& from_sets = sets[component];
  to.cls.insert(to.cls.end(), from_sets.cls.begin(), from_sets.cls.end());
  to.vars.insert(to.vars.end(), from_sets.vars.begin(), from_sets.vars.end());
  to.assumed.insert(to.assumed.end(), from_sets.assumed.begin(), from_sets.assumed.end());
  to.pending.insert(to.pending.end(), from_sets.pending.begin(), from_sets.pending.end());
  for (const auto& [k, v] : from_sets.went) to.went[k] = v;
  if (--left[component] == 0) sets[component] = Sets();
  normalize(to.cls);
  normalize(to.vars);
}

// What the literals of a side add to its children
void UniCert::add_side(const Side& s, Sets& to) {
  const int n = problem_vars;
  auto lit = [&](const int l) {
    if (std::abs(l) > n || l == 0) return;
    to.cls.insert(to.cls.end(), occ[n + l].begin(), occ[n + l].end());
    if (dense_var[std::abs(l)] >= 0) to.vars.push_back((uint32_t)dense_var[std::abs(l)]);
  };
  for (const int l : s.lits) lit(l);
  for (const int l : s.chosen) lit(l);
  for (const int v : s.free) if (v > 0 && v <= n && dense_var[v] >= 0) to.vars.push_back((uint32_t)dense_var[v]);
  normalize(to.cls);
  normalize(to.vars);
}

int UniCert::try_back(const Back& b, Sets& st, std::string& item, std::vector<Back>* requeue) {
  const int n = problem_vars;
  if (mark.size() != 2 * (size_t)n + 1) mark.assign(2 * (size_t)n + 1, 0);
  if (b.clause < 0 || b.clause >= (int64_t)problem.size() || b.lit == 0 || std::abs(b.lit) > n) {
    unknown++;
    return 2;
  }
  const int32_t dc = dense_cl[b.clause];
  if (in_sorted(st.cls, dc)) return 1;
  const auto& cl = problem[b.clause];
  const auto at = std::find(cl.begin(), cl.end(), b.lit);
  const int pv = std::abs(b.lit);
  if (at == cl.end() || !in_sorted(st.vars, dense_var[pv]) || opt.count(pv)) return 2;
  auto inside = [&](const int l) { return in_sorted(st.vars, dense_var[std::abs(l)]); };
  ++stamp;
  for (const int l : cl) mark[n + l] = stamp;
  // Under the trail where it was recorded, the clause is blocked: each clause of the set with the negated pivot and no hit was true
  // by the trail then (so the literals of a component above make it true again), or it is blocked itself. Such a clause leaves the
  // set; one that went back here as a blocked clause goes back again after this one. Only while the trail is that one (fresh), and
  // if the clause was not true itself (then it comes back from above, and waits)
  const bool fresh = b.fresh && !b.sat;
  std::string hits;
  std::vector<uint32_t> drops;
  for (const uint32_t d : occ[n - b.lit]) {
    if (!std::binary_search(st.cls.begin(), st.cls.end(), d)) continue;
    const auto& dl = problem[original_of(d)];
    int k = 0;
    for (; k < (int)dl.size(); k++) {
      const int x = dl[k];
      if (x != -b.lit && mark[n - x] == stamp && inside(x)) break;
    }
    if (k < (int)dl.size()) {
      if (!hits.empty()) hits += ',';
      hits += '[';
      add_num(hits, (int64_t)original_of(d));
      hits += ',';
      add_num(hits, k);
      hits += ']';
      continue;
    }
    // True by the trail, by a literal of a variable outside: through a false literal of the clause, or as recorded
    bool true_now = false;
    for (const int y : dl) {
      if (y == -b.lit || mark[n - y] != stamp) continue;
      const size_t f = std::find(cl.begin(), cl.end(), -y) - cl.begin();
      if (f < 64 && (b.falses >> f & 1)) true_now = true;
    }
    const auto sp = std::lower_bound(b.sat_partners.begin(), b.sat_partners.end(), std::pair<int64_t, int>{(int64_t)original_of(d), -1});
    if (sp != b.sat_partners.end() && sp->first == (int64_t)original_of(d) && sp->second < (int)dl.size() && !inside(dl[sp->second]))
      true_now = true;
    const auto wi = st.went.find(original_of(d));
    const bool went = wi != st.went.end();
    // Only one that was blocked before it, a few times at most: so this ends
    const bool again = fresh && !true_now && requeue && went && wi->second.seq < b.seq && ++requeued[wi->first] <= 4;
    if (!true_now && !(fresh && (!went || again))) return 2;
    if (again) {
      requeue->push_back(wi->second);
      requeue->back().fresh = true;
    }
    drops.push_back(d);
    if (!hits.empty()) hits += ',';
    hits += '[';
    add_num(hits, (int64_t)original_of(d));
    hits += ",-1]";
  }
  item = "[";
  add_num(item, b.clause);
  item += ',';
  add_num(item, at - cl.begin());
  item += ",[" + hits + "]]";
  for (const uint32_t d : drops) {
    st.cls.erase(std::lower_bound(st.cls.begin(), st.cls.end(), d));
    st.went.erase(original_of(d));
  }
  backs_dropped += drops.size();
  st.went[b.clause] = b;
  st.cls.insert(std::lower_bound(st.cls.begin(), st.cls.end(), (uint32_t)dc), (uint32_t)dc);
  return 0;
}

// These and the pending ones of st, the latest first. Those that cannot go back here stay pending, for a component above
std::string UniCert::backs_of(const std::vector<Back>& backs, Sets& st) {
  std::string arg, item;
  if (!with_sets) return arg;
  std::vector<Back> all = backs;
  all.insert(all.end(), st.pending.begin(), st.pending.end());
  st.pending.clear();
  std::stable_sort(all.begin(), all.end(), [](const Back& x, const Back& y) { return x.seq > y.seq; });
  int64_t last = -2;
  std::vector<Back> again;
  requeued.clear();
  for (size_t i = 0; i < all.size(); i++) {
    const Back b = all[i];
    if (b.clause == last && b.clause >= 0) continue;
    last = b.clause;
    again.clear();
    const int r = try_back(b, st, item, &again);
    if (r == 0 && !again.empty()) {
      all.insert(all.end(), again.begin(), again.end());
      std::stable_sort(all.begin() + (ptrdiff_t)i + 1, all.end(), [](const Back& x, const Back& y) { return x.seq > y.seq; });
    }
    if (r == 1) { backs_present++; continue; }
    if (r == 2) { backs_failed++; st.pending.push_back(b); failed_cls.insert(b.clause); continue; }
    arg += arg.empty() ? "[" : ",";
    arg += item;
    backs_written++;
  }
  if (!arg.empty()) arg += ']';
  return arg;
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
  const bool ok = close_file(name, f);
  f = nullptr;
  if (!ok || std::rename(temp.c_str(), name.c_str()) != 0) fail("cannot write " + name);
  complete = true;
}

// --- the witnesses of weaken()

// For each weakened component: an assignment W of the variables outside of it, given by those that are true. Each clause of the
// problem has a literal outside that W makes true, or all its literals outside are assumed to be false, or it is one of the
// blocked clauses; W makes the literals that the component assumed false. So a model of the clauses that are not inside, where
// those literals are false. Then each blocked clause, the latest first, can be made true by its pivot: each other clause with
// the negated pivot, but the blocked ones before it, has a literal whose negation is in the blocked clause, or a literal outside
// that W makes true. One W may do for several components: each is tried first
bool UniCert::find_witnesses(const std::vector<int>& weak) {
  auto failed = [&](const char* why) { holes_failed = true; holes_why = why; };
  if (!problem_known) {
    failed("the clauses of the problem are not known");
    return false;
  }
  const int n = problem_vars;
  std::vector<char> ins((size_t)n + 1, 0), no(2 * (size_t)n + 1, 0), w((size_t)n + 1, 0);
  std::vector<int> in_b(problem.size(), 0);    // place + 1 among the blocked clauses
  std::vector<char> pivot((size_t)n + 1, 0);
  std::vector<uint64_t> lmark(2 * (size_t)n + 1, 0);
  uint64_t lstamp = 0;
  std::vector<std::vector<uint32_t>> locc(2 * (size_t)n + 1);  // by literal
  for (size_t k = 0; k < problem.size(); k++) for (const int l : problem[k]) if (std::abs(l) <= n) {
    auto& o = locc[n + l];
    if (o.empty() || o.back() != k) o.push_back((uint32_t)k);
  }
  std::vector<std::vector<int>> found;  // witnesses so far
  auto holds = [&](const int l) { return l < 0 ? !w[-l] : (bool)w[l]; };
  Component c;
  std::vector<int> todo(weak);
  std::sort(todo.begin(), todo.end());
  size_t at = 0;
  components.forward([&](const uint64_t i, const Spool::Record& r) {
    if (holes_failed || at >= todo.size() || (int)i != todo[at]) return;
    at++;
    read(r, (int)i, c);
    auto inside = [&](const int l) { return std::abs(l) <= n && ins[std::abs(l)]; };
    for (const int v : c.inside) if (v > 0 && v <= n) ins[v] = 1;
    for (const int l : c.assumed) if (l != 0 && std::abs(l) <= n) no[n + l] = 1;
    // the blocked clauses, and the place of each pivot
    std::vector<std::pair<uint32_t, int>> bl;
    bool bad = false;
    for (size_t k = 0; k + 1 < c.blocked.size(); k += 2) {
      const int64_t cl = c.blocked[k];
      const int p = c.blocked[k + 1];
      if (cl < 0 || cl >= (int64_t)problem.size() || in_b[cl]) { bad = bad || cl < 0 || cl >= (int64_t)problem.size(); continue; }
      const auto& pc = problem[cl];
      const auto f = std::find(pc.begin(), pc.end(), p);
      if (f == pc.end() || from.decided.count(std::abs(p))) { bad = true; continue; }
      in_b[cl] = (int)bl.size() + 1;
      bl.push_back({(uint32_t)cl, (int)(f - pc.begin())});
    }
    auto done = [&] {
      for (const int v : c.inside) if (v > 0 && v <= n) ins[v] = 0;
      for (const int l : c.assumed) if (l != 0 && std::abs(l) <= n) no[n + l] = 0;
      for (const auto& [cl, at] : bl) { in_b[cl] = 0; pivot[std::abs(problem[cl][at])] = 0; }
    };
    if (bad) { failed("a blocked clause is not known, or its pivot is not hidden"); done(); return; }
    // The pivots: outside, the witness changes there, so nothing may depend on W there
    std::vector<int> piv;
    for (const auto& [cl, at] : bl) piv.push_back(std::abs(problem[cl][at]));
    for (const int v : piv) pivot[v] = 1;
    bool old_pivot = false;
    for (const int a : c.old) old_pivot = old_pivot || (std::abs(a) <= n && pivot[std::abs(a)]);
    if (old_pivot) { failed("a pivot is a variable of what the component assumes"); done(); return; }
    for (const int a : c.old) if (a == 0 || std::abs(a) > n || inside(a)) {
      failed("a literal that the component assumes is inside of it");
      done();
      return;
    }
    // A clause that W has to make true, by its literals outside
    auto needs = [&](const size_t k) {
      if (in_b[k]) return false;
      for (const int l : problem[k]) if (!inside(l) && !no[n + l]) return true;
      return false;
    };
    auto out_true = [&](const std::vector<int>& cl) {
      for (const int l : cl) if (!inside(l) && holds(l)) return true;
      return false;
    };
    // The blocked clauses can be made true by their pivots, under W
    // The partners of blocked clauses without a literal whose negation is in the blocked clause: W has to make them true
    // outside, by a variable that is no pivot
    std::vector<uint32_t> partners;
    for (size_t s = 0; s < bl.size(); s++) {
      const auto& bc = problem[bl[s].first];
      const int p = bc[bl[s].second];
      ++lstamp;
      for (const int l : bc) lmark[n + l] = lstamp;
      for (const uint32_t d : locc[n - p]) {
        if (d == bl[s].first || (in_b[d] && in_b[d] - 1 < (int)s)) continue;
        bool hit = false;
        for (const int x : problem[d]) hit = hit || (x != -p && lmark[n - x] == lstamp);
        if (!hit) partners.push_back(d);
      }
    }
    auto blocks = [&] {
      for (size_t s = 0; s < bl.size(); s++) {
        const auto& bc = problem[bl[s].first];
        const int p = bc[bl[s].second];
        ++lstamp;
        for (const int l : bc) lmark[n + l] = lstamp;
        for (const uint32_t d : locc[n - p]) {
          if (d == bl[s].first || (in_b[d] && in_b[d] - 1 < (int)s)) continue;
          bool hit = false;
          for (const int x : problem[d]) hit = hit || (x != -p && lmark[n - x] == lstamp);
          bool kept = false;
          for (const int l : problem[d]) kept = kept || (!inside(l) && !pivot[std::abs(l)] && holds(l));
          if (!hit && !kept) return false;
        }
      }
      return true;
    };
    auto fits = [&](const std::vector<int>& t) {
      for (const int v : t) w[v] = 1;
      bool ok = true;
      for (const int a : c.old) ok = ok && !holds(a);
      for (size_t k = 0; ok && k < problem.size(); k++) if (needs(k)) ok = out_true(problem[k]);
      ok = ok && blocks();
      for (const int v : t) w[v] = 0;
      return ok;
    };
    for (const auto& t : found) if (fits(t)) {
      witness_of[(int)i] = t;
      witnesses_reused++;
      done();
      return;
    }
    CMSat::SATSolver s;
    s.set_verbosity(0);
    s.set_max_confl(hole_confl);
    s.new_vars(n);
    std::vector<CMSat::Lit> cl;
    auto lit = [](const int l) { return CMSat::Lit((uint32_t)std::abs(l) - 1, l < 0); };
    for (size_t k = 0; k < problem.size(); k++) {
      if (!needs(k)) continue;
      cl.clear();
      for (const int l : problem[k]) if (!inside(l)) cl.push_back(lit(l));
      s.add_clause(cl);
    }
    for (const int a : c.old) s.add_clause({lit(-a)});
    for (const uint32_t d : partners) {
      cl.clear();
      for (const int l : problem[d]) if (!inside(l) && !pivot[std::abs(l)]) cl.push_back(lit(l));
      s.add_clause(cl);
    }
    const auto ret = s.solve();
    witnesses++;
    if (ret != CMSat::l_True) {
      failed(ret == CMSat::l_False ? "the clauses outside of a component have no model" : "no witness within --unicertholeconfl conflicts");
      done();
      return;
    }
    const auto& m = s.get_model();
    auto val = [&](const int v) { return m[(size_t)v - 1] == CMSat::l_True; };
    // All variables that are true in the model, so that partners of blocked clauses that are true outside stay so
    std::vector<int> t;
    for (int v = 1; v <= n; v++) if (!ins[v] && val(v)) t.push_back(v);
    if (!fits(t)) {
      blocked_failed++;
      failed("a blocked clause cannot be made true by its pivot");
      done();
      return;
    }
    // Fewer: only the variables that are needed true, the others false, if that still fits
    std::vector<int> few;
    for (size_t k = 0; k < problem.size(); k++) {
      if (!needs(k)) continue;
      bool by_false = false;
      int pos = 0;
      for (const int l : problem[k]) {
        if (inside(l)) continue;
        if (l < 0 && !val(-l)) by_false = true;
        if (l > 0 && val(l) && (pos == 0 || w[l])) pos = l;
      }
      if (!by_false && pos != 0 && !w[pos]) { w[pos] = 1; few.push_back(pos); }
    }
    for (const int a : c.old) if (a < 0 && !w[-a]) { w[-a] = 1; few.push_back(-a); }
    for (const int v : few) w[v] = 0;
    std::sort(few.begin(), few.end());
    if (fits(few)) t = std::move(few);
    witness_vars += t.size();
    witness_of[(int)i] = t;
    found.push_back(std::move(t));
    done();
  });
  if (components.failed) fail("cannot use " + temp + ".components");
  return !holes_failed;
}
