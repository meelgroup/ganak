// SPDX-License-Identifier: MIT

#include "table_cert.hpp"

#include <algorithm>
#include <charconv>
#include <cstdlib>
#include <set>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace GanakInt;
using Address = RouteCert::Address;

namespace {

struct Stop { const char* why; };

// A variable leaves with sumOut if the search may decide it. One that is not shown can also leave with anyOut, which needs
// that no shown variable has left its table before
enum Kind : char { shown, decided, hidden };

struct Table {
  std::vector<int> scope;  // ascending
  Address at = -1;
  bool left = false;       // a shown variable has left it
  bool live = true;
};

std::string list_of(const std::vector<int>& xs) {
  std::string s = "[";
  char num[16];
  for (size_t i = 0; i < xs.size(); i++) {
    if (i > 0) s += ',';
    s.append(num, std::to_chars(num, num + sizeof(num), xs[i]).ptr);
  }
  return s += ']';
}

class Writer {
public:
  Writer(RouteCert& _cert, const table_cert::Limits& _limits, table_cert::Stats& _stats)
    : cert(_cert), out(_cert.out), f(_cert.formula()), limits(_limits), stats(_stats) {}

  Address run() {
    const auto& cls = *f.clauses;
    const int n = (int)f.nvars;
    kind.assign(n + 1, hidden);
    for (const int v : f.decided) {
      if (v < 1 || v > n) throw Stop{"a variable is out of range"};
      kind[v] = decided;
    }
    for (const int v : f.shown) {
      if (v < 1 || v > n || kind[v] != decided) throw Stop{"a shown variable that the search may not decide"};
      kind[v] = shown;
    }
    if (cls.empty()) throw Stop{"no clause"};
    if (!cert.after_start() && f.shown != f.decided) throw Stop{"no proof that the shown variables determine the others"};

    // The scopes first: nothing is written for a problem that is too wide
    std::vector<std::vector<int>> scopes(cls.size());
    std::vector<char> used(n + 1, 0);
    for (size_t i = 0; i < cls.size(); i++) {
      charge(cls[i].size() + 1);
      for (const int l : cls[i]) {
        const int v = std::abs(l);
        if (v < 1 || v > n) throw Stop{"a variable is out of range"};
        scopes[i].push_back(v);
        used[v] = 1;
      }
      std::sort(scopes[i].begin(), scopes[i].end());
      scopes[i].erase(std::unique(scopes[i].begin(), scopes[i].end()), scopes[i].end());
      if (scopes[i].size() > limits.width) throw Stop{"a clause is too long"};
    }
    // A variable that is in no clause has to be in a table, too: one more table of a short clause takes it in
    std::vector<size_t> hosts(cls.size());
    for (size_t i = 0; i < hosts.size(); i++) hosts[i] = i;
    std::stable_sort(hosts.begin(), hosts.end(), [&](const size_t a, const size_t b) { return scopes[a].size() < scopes[b].size(); });
    std::vector<std::pair<size_t, int>> guests;
    for (int v = 1; v <= n; v++) if (!used[v]) guests.emplace_back(hosts[guests.size() % hosts.size()], v);
    charge(n);

    const Address problem = cert.begin();
    begun = true;
    out.library("tables");
    Address formula = -1;
    if (cert.after_start()) {
      implied = out.implied();
      determined = out.determined();
    } else {
      formula = out.apply("formula", {problem});
      implied = out.apply("start", {formula});
    }
    show = out.set(f.shown);
    opt = out.set(f.decided);
    if (formula != -1) determined = out.apply("same", {formula, show});

    occ.assign(n + 1, {});
    degree.assign(n + 1, -1);
    near.assign(n + 1, {});
    num_tables.assign(n + 1, 0);
    num_hidden.assign(n + 1, 0);
    num_left.assign(n + 1, 0);
    changed.assign(n + 1, 0);
    for (size_t i = 0; i < cls.size(); i++) leaf(i, scopes[i]);
    for (const auto& [i, v] : guests) {
      auto scope = scopes[i];
      scope.insert(std::upper_bound(scope.begin(), scope.end(), v), v);
      if (scope.size() > limits.width) throw Stop{"a clause is too long"};
      leaf(i, scope);
    }
    scopes.clear();
    look();

    std::vector<int> bucket;
    while (!ready.empty()) {
      const auto [d, v] = *ready.begin();
      if (d >= (int)limits.width) throw Stop{"too wide"};
      ready.erase(ready.begin());
      degree[v] = -1;
      bucket.clear();
      for (const int t : occ[v]) if (tables[t].live) bucket.push_back(t);
      occ[v].clear();
      const int t = out_of(join(bucket), v);
      for (const int u : tables[t].scope) occ[u].push_back(t);
      look();
    }
    // What is left has no scope: one table for each part of the problem that shares no variable with the others
    bucket.clear();
    for (size_t t = 0; t < tables.size(); t++) if (tables[t].live) {
      if (!tables[t].scope.empty()) throw Stop{"a variable cannot leave"};
      bucket.push_back((int)t);
    }
    const int last = join(bucket);
    const Address component = out.apply("close", {tables[last].at});
    const Address counted = out.apply("whole", {component, determined, problem});
    drop(last);
    out.forget({component, show, opt});
    return counted;
  }

private:
  void charge(const uint64_t units) {
    stats.work += units;
    if (stats.work > limits.work) throw Stop{"finding the order takes too long"};
  }

  int add(Table&& t) {
    const uint64_t cells = 1ULL << t.scope.size();
    if (t.scope.size() > limits.width || cells > limits.cells - stats.cells) throw Stop{"the tables are too large"};
    stats.cells += cells;
    stats.tables++;
    stats.width = std::max(stats.width, (unsigned)t.scope.size());
    count(t, 1);
    tables.push_back(std::move(t));
    return (int)tables.size() - 1;
  }

  // The table is there (by = 1) or gone (by = -1): for each of its variables, how many tables have it together with each
  // other variable
  void count(const Table& t, const int by) {
    charge(t.scope.size() * t.scope.size() + 1);
    for (const int u : t.scope) {
      num_tables[u] += by;
      num_left[u] += t.left ? by : 0;
      for (const int w : t.scope) if (w != u) {
        int& c = near[u][w];
        const bool first = by > 0 && c == 0;
        c += by;
        if (first || c == 0) num_hidden[u] += kind[w] == hidden ? by : 0;
        if (c == 0) near[u].erase(w);
      }
      if (!changed[u]) {
        changed[u] = 1;
        to_look.push_back(u);
      }
    }
  }

  // The places of these variables in a scope that has all of them, as data of a call
  std::string places(const std::vector<int>& of, const std::vector<int>& scope) {
    std::vector<int> at;
    at.reserve(of.size());
    for (const int v : of) at.push_back((int)(std::lower_bound(scope.begin(), scope.end(), v) - scope.begin()));
    charge(of.size());
    return list_of(at);
  }

  void leaf(const size_t i, const std::vector<int>& scope) {
    std::vector<int> vars;
    for (const int l : (*f.clauses)[i]) vars.push_back(std::abs(l));
    Table t;
    t.scope = scope;
    t.at = out.apply("leaf", {implied, show, opt, UniCert::number((int64_t)i), list_of(scope), places(vars, scope)});
    const int id = add(std::move(t));
    for (const int v : scope) occ[v].push_back(id);
  }

  // All of them as one table. The small ones first: then most steps are cheap
  int join(std::vector<int>& ts) {
    std::stable_sort(ts.begin(), ts.end(), [&](const int a, const int b) { return tables[a].scope.size() < tables[b].scope.size(); });
    int x = ts.at(0);
    for (size_t i = 1; i < ts.size(); i++) {
      const int y = ts[i];
      Table t;
      std::set_union(tables[x].scope.begin(), tables[x].scope.end(), tables[y].scope.begin(), tables[y].scope.end(),
                     std::back_inserter(t.scope));
      charge(t.scope.size() + 1);
      t.at = out.apply("join", {tables[x].at, tables[y].at, list_of(t.scope), places(tables[x].scope, t.scope), places(tables[y].scope, t.scope)});
      t.left = tables[x].left || tables[y].left;
      drop(x);
      drop(y);
      x = add(std::move(t));
    }
    return x;
  }

  // The table is not used again
  void drop(const int t) {
    out.forget({tables[t].at});
    count(tables[t], -1);
    tables[t].live = false;
    std::vector<int>().swap(tables[t].scope);
  }

  int out_of(const int x, const int v) {
    Table t;
    t.scope = tables[x].scope;
    const auto it = std::lower_bound(t.scope.begin(), t.scope.end(), v);
    const int64_t k = it - t.scope.begin();
    t.scope.erase(it);
    t.at = out.apply(kind[v] == hidden ? "anyOut" : "sumOut", {tables[x].at, UniCert::number(k)});
    t.left = tables[x].left || kind[v] == shown;
    drop(x);
    return add(std::move(t));
  }

  // For the variables whose tables changed: how many other variables these have, and whether the variable may leave now.
  // No table may have both a hidden variable and one that has lost a shown variable: the hidden one could never leave
  void look() {
    for (const int v : to_look) {
      changed[v] = 0;
      if (degree[v] != -1) ready.erase({degree[v], v});
      degree[v] = -1;
      if (num_tables[v] == 0) continue;
      const bool may = kind[v] == hidden || num_hidden[v] == 0 || (kind[v] == decided && num_left[v] == 0);
      if (!may) continue;
      degree[v] = (int)near[v].size();
      ready.insert({degree[v], v});
    }
    to_look.clear();
  }

public:
  bool begun = false;  // there is something to take back

private:
  RouteCert& cert;
  UniCert& out;
  const RouteCert::Formula& f;
  const table_cert::Limits& limits;
  table_cert::Stats& stats;

  Address implied = -1, determined = -1, show = -1, opt = -1;
  std::vector<Kind> kind;
  std::vector<Table> tables;
  std::vector<std::vector<int>> occ;    // the tables of each variable that is in a scope
  std::vector<int> degree;              // -1: not in ready
  std::set<std::pair<int, int>> ready;  // degree, variable
  std::vector<std::unordered_map<int, int>> near;  // for each variable, the others in its tables, and in how many
  std::vector<int> num_tables, num_hidden, num_left;  // of each variable: its tables, the hidden ones in near, its tables with `left`
  std::vector<char> changed;
  std::vector<int> to_look;
};

}

std::optional<Address> table_cert::prove(RouteCert& cert, const Limits& limits, Stats& stats) {
  stats = {};
  if (!cert.formula().clauses) {
    stats.why = "the problem is not known";
    return std::nullopt;
  }
  Limits within = limits;
  within.width = std::min(within.width, max_width);
  Writer w(cert, within, stats);
  try {
    return w.run();
  } catch (const Stop& s) {
    stats.why = s.why;
  } catch (const std::bad_alloc&) {
    stats.why = "out of memory";
  }
  if (w.begun) cert.cancel();
  return std::nullopt;
}
