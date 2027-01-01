// SPDX-License-Identifier: MIT
#include "count.hpp"

#include <string_view>
#include <algorithm>
#include <array>
#include <bit>
#include <cstring>
#include <map>
#include <numeric>
#include <stdexcept>

namespace GanakInt::polarity {
namespace {

using u32 = uint32_t;
using u64 = uint64_t;

struct Decline : std::runtime_error {
    using std::runtime_error::runtime_error;
};

// First collection of unused BDD nodes; tests lower it to exercise collection.
#ifndef GANAK_POLARITY_COLLECT
#define GANAK_POLARITY_COLLECT 4'000'000
#endif
constexpr u64 max_nodes = 48'000'000;      // BDD nodes held at once
constexpr u64 max_live = 20'000'000;       // BDD nodes after a collection
// Memory of the sweep: its layers and its table. Tests lower it to exercise slicing.
#ifndef GANAK_POLARITY_SWEEP_BYTES
#define GANAK_POLARITY_SWEEP_BYTES (2300ull << 20)
#endif
constexpr u64 max_sweep_bytes = GANAK_POLARITY_SWEEP_BYTES;
constexpr u32 max_functions = 4096;
constexpr u32 max_heads = 64; // forcing clauses looked at for a covered clause

u64 mix(u64 a, u64 b, u64 c) {
    u64 x = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x7F4A7C15) * 0xC2B2AE3D27D4EB4FULL ^
            (c + 0x165667B1) * 0xFF51AFD7ED558CCDULL;
    x ^= x >> 29;
    x *= 0xBF58476D1CE4E5B9ULL;
    x ^= x >> 32;
    return x;
}

// Reduced ordered BDDs without complement edges. 0 and 1 are the terminals.
// A node is created after its children, so indices are topological.
class Bdd {
  public:
    struct Node {
        u32 var, lo, hi;
    };
    std::vector<Node> nodes;
    u64 ops = 0;

    explicit Bdd(u64 &work_, u64 limit_) : work(work_), limit(limit_) {
        nodes.push_back({UINT32_MAX, 0, 0});
        nodes.push_back({UINT32_MAX, 1, 1});
        table.assign(1u << 16, 0);
        and_cache.assign(1u << 22, {0, 0, 0});
        not_cache.assign(1u << 20, {0, 0});
    }
    u32 literal(u32 v, bool positive) { return positive ? make(v, 0, 1) : make(v, 1, 0); }
    u32 conj(u32 a, u32 b) {
        if (a == b) return a;
        if (a == 0 || b == 0) return 0;
        if (a == 1) return b;
        if (b == 1) return a;
        if (a > b) std::swap(a, b);
        auto &slot = and_cache[mix(a, b, 7) & (and_cache.size() - 1)];
        if (slot[0] == a && slot[1] == b) return slot[2];
        charge();
        const Node x = nodes[a], y = nodes[b];
        const u32 v = std::min(x.var, y.var);
        const u32 lo = conj(x.var == v ? x.lo : a, y.var == v ? y.lo : b);
        const u32 hi = conj(x.var == v ? x.hi : a, y.var == v ? y.hi : b);
        const u32 r = make(v, lo, hi);
        // The recursion may have replaced the slot; the reference stays valid.
        slot = {a, b, r};
        return r;
    }
    u32 neg(u32 a) {
        if (a < 2) return a ^ 1;
        auto &slot = not_cache[mix(a, 3, 5) & (not_cache.size() - 1)];
        if (slot[0] == a) return slot[1];
        charge();
        const Node x = nodes[a];
        const u32 lo = neg(x.lo), hi = neg(x.hi);
        const u32 r = make(x.var, lo, hi);
        slot = {a, r};
        return r;
    }
    u32 disj(u32 a, u32 b) { return neg(conj(neg(a), neg(b))); }

    // Compose an encoded selector in one pass. Its successors may test
    // earlier variables (or even the selector itself) in this BDD order.
    u32 choose(u32 select, u32 lo, u32 hi) {
        if (lo == hi) return lo;
        if (mux.empty()) mux.resize(1u << 20);
        auto &slot = mux[mix(select, lo, hi) & (mux.size() - 1)];
        if (slot[0] == select + 1 && slot[1] == lo && slot[2] == hi) return slot[3];
        charge();
        const auto x = nodes[lo], y = nodes[hi];
        const u32 v = std::min({select, x.var, y.var});
        u32 a = x.var == v ? x.lo : lo, b = y.var == v ? y.hi : hi;
        if (v != select) {
            a = choose(select, a, y.var == v ? y.lo : hi);
            b = choose(select, x.var == v ? x.hi : lo, b);
        }
        const u32 result = make(v, a, b);
        slot = {select + 1, lo, hi, result};
        return result;
    }

    bool wants_collection() const { return nodes.size() > threshold; }
    // Keeps what the roots reach and renumbers the roots.
    void collect(const std::vector<u32 *> &roots) {
        std::vector<u32> map(nodes.size(), 0);
        std::vector<u32> stack;
        map.at(0) = map.at(1) = 1;
        for (u32 *r : roots) stack.push_back(*r);
        while (!stack.empty()) {
            const u32 a = stack.back();
            stack.pop_back();
            if (map[a]) continue;
            map[a] = 1;
            stack.push_back(nodes[a].lo);
            stack.push_back(nodes[a].hi);
        }
        work += nodes.size();
        u32 next = 0;
        for (u32 i = 0; i < nodes.size(); i++) {
            if (!map[i]) {
                map[i] = UINT32_MAX;
                continue;
            }
            Node x = nodes[i];
            if (i >= 2) x.lo = map[x.lo], x.hi = map[x.hi];
            nodes[next] = x;
            map[i] = next++;
        }
        nodes.resize(next);
        for (u32 *r : roots) *r = map[*r];
        if (nodes.size() > max_live) throw Decline("functions too large");
        size_t size = 1u << 16;
        while (size < 2 * nodes.size()) size <<= 1;
        table.assign(size, 0);
        for (u32 i = 2; i < nodes.size(); i++) insert(i);
        std::fill(and_cache.begin(), and_cache.end(), std::array<u32, 3>{0, 0, 0});
        std::fill(not_cache.begin(), not_cache.end(), std::array<u32, 2>{0, 0});
        std::fill(mux.begin(), mux.end(), std::array<u32, 4>{});
        threshold = std::max<u64>(GANAK_POLARITY_COLLECT, 2 * nodes.size());
    }

    // Only the nodes are read from here on.
    void release_tables() {
        std::vector<u32>().swap(table);
        std::vector<std::array<u32, 3>>().swap(and_cache);
        std::vector<std::array<u32, 2>>().swap(not_cache);
        std::vector<std::array<u32, 4>>().swap(mux);
        nodes.shrink_to_fit();
    }

  private:
    u64 &work;
    const u64 limit;
    u64 threshold = GANAK_POLARITY_COLLECT;
    std::vector<u32> table;
    std::vector<std::array<u32, 4>> mux;
    std::vector<std::array<u32, 3>> and_cache;
    std::vector<std::array<u32, 2>> not_cache;

    void charge() {
        ops++;
        if (++work > limit) throw Decline("work limit");
    }
    void insert(u32 i) {
        const size_t mask = table.size() - 1;
        size_t p = mix(nodes[i].var, nodes[i].lo, nodes[i].hi) & mask;
        while (table[p]) p = (p + 1) & mask;
        table[p] = i;
    }
    u32 make(u32 v, u32 lo, u32 hi) {
        if (lo == hi) return lo;
        const size_t mask = table.size() - 1;
        size_t p = mix(v, lo, hi) & mask;
        while (table[p]) {
            const Node &x = nodes[table[p]];
            if (x.var == v && x.lo == lo && x.hi == hi) return table[p];
            p = (p + 1) & mask;
        }
        if (nodes.size() >= max_nodes) throw Decline("functions too large");
        nodes.push_back({v, lo, hi});
        const u32 r = nodes.size() - 1;
        table[p] = r;
        if (2 * nodes.size() > table.size()) {
            table.assign(2 * table.size(), 0);
            for (u32 i = 2; i < nodes.size(); i++) insert(i);
        }
        return r;
    }
};

struct Problem {
    u32 n;
    const std::vector<char> &visible;
    std::vector<std::vector<int>> clauses; // without tautologies and repeats
    std::vector<u32> group;                // of a hidden variable; UINT32_MAX: none
    std::vector<int> sign;                 // of a group: its forced literals
    std::vector<std::vector<u32>> forcing; // clauses that force a hidden variable
    struct Function {
        std::vector<u32> tests; // clauses that force nothing
        std::vector<u32> gates; // needed hidden variables, dependencies first
        std::vector<u32> support;
    };
    std::vector<Function> functions;
    bool unsat = false; // an empty clause, or one after unit propagation
    std::vector<int> units; // the literals that unit propagation made true, in its order
    std::vector<char> flipped; // empty, or for each hidden variable: orient_hidden has negated it in the clauses
};

u32 find(std::vector<u32> &parent, u32 x) {
    while (parent[x] != x) x = parent[x] = parent[parent[x]];
    return x;
}

// Copies the clauses without tautologies and repeated literals. False: an
// empty clause (p.unsat is set). any_hidden: a clause has a hidden variable.
bool load_clauses(Problem &p, const std::vector<std::vector<int>> &input, u64 &work, bool &any_hidden) {
    std::vector<int> seen(p.n + 1, 0);
    for (const auto &c : input) {
        work += c.size() + 1;
        bool tautology = false;
        std::vector<int> row;
        for (int l : c) {
            const u32 v = std::abs(l);
            if (seen[v] == l) continue;
            if (seen[v] == -l) tautology = true;
            seen[v] = l;
            if (!p.visible[v]) any_hidden = true;
            row.push_back(l);
        }
        for (int l : row) seen[std::abs(l)] = 0;
        if (tautology) continue;
        if (row.empty()) {
            p.unsat = true;
            return false;
        }
        p.clauses.push_back(std::move(row));
    }
    return true;
}

// Unit propagation: a forced gate output would otherwise look like a
// second forced literal in the clauses of its gate. False: a conflict
// (p.unsat is set).
bool propagate_units(Problem &p, u64 &work) {
    const u32 n = p.n;
    std::vector<int> value(n + 1, 0);
    std::vector<u32> queue;
    std::vector<std::vector<u32>> occurs(n + 1);
    for (u32 i = 0; i < p.clauses.size(); i++) {
        const auto &c = p.clauses[i];
        for (int l : c) occurs[std::abs(l)].push_back(i);
        if (c.size() != 1) continue;
        const u32 v = std::abs(c[0]);
        if (value[v] == -c[0]) {
            p.unsat = true;
            return false;
        }
        if (!value[v]) value[v] = c[0], queue.push_back(v);
    }
    for (u32 at = 0; at < queue.size(); at++) {
        for (u32 i : occurs[queue[at]]) {
            int open = 0, count = 0;
            bool sat = false;
            for (int l : p.clauses[i]) {
                work++;
                const int x = value[std::abs(l)];
                if (x == l) {
                    sat = true;
                    break;
                }
                if (!x) open = l, count++;
            }
            if (sat || count > 1) continue;
            if (!count) {
                p.unsat = true;
                return false;
            }
            value[std::abs(open)] = open, queue.push_back(std::abs(open));
        }
    }
    for (u32 v : queue) p.units.push_back(value[v]);
    if (queue.empty()) return true;
    std::vector<std::vector<int>> kept;
    for (auto &c : p.clauses) {
        bool sat = false;
        std::vector<int> row;
        for (int l : c) {
            const int x = value[std::abs(l)];
            if (x == l) sat = true;
            else if (!x) row.push_back(l);
        }
        work += c.size();
        if (!sat) kept.push_back(std::move(row));
    }
    // A fixed visible variable stays, as a function of its own.
    for (u32 v : queue)
        if (p.visible[v]) kept.push_back({value[v]});
    p.clauses = std::move(kept);
    return true;
}

// Hidden variables that share a clause are in one group. Sets p.group and
// returns the number of groups.
u32 group_hidden(Problem &p) {
    const u32 n = p.n;
    std::vector<u32> parent(n + 1);
    std::iota(parent.begin(), parent.end(), 0);
    for (const auto &row : p.clauses) {
        u32 first = 0;
        for (int l : row) {
            const u32 v = std::abs(l);
            if (p.visible[v]) continue;
            if (first) parent[find(parent, v)] = find(parent, first);
            else first = v;
        }
    }
    p.group.assign(n + 1, UINT32_MAX);
    std::vector<u32> id(n + 1, UINT32_MAX);
    u32 groups = 0;
    for (u32 v = 1; v <= n; v++) {
        if (p.visible[v]) continue;
        const u32 r = find(parent, v);
        if (id[r] == UINT32_MAX) id[r] = groups++;
        p.group[v] = id[r];
    }
    return groups;
}

// What is known of each clause for both candidate signs of its group;
// index s is 0 for positive forced literals and 1 for negative ones.
//
// With s the forced sign, a clause is covered, and left out, if it has
// a hidden literal of the other sign, on y, such that
// every clause forcing y (covered ones force nothing) has the complement
// of another of its literals:
// in the least model y is forced, and then that literal is true, or it
// is not, and then the literal on y is: the clause holds there by itself. This is the other direction
// of a gate that is defined both ways (sorters).
struct Polarity {
    std::vector<u32> owner;                 // group of a clause; UINT32_MAX: no hidden variable
    std::vector<std::array<u32, 2>> hidden; // hidden literals of a clause, by sign
    // heads[s]: per variable, the clauses whose only hidden literal of sign s is on it.
    std::array<std::vector<std::vector<u32>>, 2> heads;
    std::array<std::vector<char>, 2> covered, plain_test;
    std::vector<std::array<char, 2>> bad;   // bad[g][s]: some clause with two hidden literals of sign s is not covered
    std::vector<std::array<u32, 2>> tests;  // clauses of a group with no hidden literal of sign s
};

Polarity count_signs(const Problem &p, const u32 groups) {
    const u32 n = p.n, m = p.clauses.size();
    Polarity a;
    a.bad.assign(groups, {0, 0});
    a.tests.assign(groups, {0, 0});
    a.owner.assign(m, UINT32_MAX);
    for (u32 s = 0; s < 2; s++) a.heads[s].resize(n + 1), a.covered[s].assign(m, 0), a.plain_test[s].assign(m, 0);
    a.hidden.assign(m, {0, 0});
    for (u32 i = 0; i < m; i++) {
        u32 pos = 0, neg = 0, g = UINT32_MAX, last_pos = 0, last_neg = 0;
        for (int l : p.clauses[i]) {
            const u32 v = std::abs(l);
            if (p.visible[v]) continue;
            g = p.group[v];
            if (l > 0) pos++, last_pos = v;
            else neg++, last_neg = v;
        }
        a.owner[i] = g;
        a.hidden[i] = {pos, neg};
        if (g == UINT32_MAX) continue;
        if (pos == 1) a.heads[0][last_pos].push_back(i);
        if (neg == 1) a.heads[1][last_neg].push_back(i);
        if (!pos) a.tests[g][0]++;
        if (!neg) a.tests[g][1]++;
    }
    return a;
}

// Marks the covered clauses for sign s. Covered clauses force nothing, so
// passes repeat until none is found. Returns the covered clauses by their y.
// seen: all zero, on return too.
template<bool retry>
std::vector<std::vector<u32>> mark_covered(const Problem &p, Polarity &a, const u32 s, std::vector<int> &seen,
                                           u64 &work, u64 ceiling) {
    std::vector<std::vector<u32>> backs(p.n + 1);
    std::vector<u32> open;
    for (u32 i = 0; i < p.clauses.size(); i++)
        if (a.owner[i] != UINT32_MAX && a.hidden[i][1 - s]) open.push_back(i);
    // Whether every uncovered clause forcing y has the complement of a literal of the marked clause.
    auto forcing_hit = [&](u32 y) {
        for (u32 j : a.heads[s][y]) {
            if (a.covered[s][j]) continue;
            bool hit = false;
            for (int m : p.clauses[j]) {
                const u32 v = std::abs(m);
                if constexpr (retry)
                    if (work == ceiling) throw Decline("orientation work limit");
                work++;
                if (v != y && seen[v] == -m) {
                    hit = true;
                    break;
                }
            }
            if (!hit) return false;
        }
        return true;
    };
    for (bool again = true; again;) {
        again = false;
        std::vector<u32> rest;
        for (u32 i : open) {
            const auto &c = p.clauses[i];
            // Repeated coverage passes also inspect rows with no heads.
            if constexpr (retry) {
                if (c.size() + 1 > ceiling - work) throw Decline("orientation work limit");
                work += c.size() + 1;
            }
            for (int l : c) seen[std::abs(l)] = l;
            for (int l : c) {
                const u32 y = std::abs(l);
                if (p.visible[y] || (l > 0) == (s == 0) || a.heads[s][y].size() > max_heads) continue;
                if (forcing_hit(y)) {
                    a.covered[s][i] = 1;
                    backs[y].push_back(i);
                    break;
                }
            }
            for (int l : c) seen[std::abs(l)] = 0;
            if (a.covered[s][i]) again = true;
            else rest.push_back(i);
        }
        open = std::move(rest);
    }
    return backs;
}

// Both ways: the covered clauses of y (backs) say that y implies the body of
// a forcing clause (kept: those that are not covered). Recognised: every
// forcing clause has one other literal and one covered clause has only
// complements of those (or); or one forcing clause, and a covered binary
// clause per literal (and). seen: all zero, on return too.
bool defined_both_ways(const Problem &p, const u32 y, const std::vector<u32> &kept, const std::vector<u32> &backs,
                       std::vector<int> &seen, u64 &work) {
    // seen: complements of the body literals.
    auto mark = [&](u32 j, bool set) {
        for (int m : p.clauses[j])
            if (u32(std::abs(m)) != y) seen[std::abs(m)] = set ? -m : 0;
    };
    if (kept.size() == 1) {
        const auto &d = p.clauses[kept[0]];
        mark(kept[0], true);
        u32 found = 0;
        for (u32 b : backs) {
            const auto &c = p.clauses[b];
            work += c.size();
            if (c.size() != 2) continue;
            const int other = u32(std::abs(c[0])) == y ? c[1] : c[0];
            if (seen[std::abs(other)] == other) seen[std::abs(other)] = 0, found++;
        }
        mark(kept[0], false);
        if (found + 1 == d.size()) return true;
    }
    for (u32 j : kept)
        if (p.clauses[j].size() != 2) return false;
    bool complete = false;
    for (u32 j : kept) mark(j, true);
    for (u32 b : backs) {
        bool inside = true;
        for (int m : p.clauses[b]) {
            work++;
            if (u32(std::abs(m)) != y && seen[std::abs(m)] != m) inside = false;
        }
        if (inside) complete = true;
    }
    for (u32 j : kept) mark(j, false);
    return complete;
}

// A gate defined both ways has one value in every model, that of the
// least model, if its inputs do. Returns 1 for the gates of sign s with
// that property.
std::vector<char> fixed_gates(const Problem &p, const Polarity &a, const u32 s,
                              const std::vector<std::vector<u32>> &backs, std::vector<int> &seen, u64 &work) {
    const u32 n = p.n;
    std::vector<char> fixed(n + 1, 0);
    std::vector<u32> pending(n + 1, 0), ready;
    std::vector<std::vector<u32>> users(n + 1);
    for (u32 y = 1; y <= n; y++) {
        if (p.visible[y] || backs[y].empty()) continue;
        std::vector<u32> kept;
        for (u32 j : a.heads[s][y])
            if (!a.covered[s][j]) kept.push_back(j);
        if (kept.empty() || kept.size() > max_heads) continue;
        if (!defined_both_ways(p, y, kept, backs[y], seen, work)) continue;
        for (u32 j : kept)
            for (int m : p.clauses[j]) {
                const u32 v = std::abs(m);
                if (v != y && !p.visible[v]) pending[y]++, users[v].push_back(y);
            }
        if (!pending[y]) ready.push_back(y);
        else fixed[y] = 2; // complete, inputs open
    }
    while (!ready.empty()) {
        const u32 y = ready.back();
        ready.pop_back();
        fixed[y] = 1;
        for (u32 u : users[y]) {
            work++;
            if (fixed[u] == 2 && !--pending[u]) ready.push_back(u);
        }
    }
    return fixed;
}

// For sign s: marks the covered clauses, then sorts the clauses with several
// hidden literals of sign s into plain tests of the least model (all of
// them on gates with one value) and bad ones.
template<bool retry = false>
void analyse_sign(const Problem &p, Polarity &a, const u32 s, std::vector<int> &seen, u64 &work,
                  u64 ceiling = UINT64_MAX) {
    const auto backs = mark_covered<retry>(p, a, s, seen, work, ceiling);
    std::vector<u32> wide;
    for (u32 i = 0; i < p.clauses.size(); i++)
        if (a.owner[i] != UINT32_MAX && a.hidden[i][s] > 1 && !a.covered[s][i]) wide.push_back(i);
    if (wide.empty()) return;
    const auto fixed = fixed_gates(p, a, s, backs, seen, work);
    for (u32 i : wide) {
        bool all = true;
        for (int l : p.clauses[i]) {
            const u32 v = std::abs(l);
            if (!p.visible[v] && (l > 0) == (s == 0) && fixed[v] != 1) all = false;
        }
        if (all) a.plain_test[s][i] = 1;
        else a.bad[a.owner[i]][s] = 1;
    }
}

// The forced sign of each group. False: a group has no possible sign.
bool choose_signs(Problem &p, const Polarity &a, const u32 groups, std::string &detail) {
    p.sign.assign(groups, 0);
    for (u32 g = 0; g < groups; g++) {
        const bool plus = !a.bad[g][0], minus = !a.bad[g][1];
        if (!plus && !minus) {
            detail = "a clause forces two hidden variables";
            return false;
        }
        // Fewer tests: more of the group is definitions.
        p.sign[g] = plus && (!minus || a.tests[g][0] <= a.tests[g][1]) ? 1 : -1;
    }
    return true;
}

// A signed component label gives the relative orientations of hidden
// variables. Ask that each pair of hidden literals have opposite signs.
// Read the original rows: unit propagation can shorten a three-literal
// definition to an all-negative test, which need not satisfy this rule.
bool label_pairs(const Problem &p, const std::vector<std::vector<int>> &input, std::vector<int> &label,
                 std::vector<std::array<int, 3>> &triples) {
    std::vector<std::vector<int>> edges(p.n + 1);
    for (const auto &row : input) {
        std::array<int, 3> hidden{};
        u32 n = 0;
        for (int x : row) {
            if (p.visible[std::abs(x)]) continue;
            if (n == 3) return false;
            hidden[n++] = x;
        }
        if (n == 3) triples.push_back(hidden);
        if (n != 2) continue;
        const int a = std::abs(hidden[0]), b = std::abs(hidden[1]);
        const int parity = (hidden[0] < 0) == (hidden[1] < 0) ? -1 : 1;
        edges[a].push_back(parity * b);
        edges[b].push_back(parity * a);
    }
    std::vector<u32> queue;
    for (u32 v = 1; v <= p.n; ++v) {
        if (p.visible[v] || label[v]) continue;
        label[v] = v;
        queue.assign(1, v);
        for (u32 i = 0; i < queue.size(); ++i) {
            const u32 x = queue[i];
            for (int edge : edges[x]) {
                const u32 y = std::abs(edge);
                const int next = edge < 0 ? -label[x] : label[x];
                if (label[y] && label[y] != next) return false;
                if (!label[y]) label[y] = next, queue.push_back(y);
            }
        }
    }
    return true;
}

// Try to give a triple one positive head. This only proposes a renaming:
// an all-negative triple could also be legitimate. With two occurrences
// from one component, equal signs suggest both negative and a positive
// third. Opposite signs suggest a negative third. Validate the renamed
// formula from scratch before trusting any gate or clause.
bool orient_hidden(Problem &p, const std::vector<std::vector<int>> &input) {
    std::vector<int> label(p.n + 1), fixed(p.n + 1);
    std::vector<std::array<int, 3>> triples;
    if (!label_pairs(p, input, label, triples)) return false;
    auto require = [&](int lit) {
        auto &slot = fixed[std::abs(lit)];
        if (slot && slot != lit) return false;
        slot = lit;
        return true;
    };
    for (auto row : triples) {
        for (int &x : row) x = x < 0 ? -label[-x] : label[x];
        for (u32 i = 0; i < 3; ++i) {
            const int a = row[i], b = row[(i+1)%3], c = row[(i+2)%3];
            if (a == b && (!require(-a) || !require(c))) return false;
            if (a == -b && !require(-c)) return false;
        }
    }
    // Complementing a hidden variable is a bijection on its witnesses
    // for every fixed assignment to the visible variables.
    p.flipped.assign(p.n + 1, 0);
    for (auto &row : p.clauses) {
        for (int &x : row) {
            if (p.visible[std::abs(x)]) continue;
            const int component = label[std::abs(x)];
            if ((component < 0) != (fixed[std::abs(component)] < 0)) p.flipped[std::abs(x)] = 1, x = -x;
        }
    }
    return true;
}

// One attempt on small enough inputs. Bound the scratch graph by the
// input volume and charge the linear construction and sign census up front.
// The existing coverage loop may need many rounds, so debit it separately.
bool retry_signs(Problem &p, const std::vector<std::vector<int>> &input, Polarity &a, u32 groups,
                 std::vector<int> &seen, u64 loaded, u64 &work, u64 limit) {
    if (p.n + loaded > (1u << 20) || work >= limit) return false;
    const u64 cap = std::min<u64>({32'000'000, 64 * loaded, limit - work});
    const u64 fixed = 4 * (p.n + loaded), reserve = 3 * loaded;
    if (fixed + reserve > cap) return false;
    const u64 stop = work + cap;
    work += fixed;
    a = {};
    if (!orient_hidden(p, input)) return false;
    a = count_signs(p, groups);
    for (u32 s = 0; s < 2; ++s) {
        // fixed_gates visits at most one copy of each forcing body
        // and two of each covered row after the coverage loop.
        if (reserve > stop - work) throw Decline("orientation work limit");
        analyse_sign<true>(p, a, s, seen, work, stop - reserve);
    }
    std::string ignored;
    return choose_signs(p, a, groups, ignored);
}

// Sorts the clauses into those forcing a hidden variable (p.forcing), the
// tests of each group, and the clauses with no hidden variable (plain).
// Covered clauses are dropped.
void split_clauses(Problem &p, const Polarity &a, std::vector<std::vector<u32>> &group_tests,
                   std::vector<u32> &plain) {
    p.forcing.assign(p.n + 1, {});
    for (u32 i = 0; i < p.clauses.size(); i++) {
        const u32 g = a.owner[i];
        if (g == UINT32_MAX) {
            plain.push_back(i);
            continue;
        }
        const u32 s = p.sign[g] > 0 ? 0 : 1;
        if (a.covered[s][i]) continue;
        u32 forced = 0;
        for (int l : p.clauses[i]) {
            const u32 v = std::abs(l);
            if (!p.visible[v] && (l > 0) == (p.sign[g] > 0)) forced = v;
        }
        if (a.plain_test[s][i]) forced = 0;
        if (forced) p.forcing[forced].push_back(i);
        else group_tests[g].push_back(i);
    }
}

// One function per group with tests: the gates its tests need, dependencies
// first, and its visible support. False: the definitions are cyclic.
bool build_group_functions(Problem &p, std::vector<std::vector<u32>> &group_tests, u64 &work, std::string &detail) {
    const u32 n = p.n;
    std::vector<char> state(n + 1, 0); // 1: on the stack, 2: done
    std::vector<std::array<u32, 3>> stack;
    std::vector<int> mark(n + 1, -1);
    for (auto &tests : group_tests) {
        if (tests.empty()) continue; // always satisfiable
        Problem::Function f;
        f.tests = std::move(tests);
        const int tag = p.functions.size();
        auto see = [&](int l) {
            const u32 v = std::abs(l);
            if (mark[v] == tag) return;
            mark[v] = tag;
            f.support.push_back(v);
        };
        for (u32 t : f.tests) {
            for (int l : p.clauses[t]) {
                const u32 root = std::abs(l);
                if (p.visible[root]) {
                    see(l);
                    continue;
                }
                if (state[root] == 2) continue;
                state[root] = 1;
                stack.push_back({root, 0, 0});
                while (!stack.empty()) {
                    auto &[y, ci, li] = stack.back();
                    if (ci >= p.forcing[y].size()) {
                        state[y] = 2;
                        f.gates.push_back(y);
                        stack.pop_back();
                        continue;
                    }
                    const auto &c = p.clauses[p.forcing[y][ci]];
                    if (li >= c.size()) {
                        ci++, li = 0;
                        continue;
                    }
                    const int m = c[li++];
                    const u32 v = std::abs(m);
                    work++;
                    if (v == y) continue;
                    if (p.visible[v]) {
                        see(m);
                        continue;
                    }
                    if (state[v] == 1) {
                        detail = "cyclic definitions";
                        return false;
                    }
                    if (state[v] == 0) {
                        state[v] = 1;
                        stack.push_back({v, 0, 0});
                    }
                }
            }
        }
        p.functions.push_back(std::move(f));
    }
    return true;
}

// Clauses over visible variables only: one function per variable set.
void build_visible_functions(Problem &p, const std::vector<u32> &plain, u64 &work) {
    std::map<std::vector<u32>, u32> by_scope;
    for (u32 i : plain) {
        std::vector<u32> scope;
        for (int l : p.clauses[i]) scope.push_back(std::abs(l));
        std::sort(scope.begin(), scope.end());
        auto [it, fresh] = by_scope.try_emplace(scope, p.functions.size());
        if (fresh) {
            p.functions.emplace_back();
            p.functions.back().support = scope;
        }
        p.functions[it->second].tests.push_back(i);
        work += scope.size();
    }
}

// False: not the shape.
bool analyse(Problem &p, const std::vector<std::vector<int>> &input, u64 &work, std::string &detail,
             u64 limit = UINT64_MAX) {
    bool any_hidden = false;
    const u64 before = work;
    if (!load_clauses(p, input, work, any_hidden)) return true;
    const u64 loaded = work - before; // literals plus rows, before propagation
    if (!propagate_units(p, work)) return true;
    if (!any_hidden) {
        detail = "no hidden variable";
        return false;
    }
    const u32 groups = group_hidden(p);
    Polarity a = count_signs(p, groups);
    std::vector<int> seen(p.n + 1, 0);
    for (u32 s = 0; s < 2; s++) analyse_sign(p, a, s, seen, work);
    if (!choose_signs(p, a, groups, detail)) {
        if (!retry_signs(p, input, a, groups, seen, loaded, work, limit)) return false;
        detail.clear();
    }
    std::vector<std::vector<u32>> group_tests(groups);
    std::vector<u32> plain;
    split_clauses(p, a, group_tests, plain);
    if (!build_group_functions(p, group_tests, work, detail)) return false;
    build_visible_functions(p, plain, work);
    if (p.functions.empty()) {
        detail = "no constrained hidden group";
        return false;
    }
    if (p.functions.size() > max_functions) {
        detail = "too many functions";
        return false;
    }
    return true;
}

// Positions of the visible variables: the functions are taken one after
// another, each time the one with the largest share of its variables placed
// already, so that few are open at once. Functions over most variables
// would only tie everything together and do not steer.
std::vector<u32> arrange(const Problem &p, u32 &placed, u64 &work) {
    std::vector<u32> position(p.n + 1, UINT32_MAX);
    std::vector<u32> occurs(p.n + 1, 0);
    std::vector<char> present(p.n + 1, 0);
    u32 total = 0;
    for (const auto &f : p.functions)
        for (u32 v : f.support)
            if (!present[v]) present[v] = 1, total++;
    const u32 k = p.functions.size();
    std::vector<char> done(k, 0);
    std::vector<u32> have(k, 0);
    std::vector<std::vector<u32>> member(p.n + 1);
    for (u32 i = 0; i < k; i++) {
        const auto &s = p.functions[i].support;
        if (s.size() < 2 || 2 * s.size() > total) {
            done[i] = 1;
            continue;
        }
        for (u32 v : s) occurs[v]++, member[v].push_back(i);
    }
    placed = 0;
    while (true) {
        u32 best = UINT32_MAX;
        // Compare have/size as fractions; ties to the smaller function, then the earlier.
        for (u32 i = 0; i < k; i++) {
            if (done[i]) continue;
            if (best == UINT32_MAX) {
                best = i;
                continue;
            }
            const u64 a = u64(have[i]) * p.functions[best].support.size();
            const u64 b = u64(have[best]) * p.functions[i].support.size();
            if (a > b || (a == b && p.functions[i].support.size() < p.functions[best].support.size())) best = i;
        }
        work += k;
        if (best == UINT32_MAX) break;
        done[best] = 1;
        std::vector<u32> rest;
        for (u32 v : p.functions[best].support) {
            occurs[v]--;
            if (position[v] == UINT32_MAX) rest.push_back(v);
        }
        // Variables no later function shares first.
        std::stable_sort(rest.begin(), rest.end(), [&](u32 a, u32 b) { return occurs[a] < occurs[b]; });
        for (u32 v : rest) {
            position[v] = placed++;
            for (u32 i : member[v]) have[i]++;
            work += member[v].size();
        }
    }
    for (u32 v = 1; v <= p.n; v++)
        if (present[v] && position[v] == UINT32_MAX) position[v] = placed++;
    return position;
}

#include "split.inc"
#include "cardinality.inc"

// The assignments under which literal l is false. A hidden literal of the
// forced sign is false where it is not forced.
u32 false_when(const Problem &p, const std::vector<u32> &position, Bdd &bdd, const std::vector<u32> &value,
               int l) {
    const u32 v = std::abs(l);
    if (p.visible[v]) return bdd.literal(position[v], l < 0);
    return (l > 0) == (p.sign[p.group[v]] > 0) ? bdd.neg(value[v]) : value[v];
}

// After omitting the forced head, (x | a), (!x | b) force it
// on ITE(x,!b,!a). The optional resolvent (a | b) adds no cases.
// Missing a or b is the constant false. Require an exact clause match.
std::optional<u32> selector(const Problem &p, const std::vector<u32> &position, Bdd &bdd,
                            const std::vector<u32> &value, u32 y) {
    const auto &cs = p.forcing[y];
    if (cs.size() < 2 || cs.size() > 3) return {};
    std::array<std::array<int, 2>, 3> other{};
    for (u32 j = 0; j < cs.size(); j++) {
        const auto &c = p.clauses[cs[j]];
        if (c.size() > 3) return {};
        u32 k = 0;
        for (int l : c) {
            if (u32(std::abs(l)) == y) continue;
            if (k >= 2) return {};
            other[j][k++] = l;
        }
    }
    for (u32 j = 0; j < cs.size(); j++) {
        for (u32 k = j + 1; k < cs.size(); k++) {
            for (u32 i = 0; i < 2; i++) {
                const int x = other[j][i];
                if (!x || !p.visible[std::abs(x)]) continue;
                const u32 t = other[k][0] == -x ? 0 : 1;
                if (other[k][t] != -x) continue;
                int a = other[j][1 - i], b = other[k][1 - t];
                if (cs.size() == 3) {
                    auto [left, right] = other[3 - j - k];
                    if (!((left == a && right == b) || (left == b && right == a))) continue;
                }
                if (x < 0) std::swap(a, b);
                const u32 lo = a ? false_when(p, position, bdd, value, a) : 1;
                const u32 hi = b ? false_when(p, position, bdd, value, b) : 1;
                return bdd.choose(position[std::abs(x)], lo, hi);
            }
        }
    }
    return {};
}

// A wide private suffix can make intermediate gate BDDs much larger
// than the final functions. Do not retain a gate beyond its last use.
// Disabled (empty) unless selectors are composed.
struct GateUses {
    const Problem &p;
    std::vector<u32> &value;
    u64 &work;
    const u64 limit;
    std::vector<u32> uses;
    bool enabled() const { return !uses.empty(); }
    void references(u32 y, u32 c, bool adding) {
        work += p.clauses[c].size();
        if (work > limit) throw Decline("work limit");
        for (int l : p.clauses[c]) {
            const u32 v = std::abs(l);
            if (v == y || p.visible[v]) continue;
            if (adding) uses[v]++;
            else if (!--uses[v]) value[v] = 0;
        }
    }
    void add(const Problem::Function &f) {
        if (!enabled()) return;
        for (u32 y : f.gates)
            for (u32 c : p.forcing[y]) references(y, c, true);
        for (u32 c : f.tests) references(0, c, true);
    }
    void release_gate(u32 y) {
        if (!enabled()) return;
        for (u32 c : p.forcing[y]) references(y, c, false);
    }
    void release_test(u32 c) {
        if (enabled()) references(0, c, false);
    }
};

// Build a BDD for each function over the visible positions. Preserve true
// roots when matching one private range to each function.
bool build_bdds(const Problem &p, const std::vector<u32> &position, Bdd &bdd, Stats &stats,
                std::vector<u32> &roots, bool retain, bool selectors, u64 limit) {
    std::vector<u32> value(p.n + 1, 0); // BDD of a gate while its function is built
    roots.reserve(p.functions.size());
    auto refute = [&](const std::vector<int> &clause, u32 skip) {
        // The assignments under which every other literal is false.
        u32 a = 1;
        for (int l : clause) {
            if (u32(std::abs(l)) == skip) continue;
            a = bdd.conj(a, false_when(p, position, bdd, value, l));
            if (!a) break;
        }
        return a;
    };
    GateUses uses{p, value, stats.work, limit, std::vector<u32>(selectors ? p.n + 1 : 0, 0)};
    for (const auto &f : p.functions) {
        uses.add(f);
        std::vector<u32 *> live;
        auto collect = [&](u32 *extra) {
            if (!bdd.wants_collection()) return;
            live.clear();
            for (u32 &r : roots) live.push_back(&r);
            for (u32 y : f.gates) live.push_back(&value[y]);
            if (extra) live.push_back(extra);
            bdd.collect(live);
        };
        for (u32 y : f.gates) {
            const auto direct = selectors ? selector(p, position, bdd, value, y) : std::nullopt;
            u32 r = direct.value_or(0);
            if (!direct) {
                for (u32 c : p.forcing[y]) {
                    r = bdd.disj(r, refute(p.clauses[c], y));
                    if (r == 1) break;
                }
            }
            value[y] = r;
            uses.release_gate(y);
            stats.gates++;
            collect(nullptr);
        }
        u32 r = 1;
        for (u32 c : f.tests) {
            r = bdd.conj(r, bdd.neg(refute(p.clauses[c], 0)));
            if (!r) break;
            uses.release_test(c);
            collect(&r);
        }
        for (u32 y : f.gates) value[y] = 0;
        if (!r) return false;
        if (r != 1 || retain) roots.push_back(r);
        collect(nullptr);
    }
    std::vector<u32 *> live;
    for (u32 &r : roots) live.push_back(&r);
    bdd.collect(live);
    return true;
}

// The first and last variable of each root's BDD. Shared nodes belong to the
// range of each function that reaches them.
void variable_ranges(const Bdd &bdd, const std::vector<u32> &roots, u64 &work, const u64 limit,
                     std::vector<u32> &first, std::vector<u32> &last) {
    const u32 k = roots.size();
    first.assign(k, UINT32_MAX);
    last.assign(k, 0);
    std::vector<char> seen(bdd.nodes.size(), 0);
    std::vector<u32> stack;
    for (u32 c = 0; c < k; c++) {
        std::fill(seen.begin(), seen.end(), 0);
        work += bdd.nodes.size() / 64 + 1;
        stack.push_back(roots[c]);
        while (!stack.empty()) {
            const u32 a = stack.back();
            stack.pop_back();
            if (a < 2 || seen[a]) continue;
            seen[a] = 1;
            work++;
            first[c] = std::min(first[c], bdd.nodes[a].var);
            last[c] = std::max(last[c], bdd.nodes[a].var);
            stack.push_back(bdd.nodes[a].lo);
            stack.push_back(bdd.nodes[a].hi);
        }
    }
    if (work > limit) throw Decline("work limit");
}

// Counts the visible assignments that satisfy all roots, layer by layer: a
// state is the tuple of nodes of the open functions, its number the count of
// assignments of the earlier variables reaching it. A layer that does not fit
// in memory is not built: the layer before it is cut into slices, and each
// slice is swept to the end on its own. States of different slices no longer
// merge, so this costs work, not exactness. Counts are little-endian words.
class Sweep {
  public:
    Sweep(const Bdd &bdd_, const std::vector<u32> &roots_, const std::vector<u32> &first_,
          const std::vector<u32> &last_, const u32 nx_, u64 &work_, const u64 limit_, Stats &stats_)
        : bdd(bdd_), roots(roots_), first(first_), last(last_), nx(nx_), k(roots_.size()), words(nx_ / 64 + 1),
          work(work_), limit(limit_), stats(stats_), opens(nx_ + 1), total(words, 0), source(k), target(k) {
        for (u32 level = 0; level < nx; level++)
            for (u32 c = 0; c < k; c++)
                if (first[c] <= level && level < last[c]) opens[level + 1].push_back(c);
    }

    mpz_class run() {
        std::vector<u64> start(words, 0);
        start[0] = 1;
        sweep(0, nullptr, start.data(), 1);
        mpz_class result;
        mpz_import(result.get_mpz_t(), words, -1, 8, 0, 0, total.data());
        return result;
    }

  private:
    struct Layer {
        std::vector<u32> keys;
        std::vector<u64> counts;
        u64 bytes() const { return 4 * keys.capacity() + 8 * counts.capacity(); }
    };
    static constexpr size_t pieces = 8; // slices of a layer whose successor does not fit

    const Bdd &bdd;
    const std::vector<u32> &roots, &first, &last;
    const u32 nx, k, words;
    u64 &work;
    const u64 limit;
    Stats &stats;
    std::vector<std::vector<u32>> opens; // the functions open after each variable; opens[0]: before the first
    std::vector<u64> total;
    u64 held = 0; // bytes of the layers of the unfinished sweeps
    std::vector<u32> slot, tuple, touched;
    std::vector<int> source, target;

    void add(u64 *sum, const u64 *term) const {
        unsigned char carry = 0;
        for (u32 w = 0; w < words; w++) {
            const u64 x = sum[w] + term[w];
            const unsigned char c1 = x < term[w];
            sum[w] = x + carry;
            carry = c1 | (sum[w] < x);
        }
    }

    // Makes room for one more state in next. Grows by a quarter, not by
    // doubling: the layers are most of the memory. The old and the new block
    // exist together while a vector moves. False: over the memory limit.
    bool room(Layer &next, const size_t states, const size_t width, const size_t kn, const u64 fixed) const {
        if (next.counts.capacity() >= (states + 1) * words && next.keys.capacity() >= (states + 1) * kn)
            return true;
        const size_t want = std::min<size_t>(2 * width, states + states / 4 + 1024);
        const u64 moving = (4 * kn + 8 * words) * (u64(want) + states);
        if (fixed + moving > max_sweep_bytes) return false;
        next.keys.reserve(want * kn);
        next.counts.reserve(want * words);
        return true;
    }

    // Sets the variable at level both ways in each of the width states and
    // merges equal successors into next. False: next does not fit.
    bool advance(const u32 level, const u32 *keys, const u64 *counts, const size_t width, Layer &next) {
        const auto &open = opens[level], &next_open = opens[level + 1];
        touched.clear();
        std::fill(source.begin(), source.end(), -1);
        std::fill(target.begin(), target.end(), -1);
        for (u32 i = 0; i < open.size(); i++) source[open[i]] = i;
        for (u32 i = 0; i < next_open.size(); i++) target[next_open[i]] = i;
        for (u32 c = 0; c < k; c++)
            if (first[c] <= level && level <= last[c]) touched.push_back(c);
        const size_t kp = open.size(), kn = next_open.size();
        const u64 step = 2 * width * (touched.size() + 1);
        if (step > limit - std::min(limit, work)) throw Decline("work limit");
        work += step;
        size_t capacity = 1024;
        while (capacity < 4 * width) capacity <<= 1;
        const u64 fixed = held + 4 * capacity;
        if (fixed > max_sweep_bytes) return false;
        slot.assign(capacity, UINT32_MAX);
        next.keys.clear();
        next.counts.clear();
        tuple.assign(kn + 1, 0);
        u32 made = 0;
        for (size_t s = 0; s < width; s++) {
            for (int bit = 0; bit < 2; bit++) {
                bool dead = false;
                for (u32 c : touched) {
                    u32 a = source[c] >= 0 ? keys[s * kp + source[c]] : roots[c];
                    if (a >= 2 && bdd.nodes[a].var == level) a = bit ? bdd.nodes[a].hi : bdd.nodes[a].lo;
                    if (!a) {
                        dead = true;
                        break;
                    }
                    if (target[c] >= 0) tuple[target[c]] = a;
                }
                if (dead) continue;
                u64 h = 1469598103934665603ULL;
                for (size_t i = 0; i < kn; i++) h = mix(h, tuple[i], i);
                size_t at = h & (capacity - 1);
                while (true) {
                    const u32 e = slot[at];
                    if (e == UINT32_MAX) {
#ifdef GANAK_POLARITY_SLICE_STATES // tests: slice whenever a layer passes this width
                        if (made >= GANAK_POLARITY_SLICE_STATES && width > 1) return false;
#endif
                        if (!room(next, made, width, kn, fixed)) return false;
                        slot[at] = made++;
                        next.keys.insert(next.keys.end(), tuple.begin(), tuple.begin() + kn);
                        next.counts.insert(next.counts.end(), counts + s * words, counts + (s + 1) * words);
                        break;
                    }
                    if (!kn || !std::memcmp(&next.keys[size_t(e) * kn], tuple.data(), 4 * kn)) {
                        add(&next.counts[size_t(e) * words], counts + s * words);
                        break;
                    }
                    at = (at + 1) & (capacity - 1);
                }
            }
        }
        const u64 now = next.counts.size() / words;
        stats.states += now;
        stats.peak = std::max(stats.peak, now);
        return true;
    }

    // Sweeps the given states of a layer to the end. The first step reads the
    // caller's layer, the later ones this call's own.
    void sweep(u32 level, const u32 *keys, const u64 *counts, size_t width) {
        Layer own;
        while (width) {
            if (level == nx) {
                // No function is open after the last variable: one state.
                add(total.data(), counts);
                break;
            }
            Layer next;
            if (advance(level, keys, counts, width, next)) {
                held -= own.bytes();
                own = std::move(next);
                held += own.bytes();
                keys = own.keys.data(), counts = own.counts.data(), width = own.counts.size() / words;
                level++;
                continue;
            }
            Layer().keys.swap(next.keys), Layer().counts.swap(next.counts);
            if (width == 1) throw Decline("out of memory");
            stats.slices++;
            const size_t kp = opens[level].size();
            const size_t part = (width + pieces - 1) / pieces;
            for (size_t from = 0; from < width; from += part)
                sweep(level, keys + from * kp, counts + from * words, std::min(part, width - from));
            break;
        }
        held -= own.bytes();
    }
};

// A sweep can reuse the join BDDs in their current order. At a given
// layer, each function contributes one nonzero residual node to the state.
// Multiplying the numbers of possible residuals overcounts compatible
// tuples, giving a conservative work bound without enumerating any tuples.
struct SweepBound {
    std::vector<u32> first, last;
    std::vector<u64> widths;
    std::vector<u32> earliest;
    std::vector<int> delta;

    SweepBound(u32 nx, size_t nodes) : widths(nx, 1), earliest(nodes), delta(nx + 1) {}

    u64 include(const Bdd &bdd, u32 root) {
        // Indices decrease along edges. A node is a possible residual from
        // just after its earliest parent through its own test, skipped
        // levels included. Terminal one stays available to the end.
        std::fill(earliest.begin(), earliest.end(), UINT32_MAX);
        std::fill(delta.begin(), delta.end(), 0);
        earliest[root] = 0;
        first.push_back(bdd.nodes[root].var);
        last.push_back(0);
        for (u32 a = root; a >= 2; --a) {
            if (earliest[a] == UINT32_MAX) continue;
            const auto &node = bdd.nodes[a];
            last.back() = std::max(last.back(), node.var);
            ++delta[earliest[a]];
            --delta[node.var + 1];
            for (u32 child : {node.lo, node.hi})
                earliest[child] = std::min(earliest[child], node.var + 1);
        }
        if (earliest[1] != UINT32_MAX) ++delta[earliest[1]];
        int live = 0;
        u64 width = 1, peak = 0;
        for (u32 j = 0; j < widths.size(); ++j) {
            live += delta[j];
            widths[j] = std::min<u64>(UINT32_MAX, widths[j] * live);
            width = std::min(2 * width, widths[j]);
            peak = std::max(peak, width);
        }
        return peak;
    }

    bool fits(u64 peak, size_t functions) const {
        // Use the peak, even when a layer contracts. Each buffer is
        // reserved for at most twice its input width. Three can coexist
        // during reallocation. Hash slots need at most max(1024, 8*peak).
        // 512 levels, 4096 functions and UINT32_MAX states per level
        // keep the memory and work bounds inside 64 bits.
        const u64 row = 4 * functions + 8 * (widths.size() / 64 + 1);
        return 4096 + peak * (32 + 6 * row) <= max_sweep_bytes;
    }

    std::pair<u64, bool> estimate() const {
        u64 width = 1, total = 0, peak = 0;
        for (u32 j = 0; j < widths.size(); ++j) {
            width = std::min(2 * width, widths[j]);
            peak = std::max(peak, width);
            u32 touched = 0;
            for (u32 i = 0; i < first.size(); ++i)
                if (first[i] <= j && j <= last[i]) ++touched;
            total += 2 * width * (touched + 1);
        }
        return {total, fits(peak, first.size())};
    }
};

// Keep the original sweep order for declines that can still afford a retry.
struct Route {
    std::vector<u32> arranged, position;
    Split split;
    CardPlan card;
    u32 free_vars = 0;
    bool join() const { return !split.start.empty() || card.valid(); }
};

Route prepare(const Problem &p, Stats &stats, u64 limit, bool weighted, PlanObserver on_plan) {
    Route route;
    auto &work = stats.work;
    route.arranged = arrange(p, stats.visible, work);
    stats.functions = p.functions.size();
    route.split = split_order(p, route.arranged, stats.visible, weighted, work);
    if (work > limit) throw Decline("work limit");
    const char *method = "split";
    if (route.split.start.empty()) {
        if (weighted) throw Decline("large shared support");
        route.card = card_plan(p, route.arranged, stats.visible, work, limit, method);
    }
    if (on_plan) on_plan(Stage::Plan, method, work);
    if (route.join()) {
        const auto &order = route.card.valid() ? route.card.order : route.split.order;
        route.position = route.arranged;
        for (u32 j = 0; j < stats.visible; j++) route.position[order[j]] = j;
    }
    // A reordering only permutes placed variables.
    for (u32 v = 1; v <= p.n; v++)
        if (p.visible[v] && route.arranged[v] == UINT32_MAX) route.free_vars++;
    return route;
}

void clear_join_stats(Stats &stats) {
    stats.polynomial = false;
    stats.shared = 0;
    stats.states = stats.peak = stats.slices = 0;
}

std::optional<SweepBound> choose_sweep(const Bdd &bdd, const std::vector<u32> &roots, Stats &stats,
                                       u64 limit, const PolynomialJoin::Forecast &plan, PlanObserver on_plan) try {
    const u64 slack = limit - stats.work - plan.work;
    const u64 probe = u64(roots.size()) * (stats.visible + bdd.nodes.size());
    // Reserve the join, including memoization, in case the sweep cannot
    // allocate its buffers. The probe itself must also pay for its work.
    if (probe >= plan.work || probe + plan.suffix_bound > slack) return {};
    SweepBound bound(stats.visible, bdd.nodes.size());
    for (u32 root : roots) {
        stats.work += stats.visible + bdd.nodes.size();
        // Each nonzero root has at least one live residual at every
        // level. The product and its doubling bound can only increase.
        // Stop when even the prefix cannot certify a fit in memory.
        const u64 peak = bound.include(bdd, root);
        if (bound.first.size() < roots.size() && !bound.fits(peak, roots.size())) return {};
    }
    const auto [work, fits] = bound.estimate();
    if (on_plan) on_plan(Stage::Prediction, fits ? "sweep-upper" : "sweep-unsliced", work);
    if (!fits || work >= plan.work - probe || work > slack - probe - plan.suffix_bound) return {};
    return bound;
} catch (const std::bad_alloc &) {
    return {};
}

mpz_class count_card(const CardPlan &card, const Bdd &bdd, const std::vector<u32> &roots,
                     Stats &stats, u64 limit, PlanObserver on_plan, u64 join_limit) {
    PolynomialJoin join(card, bdd.nodes, roots, stats, limit, join_limit, on_plan);
    const auto plan = join.forecast();
    if (auto bound = choose_sweep(bdd, roots, stats, limit, plan, on_plan)) {
        Stats candidate = stats;
        clear_join_stats(candidate);
        candidate.before_sweep = stats.work;
        if (on_plan) on_plan(Stage::Sweep, "sweep-reuse", stats.work);
        // Preserve the join even if an allocation or a forced test slice
        // invalidates the no-slicing assumption. Charge any work completed.
        const u64 trial_limit = limit - plan.work - plan.suffix_bound;
        try {
            auto result = Sweep(bdd, roots, bound->first, bound->last, stats.visible,
                                stats.work, trial_limit, candidate).run();
            candidate.work = stats.work;
            stats = candidate;
            return result;
        } catch (const std::bad_alloc &) {
        } catch (const Decline &) {
        }
        if (on_plan) on_plan(Stage::Plan, "polynomial-retry", stats.work);
    }
    return join.count(plan);
}

mpz_class count_join(const Problem &p, const Route &route, Stats &stats, u64 limit,
                     const Prices *prices, PlanObserver on_plan, u64 join_limit) {
    Bdd bdd(stats.work, limit);
    std::vector<u32> roots;
    const bool selectors = route.card.valid() || route.split.block;
    if (!build_bdds(p, route.position, bdd, stats, roots, true, selectors, limit)) return 0;
    stats.nodes = bdd.nodes.size();
    stats.build_work = stats.work;
    bdd.release_tables();
    if (!route.split.start.empty()) {
        stats.shared = route.split.shared;
        SplitCounter counter{route.split, bdd.nodes, roots, stats, limit};
        if (prices) return counter.weighted(*prices, p.visible, route.position);
        return counter.blocks();
    }
    return count_card(route.card, bdd, roots, stats, limit, on_plan, join_limit);
}

mpz_class count_sweep(const Problem &p, const Route &route, Stats &stats, u64 limit, PlanObserver on_plan) {
    stats.before_sweep = stats.work;
    if (on_plan) on_plan(Stage::Sweep, stats.fallback ? "sweep-fallback" : "direct-sweep", stats.work);
    Bdd bdd(stats.work, limit);
    std::vector<u32> roots;
    if (!build_bdds(p, route.arranged, bdd, stats, roots, false, false, limit)) return 0;
    stats.nodes = bdd.nodes.size();
    stats.build_work = stats.work;
    bdd.release_tables();
    std::vector<u32> first, last;
    variable_ranges(bdd, roots, stats.work, limit, first, last);
    return Sweep(bdd, roots, first, last, stats.visible, stats.work, limit, stats).run();
}

} // namespace

std::optional<Order> order(const u32 n, const std::vector<std::vector<int>> &input, const std::vector<char> &visible,
                           const u64 limit, u64 &work) try {
    Problem p{n, visible, {}, {}, {}, {}, {}};
    std::string detail;
    if (!analyse(p, input, work, detail, limit) || work > limit) return {};
    Order o;
    o.position.assign(n + 1, UINT32_MAX);
    o.rank.assign(n + 1, UINT32_MAX);
    o.cone.assign(n + 1, UINT32_MAX);
    o.fixed.assign(n + 1, 0);
    for (int l : p.units) o.fixed[std::abs(l)] = l;
    o.forced.assign(n + 1, 0);
    for (u32 v = 1; v <= n; v++) {
        if (visible[v]) continue;
        if (o.fixed[v]) o.forced[v] = o.fixed[v];
        else if (v < p.group.size() && p.group[v] < p.sign.size())
            o.forced[v] = ((p.sign[p.group[v]] > 0) != (!p.flipped.empty() && p.flipped[v])) ? (int)v : -(int)v;
        else o.forced[v] = (int)v;
    }
    u32 next = 0;
    if (!p.unsat) {
        u32 placed = 0;
        o.position = arrange(p, placed, work);
        // Depth first over the forcing clauses: a variable is numbered after those that its clauses read. A cycle, which
        // only variables that no test needs can be on, is cut where it is met.
        std::vector<char> state(n + 1, 0);
        std::vector<std::array<u32, 3>> stack;
        auto cone = [&](u32 y, u32 at) {
            if (at != UINT32_MAX && (o.cone[y] == UINT32_MAX || o.cone[y] < at)) o.cone[y] = at;
        };
        for (u32 root = 1; root <= n; root++) {
            if (visible[root] || state[root] || o.fixed[root]) continue;
            state[root] = 1;
            stack.push_back({root, 0, 0});
            while (!stack.empty()) {
                auto &[y, ci, li] = stack.back();
                if (ci >= p.forcing[y].size()) {
                    const u32 done = y;
                    state[done] = 2;
                    o.rank[done] = next++;
                    stack.pop_back();
                    if (!stack.empty()) cone(stack.back()[0], o.cone[done]);
                    continue;
                }
                const auto &c = p.clauses[p.forcing[y][ci]];
                if (li >= c.size()) {
                    ci++, li = 0;
                    continue;
                }
                const u32 v = std::abs(c[li++]);
                if (++work > limit) return {};
                if (v == y) continue;
                if (visible[v]) cone(y, o.position[v]);
                else if (state[v] == 2) cone(y, o.cone[v]);
                else if (state[v] == 0) {
                    state[v] = 1;
                    stack.push_back({v, 0, 0});
                }
            }
        }
    }
    // What unit propagation fixed leaves first, in the order of the propagation
    for (size_t i = p.units.size(); i-- > 0;) {
        const u32 v = std::abs(p.units[i]);
        if (!visible[v]) o.rank[v] = next++;
    }
    return o;
} catch (const Decline &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}

std::optional<mpz_class> count(const u32 n, const std::vector<std::vector<int>> &input,
                               const std::vector<char> &visible, const u64 limit, Stats &stats,
                               std::string &detail, const Prices *prices, PlanObserver on_plan, u64 join_limit) try {
    u64 &work = stats.work;
    Problem p{n, visible, {}, {}, {}, {}, {}};
    if (!analyse(p, input, work, detail, limit)) return {};
    if (p.unsat) return mpz_class(0);
    // Leave ordinary weighted formulas to preprocessing when the hidden
    // groups impose no conditions and only visible clauses remain.
    if (prices && std::none_of(p.functions.begin(), p.functions.end(),
                               [](const auto &f) { return !f.gates.empty(); }))
        throw Decline("no constrained hidden group");
    stats.shape = true;
    if (work > limit) throw Decline("work limit");
    const auto route = prepare(p, stats, limit, prices != nullptr, on_plan);
    if (route.join()) {
        try {
            mpz_class answer = count_join(p, route, stats, limit, prices, on_plan, join_limit);
            // The weighted split already sums the prices of free variables.
            if (!prices) answer <<= route.free_vars;
            return answer;
        } catch (const Decline &e) {
            // Weighted joins have no sweep fallback. Never retry spent work.
            if (prices || work > limit || std::string_view(e.what()) == "work limit") throw;
            detail = e.what();
            stats.fallback = true;
            stats.gates = 0;
            clear_join_stats(stats);
        }
    }
    mpz_class result = count_sweep(p, route, stats, limit, on_plan);
    result <<= route.free_vars;
    return result;
} catch (const Decline &e) {
    detail = e.what();
    return {};
} catch (const std::bad_alloc &) {
    detail = "out of memory";
    return {};
}

} // namespace GanakInt::polarity
