// SPDX-License-Identifier: MIT
#include "count.hpp"

#include <algorithm>
#include <array>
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

    bool wants_collection() const { return nodes.size() > threshold; }
    // Keeps what the roots reach and renumbers the roots.
    void collect(const std::vector<u32 *> &roots) {
        std::vector<u32> map(nodes.size(), 0);
        std::vector<u32> stack;
        map[0] = map[1] = 1;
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
        threshold = std::max<u64>(GANAK_POLARITY_COLLECT, 2 * nodes.size());
    }

    // Only the nodes are read from here on.
    void release_tables() {
        std::vector<u32>().swap(table);
        std::vector<std::array<u32, 3>>().swap(and_cache);
        std::vector<std::array<u32, 2>>().swap(not_cache);
        nodes.shrink_to_fit();
    }

  private:
    u64 &work;
    const u64 limit;
    u64 threshold = GANAK_POLARITY_COLLECT;
    std::vector<u32> table;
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
};

u32 find(std::vector<u32> &parent, u32 x) {
    while (parent[x] != x) x = parent[x] = parent[parent[x]];
    return x;
}

// False: not the shape.
bool analyse(Problem &p, const std::vector<std::vector<int>> &input, u64 &work, std::string &detail) {
    const u32 n = p.n;
    std::vector<u32> parent(n + 1);
    std::iota(parent.begin(), parent.end(), 0);
    std::vector<int> seen(n + 1, 0);
    bool any_hidden = false;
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
            return true;
        }
        p.clauses.push_back(std::move(row));
    }
    // Unit propagation: a forced gate output would otherwise look like a
    // second forced literal in the clauses of its gate.
    {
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
                return true;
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
                    return true;
                }
                value[std::abs(open)] = open, queue.push_back(std::abs(open));
            }
        }
        if (!queue.empty()) {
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
        }
    }
    for (const auto &row : p.clauses) {
        u32 first = 0;
        for (int l : row) {
            const u32 v = std::abs(l);
            if (p.visible[v]) continue;
            if (first) parent[find(parent, v)] = find(parent, first);
            else first = v;
        }
    }
    if (!any_hidden) {
        detail = "no hidden variable";
        return false;
    }
    // Groups of hidden variables, and for each the clauses with one of them.
    p.group.assign(n + 1, UINT32_MAX);
    std::vector<u32> id(n + 1, UINT32_MAX);
    u32 groups = 0;
    for (u32 v = 1; v <= n; v++) {
        if (p.visible[v]) continue;
        const u32 r = find(parent, v);
        if (id[r] == UINT32_MAX) id[r] = groups++;
        p.group[v] = id[r];
    }
    // With s the forced sign, a clause is covered, and left out, if it has
    // a hidden literal of the other sign, on y, such that
    // every clause forcing y (covered ones force nothing) has the complement
    // of another of its literals:
    // in the least model y is forced, and then that literal is true, or it
    // is not, and then the literal on y is: the clause holds there by itself. This is the other direction
    // of a gate that is defined both ways (sorters).
    // bad[g][s]: some clause with two hidden literals of sign s is not covered.
    std::vector<std::array<char, 2>> bad(groups, {0, 0});
    std::vector<std::array<u32, 2>> tests(groups, {0, 0});
    std::vector<u32> owner(p.clauses.size(), UINT32_MAX);
    std::array<std::vector<char>, 2> covered, plain_test;
    // heads[s]: per variable, the clauses whose only hidden literal of sign s is on it.
    std::array<std::vector<std::vector<u32>>, 2> heads;
    for (u32 s = 0; s < 2; s++) heads[s].resize(n + 1), covered[s].assign(p.clauses.size(), 0), plain_test[s].assign(p.clauses.size(), 0);
    std::vector<std::array<u32, 2>> hidden(p.clauses.size(), {0, 0});
    for (u32 i = 0; i < p.clauses.size(); i++) {
        u32 pos = 0, neg = 0, g = UINT32_MAX, last_pos = 0, last_neg = 0;
        for (int l : p.clauses[i]) {
            const u32 v = std::abs(l);
            if (p.visible[v]) continue;
            g = p.group[v];
            if (l > 0) pos++, last_pos = v;
            else neg++, last_neg = v;
        }
        owner[i] = g;
        hidden[i] = {pos, neg};
        if (g == UINT32_MAX) continue;
        if (pos == 1) heads[0][last_pos].push_back(i);
        if (neg == 1) heads[1][last_neg].push_back(i);
        if (!pos) tests[g][0]++;
        if (!neg) tests[g][1]++;
    }
    for (u32 s = 0; s < 2; s++) {
        // Covered clauses force nothing, so passes repeat until none is found.
        std::vector<std::vector<u32>> backs(n + 1); // covered clauses, by their y
        std::vector<u32> open;
        for (u32 i = 0; i < p.clauses.size(); i++)
            if (owner[i] != UINT32_MAX && hidden[i][1 - s]) open.push_back(i);
        for (bool again = true; again;) {
            again = false;
            std::vector<u32> rest;
            for (u32 i : open) {
                const auto &c = p.clauses[i];
                for (int l : c) seen[std::abs(l)] = l;
                for (int l : c) {
                    const u32 y = std::abs(l);
                    if (p.visible[y] || (l > 0) == (s == 0) || heads[s][y].size() > max_heads) continue;
                    bool all = true;
                    for (u32 j : heads[s][y]) {
                        if (covered[s][j]) continue;
                        bool hit = false;
                        for (int m : p.clauses[j]) {
                            const u32 v = std::abs(m);
                            work++;
                            if (v != y && seen[v] == -m) {
                                hit = true;
                                break;
                            }
                        }
                        if (!hit) {
                            all = false;
                            break;
                        }
                    }
                    if (all) {
                        covered[s][i] = 1;
                        backs[y].push_back(i);
                        break;
                    }
                }
                for (int l : c) seen[std::abs(l)] = 0;
                if (covered[s][i]) again = true;
                else rest.push_back(i);
            }
            open = std::move(rest);
        }
        std::vector<u32> wide;
        for (u32 i = 0; i < p.clauses.size(); i++)
            if (owner[i] != UINT32_MAX && hidden[i][s] > 1 && !covered[s][i]) wide.push_back(i);
        if (wide.empty()) continue;
        // A gate defined both ways has one value in every model, that of the
        // least model, if its inputs do. A clause whose hidden literals of
        // sign s are all on such gates is a test of the least model.
        // Both ways: the covered clauses of y say that y implies the body of
        // a forcing clause. Recognised: every forcing clause has one other
        // literal and one covered clause has only complements of those (or);
        // or one forcing clause, and a covered binary clause per literal (and).
        std::vector<char> fixed(n + 1, 0);
        std::vector<u32> pending(n + 1, 0), ready;
        std::vector<std::vector<u32>> users(n + 1);
        for (u32 y = 1; y <= n; y++) {
            if (p.visible[y] || backs[y].empty()) continue;
            std::vector<u32> kept;
            for (u32 j : heads[s][y])
                if (!covered[s][j]) kept.push_back(j);
            if (kept.empty() || kept.size() > max_heads) continue;
            bool complete = false;
            // seen: complements of the body literals.
            auto mark = [&](u32 j, bool set) {
                for (int m : p.clauses[j])
                    if (u32(std::abs(m)) != y) seen[std::abs(m)] = set ? -m : 0;
            };
            if (kept.size() == 1) {
                const auto &d = p.clauses[kept[0]];
                mark(kept[0], true);
                u32 found = 0;
                for (u32 b : backs[y]) {
                    const auto &c = p.clauses[b];
                    work += c.size();
                    if (c.size() != 2) continue;
                    const int other = u32(std::abs(c[0])) == y ? c[1] : c[0];
                    if (seen[std::abs(other)] == other) seen[std::abs(other)] = 0, found++;
                }
                complete = found + 1 == d.size();
                mark(kept[0], false);
            }
            if (!complete) {
                bool single = true;
                for (u32 j : kept) single &= p.clauses[j].size() == 2;
                if (single) {
                    for (u32 j : kept) mark(j, true);
                    for (u32 b : backs[y]) {
                        bool inside = true;
                        for (int m : p.clauses[b]) {
                            work++;
                            if (u32(std::abs(m)) != y && seen[std::abs(m)] != m) inside = false;
                        }
                        if (inside) complete = true;
                    }
                    for (u32 j : kept) mark(j, false);
                }
            }
            if (!complete) continue;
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
        for (u32 i : wide) {
            bool all = true;
            for (int l : p.clauses[i]) {
                const u32 v = std::abs(l);
                if (!p.visible[v] && (l > 0) == (s == 0) && fixed[v] != 1) all = false;
            }
            if (all) plain_test[s][i] = 1;
            else bad[owner[i]][s] = 1;
        }
    }
    p.sign.assign(groups, 0);
    for (u32 g = 0; g < groups; g++) {
        const bool plus = !bad[g][0], minus = !bad[g][1];
        if (!plus && !minus) {
            detail = "a clause forces two hidden variables";
            return false;
        }
        // Fewer tests: more of the group is definitions.
        p.sign[g] = plus && (!minus || tests[g][0] <= tests[g][1]) ? 1 : -1;
    }
    p.forcing.assign(n + 1, {});
    std::vector<std::vector<u32>> group_tests(groups);
    std::vector<u32> plain;
    for (u32 i = 0; i < p.clauses.size(); i++) {
        const u32 g = owner[i];
        if (g == UINT32_MAX) {
            plain.push_back(i);
            continue;
        }
        if (covered[p.sign[g] > 0 ? 0 : 1][i]) continue;
        u32 forced = 0;
        for (int l : p.clauses[i]) {
            const u32 v = std::abs(l);
            if (!p.visible[v] && (l > 0) == (p.sign[g] > 0)) forced = v;
        }
        if (plain_test[p.sign[g] > 0 ? 0 : 1][i]) forced = 0;
        if (forced) p.forcing[forced].push_back(i);
        else group_tests[g].push_back(i);
    }
    // The gates each group's tests need, dependencies first.
    std::vector<char> state(n + 1, 0);
    std::vector<std::array<u32, 3>> stack;
    std::vector<int> mark(n + 1, -1);
    for (u32 g = 0; g < groups; g++) {
        if (group_tests[g].empty()) continue; // always satisfiable
        Problem::Function f;
        f.tests = std::move(group_tests[g]);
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
    // Clauses over visible variables only: one function per variable set.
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

} // namespace

std::optional<mpz_class> count(const u32 n, const std::vector<std::vector<int>> &input,
                               const std::vector<char> &visible, const u64 limit, Stats &stats,
                               std::string &detail) try {
    u64 &work = stats.work;
    Problem p{n, visible, {}, {}, {}, {}, {}};
    if (!analyse(p, input, work, detail)) return {};
    if (p.unsat) return mpz_class(0);
    stats.shape = true;
    if (work > limit) throw Decline("work limit");
    u32 nx = 0;
    const auto position = arrange(p, nx, work);
    stats.visible = nx;
    stats.functions = p.functions.size();

    Bdd bdd(work, limit);
    std::vector<u32> value(n + 1, 0);
    std::vector<u32> roots; // one per function
    roots.reserve(p.functions.size());
    auto refute = [&](const std::vector<int> &clause, u32 skip) {
        // The assignments under which every other literal is false.
        u32 a = 1;
        for (int l : clause) {
            const u32 v = std::abs(l);
            if (v == skip) continue;
            // A hidden literal of the forced sign is false where it is not forced.
            const u32 x = visible[v] ? bdd.literal(position[v], l < 0)
                          : (l > 0) == (p.sign[p.group[v]] > 0) ? bdd.neg(value[v]) : value[v];
            a = bdd.conj(a, x);
            if (!a) break;
        }
        return a;
    };
    for (const auto &f : p.functions) {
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
            u32 r = 0;
            for (u32 c : p.forcing[y]) {
                r = bdd.disj(r, refute(p.clauses[c], y));
                if (r == 1) break;
            }
            value[y] = r;
            stats.gates++;
            collect(nullptr);
        }
        u32 r = 1;
        for (u32 c : f.tests) {
            r = bdd.conj(r, bdd.neg(refute(p.clauses[c], 0)));
            if (!r) break;
            collect(&r);
        }
        for (u32 y : f.gates) value[y] = 0;
        if (!r) return mpz_class(0);
        if (r != 1) roots.push_back(r);
        collect(nullptr);
    }
    {
        std::vector<u32 *> live;
        for (u32 &r : roots) live.push_back(&r);
        bdd.collect(live);
    }
    stats.nodes = bdd.nodes.size();
    stats.build_work = work;
    bdd.release_tables();

    // Free variables: visible, in no function.
    u32 free_vars = 0;
    for (u32 v = 1; v <= n; v++)
        if (visible[v] && position[v] == UINT32_MAX) free_vars++;
    const u32 k = roots.size();
    std::vector<u32> first(k, UINT32_MAX), last(k, 0);
    {
        std::vector<char> seen(bdd.nodes.size(), 0);
        std::vector<u32> stack;
        for (u32 c = 0; c < k; c++) {
            // Shared nodes still belong to each function's range.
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
    // Layer by layer: a state is the tuple of nodes of the open functions,
    // its number the count of assignments of the earlier variables reaching it.
    // A layer that does not fit in memory is not built: the layer before it is
    // cut into slices, and each slice is swept to the end on its own. States
    // of different slices no longer merge, so this costs work, not exactness.
    const u32 words = nx / 64 + 1;
    struct Layer {
        std::vector<u32> keys;
        std::vector<u64> counts;
        u64 bytes() const { return 4 * keys.capacity() + 8 * counts.capacity(); }
    };
    // The functions open after each variable; opens[0]: before the first.
    std::vector<std::vector<u32>> opens(nx + 1);
    for (u32 level = 0; level < nx; level++)
        for (u32 c = 0; c < k; c++)
            if (first[c] <= level && level < last[c]) opens[level + 1].push_back(c);
    std::vector<u64> total(words, 0);
    auto add = [words](u64 *sum, const u64 *term) {
        unsigned char carry = 0;
        for (u32 w = 0; w < words; w++) {
            const u64 x = sum[w] + term[w];
            const unsigned char c1 = x < term[w];
            sum[w] = x + carry;
            carry = c1 | (sum[w] < x);
        }
    };
    u64 held = 0; // bytes of the layers of the unfinished sweeps
    std::vector<u32> slot, tuple, touched;
    std::vector<int> source(k), target(k);
    // False: the next layer does not fit.
    auto advance = [&](const u32 level, const u32 *keys, const u64 *counts, const size_t width, Layer &next) {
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
        // Grow by a quarter, not by doubling: the layers are most of the memory.
        // The old and the new block exist together while a vector moves.
        auto room = [&](size_t states) {
            if (next.counts.capacity() >= (states + 1) * words && next.keys.capacity() >= (states + 1) * kn)
                return true;
            const size_t want = std::min<size_t>(2 * width, states + states / 4 + 1024);
            const u64 moving = (4 * kn + 8 * words) * (u64(want) + states);
            if (fixed + moving > max_sweep_bytes) return false;
            next.keys.reserve(want * kn);
            next.counts.reserve(want * words);
            return true;
        };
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
                        if (!room(made)) return false;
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
    };
    // Sweeps the given states of a layer to the end. The first step reads the
    // caller's layer, the later ones this call's own.
    constexpr size_t pieces = 8;
    auto sweep = [&](auto &self, u32 level, const u32 *keys, const u64 *counts, size_t width) -> void {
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
                self(self, level, keys + from * kp, counts + from * words, std::min(part, width - from));
            break;
        }
        held -= own.bytes();
    };
    {
        std::vector<u64> start(words, 0);
        start[0] = 1;
        sweep(sweep, 0, nullptr, start.data(), 1);
    }
    mpz_class result;
    mpz_import(result.get_mpz_t(), words, -1, 8, 0, 0, total.data());
    result <<= free_vars;
    return result;
} catch (const Decline &e) {
    detail = e.what();
    return {};
} catch (const std::bad_alloc &) {
    detail = "out of memory";
    return {};
}

} // namespace GanakInt::polarity
