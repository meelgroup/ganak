// SPDX-License-Identifier: MIT
#pragma once
#include "circuit/formula.hpp"
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <map>
#include <random>

namespace GanakInt::cover_diagram {
using circuit::Budget;
using Mask = __uint128_t;
inline Mask bit(unsigned i) { return Mask(1) << i; }
inline unsigned first(Mask x) {
    return uint64_t(x) ? std::countr_zero(uint64_t(x)) : 64 + std::countr_zero(uint64_t(x >> 64));
}
inline unsigned cardinality(Mask x) {
    return std::popcount(uint64_t(x)) + std::popcount(uint64_t(x >> 64));
}

using Triple = std::array<unsigned,3>;
struct Group { Mask incidence; unsigned multiplicity; };

struct Variable {
    unsigned signs[2]{}, owner = 0, guard = 0;
    int sign = -1;
    bool fixed = false, vertex = false;
    std::vector<unsigned> definition;
};

// An alternative encoding defines a witness as x AND all other
// vertices absent. Its reverse implication is (!x OR y OR R).
// Resolve with the cover (x OR R) to replace it by (y OR R). The new
// clause implies the old one. A hash only locates candidate partners;
// compare the complete literal sets before every strengthening.
template<class Rows>
bool simplify_owners(unsigned n, const Rows &rows, const std::vector<Variable> &v,
                     Rows &result, Budget &budget) {
    auto key = [](unsigned i) {
        uint64_t z = i + 1;
        z = (z ^ (z >> 13)) * 0x9e3779b97f4a7c15ULL;
        return z ^ (z >> 27);
    };
    auto candidate = [&](auto lit) {
        auto &x = v[lit.var()+1];
        return x.signs[lit.sign()] == 2 && !x.signs[!lit.sign()];
    };
    std::vector<bool> lengths(n+1);
    std::vector<bool> used(n);
    for (const auto &row : rows) {
        if (row.size() <= 2) for (auto lit : row) used[lit.var()] = true;
        if (row.size() > n) return false;
        if (row.size() >= 3 && std::any_of(row.begin(),row.end(),candidate)) lengths[row.size()-1] = true;
    }
    if (std::find(used.begin(),used.end(),false) != used.end()) return false;
    using Entry = std::pair<uint64_t,unsigned>;
    std::vector<Entry> index;
    std::vector<unsigned> seen(n);
    for (unsigned j = 0; j < rows.size(); ++j) if (lengths[rows[j].size()]) {
        uint64_t h = 0;
        for (auto l : rows[j]) {
            if (seen[l.var()] == j+1) return false;
            seen[l.var()] = j+1;
            h ^= key(l.var());
        }
        index.emplace_back(h,j);
    }
    if (index.empty()) return false;
    budget.charge(index.size() * std::bit_width(index.size()));
    std::sort(index.begin(),index.end());
    std::vector<int> sign(n,-1);
    result = rows;
    bool changed = false;
    for (unsigned j = 0; j < rows.size(); ++j) {
        auto &r = rows[j];
        if (r.size() < 3 || !lengths[r.size()-1]) continue;
        uint64_t h = 0;
        for (auto l : r) {
            if (sign[l.var()] != -1) return false;
            sign[l.var()] = l.sign();
            h ^= key(l.var());
        }
        int drop = -1;
        for (auto y : r) if (candidate(y)) {
            auto k = h ^ key(y.var());
            budget.charge(1 + std::bit_width(index.size()));
            auto it = std::lower_bound(index.begin(),index.end(),Entry{k,0});
            for (; it != index.end() && it->first == k; ++it) {
                auto &e = rows[it->second];
                budget.charge(1 + e.size());
                if (e.size()+1 != r.size()) continue;
                unsigned flips = 0, owner = 0;
                for (auto l : e) {
                    if (l.var() == y.var() || sign[l.var()] < 0) { flips = 2; break; }
                    if (l.sign() != sign[l.var()]) { ++flips; owner = l.var(); }
                }
                auto [a,b] = v[owner+1].signs;
                // A high-degree owner must occur in a demand and at
                // least two gate definitions. This distinguishes a
                // guarded degree-one neighbour on a two-element edge.
                if (flips == 1 && a && b && a+b >= 3) {
                    drop = int(owner);
                    break;
                }
            }
            if (drop >= 0) break;
        }
        if (drop >= 0) {
            auto &out = result[j];
            out.erase(std::find_if(out.begin(),out.end(),[&](auto l){return int(l.var()) == drop;}));
            changed = true;
        }
        for (auto l : r) sign[l.var()] = -1;
    }
    return changed;
}

// A cover is minimal iff each chosen vertex has an edge containing no
// other chosen vertex. Validate both common witness encodings. At degree
// one, the cheaper encoding just excludes all other vertices of that edge.
// At larger degree the CNF has x => OR y, with y iff all other vertices
// on one incident edge are false. Explicit clauses y => x are redundant
// given coverage, and are accepted as well.
template<class Rows>
bool decode(unsigned n, const Rows &rows, std::vector<Group> &groups, Mask &all, std::vector<Triple> &triples, Budget &budget, bool retry = true) {
    budget.charge();
    // Bound the descriptor array and binary pair tables independently.
    if (!n || n > (1u << 20) || rows.size() < n || rows.size() > (1u << 22)) return false;
    size_t literals = 0;
    for (const auto &row : rows) {
        budget.charge();
        if (row.empty() || (literals += row.size()) > (1u << 24)) return false;
    }
    budget.charge(n + 5 * literals);
    std::vector<Variable> vars(n + 1);
    for (const auto &row : rows) for (auto lit : row) {
        if (lit.var() >= n) return false;
        auto &v = vars[lit.var() + 1];
        if (row.size() == 1) v.fixed = true;
        if (row.size() >= 3) ++v.signs[lit.sign()];
    }
    bool has_owner = false;
    for (auto &v : vars) {
        auto [a,b] = v.signs;
        if (a || b) v.sign = a < b;
        if (a && b) {
            if (std::min(a,b) != 1 || a == b) {
                if (!retry) return false;
                Rows normalized;
                if (!budget.limited(1u << 27, [&](Budget &bgt) {
                        return simplify_owners(n, rows, vars, normalized, bgt);
                    })) return false;
                return decode(n, normalized, groups, all, triples, budget, false);
            }
            v.vertex = has_owner = true;
        }
    }
    if (!has_owner) return false;
    // Some encodings include a redundant guard in a demand. If the
    // pair {x,z} is covered and mutually exclusive, x already has a
    // private edge whenever selected. Its demand may include !z.
    for (const auto &row : rows) if (row.size() == 2) {
        auto a = row[0], b = row[1];
        if (!vars[a.var()+1].vertex) std::swap(a,b);
        auto &x = vars[a.var()+1], &z = vars[b.var()+1];
        if (!x.vertex || z.signs[0] + z.signs[1] != 1) continue;
        if (x.sign != a.sign() && z.sign == b.sign()) z.guard = a.var()+1;
    }
    // The minority occurrence of each mixed vertex must be the demand
    // for a private edge. Its other literals identify the witnesses.
    for (const auto &row : rows) {
        if (row.size() == 1) {
            auto lit = row.front();
            auto &v = vars[lit.var() + 1];
            if (v.sign >= 0 && v.sign != lit.sign()) return false;
            v.sign = lit.sign();
            continue;
        }
        unsigned owner = 0;
        for (auto lit : row) {
            auto &v = vars[lit.var() + 1];
            if (v.fixed) return false;
            if (row.size() > 2 && v.sign != lit.sign()) {
                if (owner || !v.vertex) return false;
                owner = lit.var() + 1;
            }
        }
        if (owner) for (auto lit : row) {
            unsigned i = lit.var() + 1;
            if (i == owner) continue;
            auto &v = vars[i];
            if (v.owner || v.vertex) return false;
            if (v.guard == owner) {
                v.sign ^= 1;
                continue;
            }
            v.owner = owner;
        }
    }
    // A vertex that occurs only in binary rows has degree one. Orient
    // it by its neighbour. Isolated pairs can be oriented either way.
    for (const auto &row : rows) if (row.size() == 2) {
        auto a = row[0], b = row[1];
        if (vars[a.var()+1].sign < 0) std::swap(a,b);
        int s = vars[a.var()+1].sign;
        auto &v = vars[b.var()+1];
        if (v.sign < 0 && s >= 0) v.sign = s ^ a.sign() ^ b.sign();
    }
    for (const auto &row : rows) if (row.size() == 2) {
        auto a = row[0], b = row[1];
        if (vars[a.var()+1].sign < 0 && vars[b.var()+1].sign < 0) {
            vars[a.var()+1].sign = a.sign();
            vars[b.var()+1].sign = b.sign();
        }
    }

    auto pair = [](unsigned a, unsigned b) {
        return (uint64_t(std::min(a,b)) << 32) | std::max(a,b);
    };
    std::vector<uint64_t> clauses, expected;
    std::map<std::vector<unsigned>, unsigned> edges;
    for (const auto &row : rows) {
        if (row.size() == 1) continue;
        if (row.size() == 2) {
            auto a = row[0], b = row[1];
            if (a.var() == b.var()) return false;
            if (vars[a.var()+1].sign == a.sign()) std::swap(a,b);
            unsigned i = a.var()+1, j = b.var()+1;
            if (vars[i].sign != a.sign()) {
                if (vars[j].sign != b.sign()) clauses.push_back(pair(i,j));
                else if (vars[i].owner != j) return false;
                continue;
            }
        }
        std::vector<unsigned> edge;
        bool demand = false;
        for (auto lit : row) demand |= vars[lit.var()+1].sign != lit.sign();
        if (demand) continue;
        unsigned y = 0;
        for (auto lit : row) {
            unsigned i = lit.var()+1;
            if (vars[i].owner) {
                if (y) return false;
                y = i;
            } else edge.push_back(i);
        }
        if (y) edge.push_back(vars[y].owner);
        budget.charge(edge.size() * (16 + std::bit_width(edge.size())));
        std::sort(edge.begin(), edge.end());
        if (edge.size() < 2 || std::adjacent_find(edge.begin(), edge.end()) != edge.end()) return false;
        if (y) {
            if (!vars[y].definition.empty()) return false;
            vars[y].definition = std::move(edge);
        } else {
            auto index = edges.size();
            edges.emplace(std::move(edge), index);
            if (edges.size() > (1u << 19)) return false;
        }
    }
    if (edges.empty()) return false;
    // For ordinary large triple systems, store sparse edge labels per
    // vertex instead of a mask over all edges.
    const bool sparse = edges.size() > 128;
    std::vector<Mask> incidence, proved;
    std::vector<uint64_t> need, actual;
    std::vector<unsigned> degree;
    if (sparse) degree.resize(n+1);
    else {
        incidence.resize(n + 1);
        proved.resize(n + 1);
    }
    for (const auto &[edge,j] : edges) {
        if (sparse) {
            if (edge.size() != 3) return false;
            triples.push_back({edge[0],edge[1],edge[2]});
            for (auto i : edge) {
                ++degree[i];
                if (vars[i].vertex) need.push_back((uint64_t(i) << 32) | j);
            }
        } else {
            all |= bit(j);
            for (auto i : edge) incidence[i] |= bit(j);
        }
    }
    auto imply = [&](unsigned a, unsigned b) {
        if (expected.size() >= (1u << 24)) throw circuit::OutOfBudget{};
        expected.push_back(pair(a,b));
    };
    for (unsigned i = 1; i <= n; ++i) if (vars[i].owner) {
        auto &y = vars[i];
        auto it = edges.find(y.definition);
        if (it == edges.end()) return false;
        if (sparse) actual.push_back((uint64_t(y.owner) << 32) | it->second);
        else {
            if (proved[y.owner] & bit(it->second)) return false;
            proved[y.owner] |= bit(it->second);
        }
        for (auto v : y.definition) if (v != y.owner) imply(i,v);
    }
    if (sparse) {
        for (unsigned i = 1; i <= n; ++i) {
            auto &x = vars[i];
            if (!x.owner && !x.fixed && (!degree[i] || (!x.vertex && degree[i] != 1) || x.guard)) return false;
        }
        for (auto e : triples) for (auto i : e) if (!vars[i].vertex)
            for (auto j : e) if (j != i) imply(i,j);
        budget.charge(2 * need.size() * (1 + std::bit_width(need.size())));
        if (need.size() != actual.size()) return false;
        std::sort(need.begin(),need.end());
        std::sort(actual.begin(),actual.end());
        if (need != actual) return false;
    } else {
        for (const auto &[edge,j] : edges) {
            for (auto i : edge) if (!vars[i].vertex) {
                if (incidence[i] != bit(j)) return false;
                if (vars[i].guard && (edge.size() != 2 || !(incidence[vars[i].guard] & bit(j)))) return false;
                budget.charge(edge.size());
                for (auto v : edge) if (v != i) imply(i,v);
            }
        }
        std::map<Mask,unsigned> twins;
        for (unsigned i = 1; i <= n; ++i) if (!vars[i].fixed && !vars[i].owner) {
            if (!incidence[i] || (vars[i].vertex && proved[i] != incidence[i])) return false;
            ++twins[incidence[i]];
        }
        // Two vertices of identical incidence cannot both have a private
        // edge. Selecting their group has exactly its cardinality as weight.
        for (auto [mask,w] : twins) groups.push_back({mask,w});
    }
    auto canonical = [&](auto &v) {
        budget.charge(v.size() * (1 + std::bit_width(v.size())));
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    };
    canonical(clauses);
    canonical(expected);
    if (clauses != expected) return false;
    return true;
}

// Minimize the number of crossing edges along a linear order. Each
// such edge can be hit or missed. Smooth the exponential width cost by
// doubling every four edges, with linear interpolation in between.
inline void order(std::vector<Group> &g, Budget &budget, unsigned seed = 1) {
    unsigned n = g.size();
    std::vector<Mask> prefix(n);
    auto score = [&]() {
        budget.charge(2 * n);
        Mask seen = 0, later = 0;
        for (unsigned i = 0; i < n; ++i) prefix[i] = seen |= g[i].incidence;
        uint64_t cost = 0;
        for (unsigned i = n; i--;) {
            unsigned w = cardinality(prefix[i] & later);
            cost += uint64_t(4 + w % 4) << (w / 4);
            later |= g[i].incidence;
        }
        return std::log(double(cost));
    };
    // Two rounds of incidence colour refinement make the starting
    // order much less sensitive to DIMACS numbering. Any remaining
    // ties affect only performance.
    using Key = std::vector<unsigned>;
    Key colors, labels(128);
    for (auto v : g) colors.push_back(v.multiplicity);
    auto rank = [&](std::vector<Key> &keys) {
        std::map<Key,unsigned> ranks;
        for (auto &k : keys) {
            std::sort(k.begin(), k.end());
            ranks.emplace(k,0);
        }
        unsigned j = 0;
        for (auto &r : ranks) r.second = j++;
        Key answer;
        for (const auto &k : keys) answer.push_back(ranks.at(k));
        return answer;
    };
    budget.charge(128ULL * n * 64);
    for (int step = 0; step < 2; ++step) {
        std::vector<Key> edges(128), vertices(n);
        for (unsigned j = 0; j < n; ++j)
            for (auto s = g[j].incidence; s; s &= s-1) edges[first(s)].push_back(colors[j]);
        labels = rank(edges);
        for (unsigned j = 0; j < n; ++j) {
            vertices[j].push_back(colors[j] + 128);
            for (auto s = g[j].incidence; s; s &= s-1) vertices[j].push_back(labels[first(s)]);
        }
        colors = rank(vertices);
    }
    std::vector<unsigned> indices(n);
    for (unsigned j = 0; j < n; ++j) indices[j] = j;
    std::stable_sort(indices.begin(),indices.end(),[&](unsigned a,unsigned b){ return colors[a] < colors[b]; });
    auto copy = g;
    for (unsigned j = 0; j < n; ++j) g[j] = copy[indices[j]];
    if (n <= 8) return;
    std::mt19937 rng(seed);
    auto best = g;
    double last = score(), minimum = last;
    // A logarithmic cooling schedule over four passes. Bound the total
    // number of swaps even at the largest supported recursion depth.
    unsigned pass = std::min(1u << 18, 8 * n * n);
    for (unsigned step = 0; step < 4 * pass; ++step) {
        unsigned i = rng() % n, j = rng() % n;
        std::swap(g[i], g[j]);
        double trial = score();
        double temperature = 0.1 * std::exp2(-10.0 * (step % pass) / pass);
        if (trial > last && (rng() + 0.5) / (rng.max() + 1.0) > std::exp((last - trial) / temperature)) {
            std::swap(g[i], g[j]);
            continue;
        }
        last = trial;
        if (trial < minimum) { minimum = trial; best = g; }
    }
    g.swap(best);
}

struct Diagram {
    // IDs 0 and 1 denote the empty family and {empty set}. Zero
    // suppression means a skipped group is absent from every member.
    struct Node { unsigned var, lo, hi, link; };
    struct Query { unsigned lhs, rhs, result; };
    struct State { Mask rows; unsigned at, result; };
    std::vector<Node> nodes;
    std::vector<unsigned> heads;
    std::vector<Query> queries;
    std::vector<State> states;
    std::vector<Mask> remaining, subsumes;
    const std::vector<Group> &groups;
    Budget &budget;
    unsigned capacity;

    // Fixed-size replacement caches. A collision never suffices for
    // equality. Node interning retains all entries up to the node cap.
    static uint64_t mix(uint64_t a) {
        a = (a ^ (a >> 30)) * 0xbf58476d1ce4e5b9ULL;
        a = (a ^ (a >> 27)) * 0x94d049bb133111ebULL;
        return a ^ (a >> 31);
    }

    Diagram(const std::vector<Group> &g, Mask all, Budget &b, unsigned cap)
        : groups(g), budget(b), capacity(cap) {
        unsigned n = groups.size();
        budget.charge(3ULL * cap + n * n * cardinality(all));
        heads.resize(cap);
        queries.resize(cap);
        states.resize(cap/4);
        nodes.assign(2, Node{n,0,0,0});
        remaining.resize(n + 1);
        subsumes.resize(n * 128);
        for (unsigned i = n; i--;) {
            remaining[i] = remaining[i+1] | g[i].incidence;
            for (auto s = all; s; s &= s-1) {
                unsigned k = first(s);
                Mask larger = all;
                for (unsigned j = i; j < n; ++j)
                    if (g[j].incidence & bit(k)) larger &= g[j].incidence;
                subsumes[i * 128 + k] = larger ^ bit(k);
            }
        }
    }

    unsigned make(unsigned var, unsigned lo, unsigned hi) {
        if (!hi) return lo;
        auto &head = heads[mix(((uint64_t(lo) << 32) | hi) ^ (var * 0x9e3779b97f4a7c15ULL)) & (capacity-1)];
        for (unsigned i = head; i; i = nodes[i].link) {
            budget.charge();
            auto v = nodes[i];
            if (v.var == var && v.lo == lo && v.hi == hi) return i;
        }
        if (nodes.size() == capacity) throw circuit::OutOfBudget{};
        nodes.push_back({var, lo, hi, head});
        return head = nodes.size()-1;
    }

    unsigned difference(unsigned a, unsigned b) {
        budget.charge();
        while (b >= 2 && nodes[b].var < nodes[a].var) {
            budget.charge();
            b = nodes[b].lo;
        }
        if (!a || a == b) return 0;
        if (!b) return a;
        auto &q = queries[mix((uint64_t(a) << 32) | b) & (capacity-1)];
        if (q.lhs == a && q.rhs == b) return q.result;
        auto x = nodes[a], y = nodes[b];
        unsigned lo = difference(x.lo, x.var == y.var ? y.lo : b);
        unsigned hi = x.var == y.var ? difference(x.hi, y.hi) : x.hi;
        unsigned result = make(x.var, lo, hi);
        q = {a,b,result};
        return result;
    }

    unsigned solve(unsigned i, Mask todo) {
        budget.charge();
        if (!todo) return 1;
        if (todo & ~remaining[i]) return 0;
        while (!(todo & groups[i].incidence)) { budget.charge(); ++i; }
        // If a remaining edge contains another, it is redundant even
        // for minimality: both families have exactly the same covers.
        for (auto s = todo; s; s &= s-1) {
            budget.charge();
            if (todo & (s & -s)) todo &= ~subsumes[i*128 + first(s)];
        }
        auto &state = states[(mix(uint64_t(todo)) ^ mix(uint64_t(todo >> 64)*257+i)) & (states.size()-1)];
        if (state.at == i && state.rows == todo) return state.result;

        // L omits the current group, T ignores edges containing it. A
        // member of T needs this group iff it is not also in L. Indeed,
        // if it covers the stronger family it is automatically minimal
        // there, as removing any member fails already on the weaker one.
        unsigned lo = solve(i+1, todo);
        unsigned trial = solve(i+1, todo & ~groups[i].incidence);
        unsigned result = make(i, lo, difference(trial, lo));
        state = {todo, i, result};
        return result;
    }

    mpz_class count(Mask all) {
        unsigned root = solve(0, all);
        // Accumulate one base-2^32 digit per pass in topological order.
        // Each carry is at most the group multiplicity (<= 2^20).
        std::vector<uint32_t> digit(nodes.size()), carry(nodes.size());
        digit[1] = 1;
        mpz_class total = 0;
        bool more = true;
        for (unsigned shift = 0; more; shift += 32) {
            budget.charge(nodes.size());
            more = false;
            for (size_t j = 2; j < nodes.size(); ++j) {
                auto p = nodes[j];
                uint64_t t = uint64_t(groups[p.var].multiplicity)*digit[p.hi] + digit[p.lo] + carry[j];
                digit[j] = uint32_t(t);
                carry[j] = t >> 32;
                more |= carry[j] != 0;
            }
            total += mpz_class(digit[root]) << shift;
            digit[1] = 0;
        }
        return total;
    }
};

// A second compression for triple systems. The complements of minimal
// covers are maximal independent sets. Two vertices with identical
// links (the pairs completing a triple with them) never co-occur, and
// every maximal independent set contains both or neither. Quotient by
// this relation, with no multiplicity factor.
struct Cluster {
    std::vector<Mask> adjacent;

    // Seek a graph whose induced three-vertex paths are exactly these
    // triples. The reconstruction is heuristic; the final equality
    // check over *all* pairs is mandatory, including nonedges.
    bool reconstruct(unsigned n, const std::vector<Triple> &t, Budget &budget) {
        budget.charge(n*n + 12*t.size());
        std::vector<Mask> possible(n), absent(n);
        std::vector<std::vector<Mask>> link(n,std::vector<Mask>(n));
        for (auto e : t) for (unsigned i : e) for (unsigned j : e) if (i != j) {
            possible[i] |= bit(j);
            link[i][j] |= bit(e[0]+e[1]+e[2]-i-j);
        }
        // Try only edges occurring in triples. In a path {u,v,w},
        // u has at least one neighbour among v,w. Any other neighbour
        // of u must therefore co-occur with v or w.
        for (auto e : t) for (unsigned j = 0; j < 3; ++j) {
            unsigned u = e[j];
            absent[u] |= possible[u] & ~(possible[e[(j+1)%3]] | possible[e[(j+2)%3]]);
        }
        for (unsigned i = 0; i < n; ++i)
            for (Mask s = absent[i]; s; s &= s-1) absent[first(s)] |= bit(i);
        adjacent.assign(n,0);
        bool changed;
        do {
            changed = false;
            budget.charge(3*t.size());
            for (auto e : t) for (unsigned j = 0; j < 3; ++j) {
                unsigned u = e[j], v = e[(j+1)%3], w = e[(j+2)%3];
                if (absent[u] & bit(v)) {
                    if ((adjacent[w] & (bit(u)|bit(v))) != (bit(u)|bit(v))) {
                        changed = true;
                        adjacent[w] |= bit(u)|bit(v);
                        adjacent[u] |= bit(w);
                        adjacent[v] |= bit(w);
                    }
                } else if ((adjacent[w] & (bit(u)|bit(v))) == (bit(u)|bit(v))) {
                    changed = true;
                    absent[u] |= bit(v);
                    absent[v] |= bit(u);
                }
            }
        } while (changed);
        budget.charge(n*n);
        for (unsigned u = 0; u < n; ++u) for (unsigned v = 0; v < u; ++v) {
            Mask paths = (adjacent[u] & bit(v))
                ? (adjacent[u] ^ adjacent[v]) & ~(bit(u)|bit(v))
                : adjacent[u] & adjacent[v];
            if (paths != link[u][v]) return false;
        }
        return true;
    }

    // An induced subgraph without a three-vertex path is a disjoint
    // union of cliques. P is the set of compatible candidates, X the
    // compatible exclusions. R has one representative per selected
    // clique, T is the union of their open neighbourhoods. A compatible
    // vertex is either free or adjacent to exactly one entire clique.
    uint64_t visit(Mask p, Mask x, Mask reps, Mask touched, Budget &budget) const {
        budget.charge();
        if (!p) return x == 0;
        Mask branch = 0;
        unsigned best = 129;
        for (Mask s = x|p; s; s &= s-1) {
            budget.charge();
            unsigned i = first(s);
            Mask attachment = adjacent[i] & reps;
            // A maximal extension must select i or block it. A free i
            // can only be blocked by selecting a neighbour. For an
            // attached i, a blocker must disagree with the clique
            // representative on adjacency to i's future neighbours.
            Mask options = p & (attachment ? adjacent[i] ^ adjacent[first(attachment)]
                                           : adjacent[i] | bit(i));
            unsigned size = cardinality(options);
            if (size < best) {
                best = size;
                branch = options;
                if (best <= 1) break;
            }
        }
        uint64_t sum = 0; // at most one unit per visited leaf
        for (; branch; branch &= branch-1) {
            unsigned i = first(branch);
            p ^= bit(i);
            Mask attachment = adjacent[i] & reps;
            if (attachment) {
                // To keep a clique, compatible vertices must agree on
                // adjacency to i and to its representative.
                Mask keep = ~(adjacent[i] ^ adjacent[first(attachment)]);
                sum += visit(p & keep,x & keep,reps,touched,budget);
            } else {
                // Neighbours already attached elsewhere are incompatible.
                Mask keep = ~(touched & adjacent[i]);
                sum += visit(p & keep,x & keep,reps|bit(i),touched|adjacent[i],budget);
            }
            x |= bit(i);
        }
        return sum;
    }

    std::optional<mpz_class> count(std::vector<Triple> &triples, Budget &budget) {
        using Link = std::vector<uint64_t>;
        std::map<unsigned,Link> links;
        budget.charge(3 * triples.size() * (1 + 4*std::bit_width(triples.size())));
        for (auto e : triples) {
            for (unsigned i : e) {
                uint64_t key = 0;
                for (unsigned j : e) if (i != j) key = (key << 32) | j;
                links[i].push_back(key);
            }
        }
        std::map<Link,unsigned> classes;
        std::map<unsigned,unsigned> id;
        for (auto &[i,row] : links) {
            std::sort(row.begin(),row.end());
            auto it = classes.emplace(std::move(row),classes.size()).first;
            if (classes.size() > 128) return {};
            id[i] = it->second;
        }
        Mask all = 0;
        for (auto &e : triples) for (unsigned &i : e) {
            i = id.at(i);
            all |= bit(i);
        }
        if (!reconstruct(classes.size(),triples,budget)) return {};
        return circuit::integer(visit(all,0,0,0,budget));
    }
};

template<class Rows>
std::optional<mpz_class> count(unsigned n, const Rows &rows, Budget &budget) try {
    std::vector<Group> groups;
    Mask all = 0;
    std::vector<Triple> triples;
    if (!decode(n, rows, groups, all, triples, budget)) return {};
    if (!triples.empty()) return Cluster().count(triples, budget);
    if (groups.empty() || groups.size() > 256) return {};
    // The width objective is invariant under reversal. Try both ways
    // before restarting with a new order. At 2^21 entries the node,
    // hash, query, state and arithmetic arrays occupy about 96 MiB.
    unsigned cap = 1u << std::min(21u, unsigned(groups.size()));
    cap = std::max(cap, 16u);
    for (unsigned seed = 1; seed <= 4 && budget.remaining(); ++seed) {
        order(groups, budget, seed);
        for (unsigned trial = 0; trial < 2; ++trial) {
            try {
                return budget.limited(1u << 27, [&](Budget &b){ return Diagram(groups, all, b, cap).count(all); });
            } catch (const circuit::OutOfBudget &) {
                std::reverse(groups.begin(), groups.end());
            }
        }
        if (groups.size() <= 8) break;
    }
    return {};
} catch (const circuit::OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::cover_diagram
