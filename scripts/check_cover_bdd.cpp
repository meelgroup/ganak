// SPDX-License-Identifier: MIT
// c++ -std=c++20 -O3 check_cover_bdd.cpp -lgmpxx -lgmp -o verify
// ./verify "one representative of each incidence class, in any order" < original.cnf
// ./verify --triples < original.cnf   (independent hypergraph enumeration)
// The order is an optional performance hint, e.g. ./verify 5,1,7. No
// clause, relation, count or group multiplicity is accepted on trust.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include <gmpxx.h>

namespace {
using Row = std::vector<int>;
using Rows = std::set<Row>;

void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid input or unsupported encoding");
}

// Independently regenerate the whole DIMACS set. Original numbering
// uses vertices 1..n, two fixed sentinels, then private witnesses.
struct Problem {
    std::vector<Row> edges;
    Row weight;

    void read(std::string order) {
        std::string line, word;
        unsigned declared = 0, size = 0, rows = 0;
        int n = 0;
        Rows actual, expected;
        std::map<int,Row> demand, reverse;
        while (std::getline(std::cin,line)) {
            if (line.empty() || line == "c t mc") continue;
            if (line.starts_with("p cnf ")) {
                std::istringstream h(line.substr(6));
                require(!size && (h >> size >> declared) && size && size < 1000000 && !(h >> word));
                continue;
            }
            Row r;
            std::istringstream in(line);
            int x;
            while (in >> x && x) {
                require(x >= -int(size) && x <= int(size));
                r.push_back(x);
            }
            require(in && !(in >> word) && !r.empty());
            ++rows;
            std::sort(r.begin(),r.end());
            actual.insert(r);
            if (r.size() == 1 && r[0] < 0) {
                require(n == 0);
                n = -r[0] - 1;
            }
        }
        require(rows == declared && n > 0 && n + 2 <= int(size));
        expected.insert(Row{-n-1});
        expected.insert(Row{n+2});
        std::map<int,int> witness;
        std::vector<Row> incident(n+1);
        for (Row r : actual) {
            if (r.front() > 0) {
                if (r.back() <= n) {
                    for (int v : r) incident[v].push_back(edges.size());
                    edges.push_back(r);
                    expected.insert(r);
                } else if (r.back() > n+2) {
                    int y = r.back();
                    r.pop_back();
                    require(reverse.emplace(y,r).second);
                }
            } else if (r.back() > n+2) {
                for (int y : r) if (y > 0) require(witness.emplace(y,0).second);
            }
        }
        for (const auto &r : actual) if (r.front() < 0 && r.back() > n+2) {
            int chosen = 0;
            for (int lit : r) if (lit < 0) {
                int candidate = -lit;
                bool ok = true;
                for (int y : r) if (y > 0) {
                    auto e = reverse.at(y);
                    e.push_back(candidate);
                    std::sort(e.begin(),e.end());
                    ok &= actual.count(e) != 0;
                }
                if (ok) { require(!chosen); chosen = candidate; }
            }
            require(chosen > 0 && chosen <= n && !demand.count(chosen));
            for (int lit : r) {
                if (lit > 0) witness.at(lit) = chosen;
                else if (lit != -chosen) {
                    // A redundant negative guard is valid if a covered
                    // two-element edge always witnesses the demand.
                    Row pair{chosen,-lit};
                    std::sort(pair.begin(),pair.end());
                    require(pair[0] != pair[1] && pair[1] <= n && actual.count(pair));
                    require(incident[-lit].size() == 1);
                }
            }
            demand[chosen] = r;
            expected.insert(r);
        }
        std::map<Row,int> labels;
        for (int y = n+3; y <= int(size); ++y) {
            int v = witness.at(y);
            require(v > 0 && v <= n);
            Row e = reverse.at(y);
            for (int x : e) {
                require(x > 0 && x <= n && x != v);
                expected.insert(Row{-y,-x});
            }
            e.push_back(y);
            expected.insert(e);
            e.back() = v;
            std::sort(e.begin(),e.end());
            require(actual.count(e));
            e.push_back(v);
            require(labels.emplace(e,y).second);
        }
        std::map<Row,Row> classes;
        for (int i = 1; i <= n; ++i) {
            require(!incident[i].empty());
            classes[incident[i]].push_back(i);
            if (incident[i].size() == 1) {
                require(!demand.count(i));
                for (int v : edges[incident[i].front()]) if (v != i)
                    expected.insert(Row{-std::max(v,i),-std::min(v,i)});
            } else {
                require(demand.count(i));
                for (int index : incident[i]) {
                    Row key = edges[index];
                    key.push_back(i);
                    require(labels.count(key));
                }
            }
        }
        require(expected == actual);

        std::replace(order.begin(), order.end(), ',', ' ');
        Row hint;
        std::istringstream arg(order);
        int v;
        while (arg >> v) { require(v > 0 && v <= n); hint.push_back(v); }
        if (hint.empty()) {
            for (auto &[k,g] : classes) hint.push_back(g.front());
            std::sort(hint.begin(),hint.end());
        }
        std::vector<Row> clauses(edges.size());
        for (int x : hint) {
            auto it = classes.find(incident[x]);
            require(it != classes.end());
            for (int j : it->first) clauses[j].push_back(weight.size());
            weight.push_back(it->second.size());
            classes.erase(it);
        }
        require(classes.empty() && weight.size() < 65535);
        edges.swap(clauses);
    }
};

// Build an ordinary reduced BDD for *all* covers by conjunction of the
// positive clauses. Separately filter minimal models. At a positive
// branch keep only models falsifying the original low BDD. A skipped
// variable can never be selected in a minimal model.
struct Node { int level, zero, one; };
struct Pool {
    std::vector<Node> nodes{{65536,0,0},{65536,1,1}};
    std::unordered_map<uint64_t,int> unique;
    int intern(int i,int a,int b) {
        require(nodes.size() < (1u << 24));
        uint64_t key = (uint64_t(i) << 48) | (uint64_t(a) << 24) | b;
        auto [p,fresh] = unique.emplace(key,nodes.size());
        if (fresh) nodes.push_back({i,a,b});
        return p->second;
    }
};

struct Verify {
    Pool bdd, minimal;
    std::unordered_map<uint64_t,int> computed;
    std::vector<int> converted;
    int intersect(int u, int v) {
        if (!u || !v) return 0;
        if (v == 1 || u == v) return u;
        if (u == 1) return v;
        uint64_t key = (uint64_t(u) << 32) + v;
        if (computed.count(key)) return computed.at(key);
        Node a = bdd.nodes[u], b = bdd.nodes[v];
        int i = std::min(a.level,b.level);
        int l = intersect(i == a.level ? a.zero : u, i == b.level ? b.zero : v);
        int h = intersect(i == a.level ? a.one : u, i == b.level ? b.one : v);
        return computed[key] = (l == h ? l : bdd.intern(i,l,h));
    }
    int filter(int family, int condition) {
        if (!family || condition == 1) return 0;
        if (!condition) return family;
        auto a = minimal.nodes[family], b = bdd.nodes[condition];
        if (b.level < a.level) return filter(family,b.zero);
        uint64_t key = (uint64_t(family) << 32) + condition;
        if (computed.count(key)) return computed.at(key);
        int l = filter(a.zero, a.level == b.level ? b.zero : condition);
        int h = filter(a.one, a.level == b.level ? b.one : condition);
        if (computed.size() > 8000000) computed.clear();
        return computed[key] = (h ? minimal.intern(a.level,l,h) : l);
    }
    int convert(int v) {
        if (v < 2) return v;
        if (converted[v] >= 0) return converted[v];
        auto a = bdd.nodes[v];
        int l = convert(a.zero), h = filter(convert(a.one),a.zero);
        return converted[v] = (h ? minimal.intern(a.level,l,h) : l);
    }
    void run(Problem &p) {
        for (auto &e : p.edges) std::reverse(e.begin(),e.end());
        std::sort(p.edges.begin(),p.edges.end(),std::greater<Row>());
        int all = 1;
        for (auto &e : p.edges) {
            int clause = 0;
            for (int x : e) clause = bdd.intern(x,clause,1);
            all = intersect(all,clause);
            computed.clear();
        }
        converted.assign(bdd.nodes.size(),-1);
        int root = convert(all);
        std::vector<mpz_class> count(minimal.nodes.size());
        count[1] = 1;
        for (size_t j = 2; j < count.size(); ++j) {
            auto a = minimal.nodes[j];
            count[j] = count[a.zero] + p.weight[a.level] * count[a.one];
        }
        std::cout << bdd.nodes.size() << " BDD nodes, " << count.size()
                  << " family nodes, exact count " << count[root] << '\n';
    }
};
// Triple systems can also be checked directly without recovering any
// graph. Enumerate maximal independent sets of the hypergraph. For a
// pivot v, every maximal extension adds v, an immediate blocker of v,
// or a pair from its link. A greedy vertex cover of that link is a
// sufficient branching set. This uses no graph reconstruction.
struct TripleChecker {
    using Set = __uint128_t;
    Set link[128][128]{}, cover[128]{};
    uint64_t calls = 0, solutions = 0;

    static Set point(int i) { return Set(1) << i; }
    static int low(Set s) {
        return uint64_t(s) ? __builtin_ctzll(uint64_t(s)) : 64+__builtin_ctzll(uint64_t(s >> 64));
    }
    static int size(Set s) { return __builtin_popcountll(s) + __builtin_popcountll(s >> 64); }

    void walk(Set live, Set skipped, const Set *conflict) {
        require(++calls < (1ULL << 40));
        if (!live) { solutions += !skipped; return; }
        int best = 129, v = -1;
        for (Set s = live|skipped; s; s &= s-1) {
            int u = low(s);
            int cost = size((cover[u] | conflict[u] | point(u)) & live);
            if (cost < best) { best = cost; v = u; }
            if (best <= 1) break;
        }
        Set choices = live & (point(v) | conflict[v]);
        Set rest = live & ~choices;
        Set scan = cover[v] & rest;
        while (scan) {
            int u = low(scan);
            scan ^= point(u);
            Set others = rest & link[v][u];
            if (!others) continue;
            // A sole remaining neighbour can be used instead of u.
            Set remove = (others & (others-1)) ? point(u) : others;
            choices |= remove;
            rest &= ~remove;
            scan &= ~remove;
        }
        for (Set s = choices; s; s &= s-1) {
            int selected = low(s);
            live ^= point(selected);
            Set child = live & ~conflict[selected], old = skipped & ~conflict[selected];
            Set table[128];
            for (Set rem = child|old; rem; rem &= rem-1) {
                int i = low(rem);
                table[i] = conflict[i] | link[i][selected];
            }
            walk(child,old,table);
            skipped |= point(selected);
        }
    }

    void run(const Problem &p) {
        // Merge mutually replaceable vertices by explicit tests of all
        // substitutions. No two such vertices occur together.
        std::vector<Rows> around(p.weight.size());
        for (const Row &e : p.edges) {
            require(e.size() == 3);
            for (int v : e) around[v].insert(e);
        }
        Row representative;
        for (unsigned i = 0; i < p.weight.size(); ++i) {
            require(p.weight[i] == 1 && !around[i].empty());
            bool found = false;
            for (unsigned j = 0; j < i; ++j) {
                if (around[i].size() != around[j].size()) continue;
                bool ok = true;
                for (auto e : around[i]) {
                    *std::find(e.begin(),e.end(),int(i)) = j;
                    std::sort(e.begin(),e.end());
                    if (!around[j].count(e)) { ok = false; break; }
                }
                if (ok) { representative.push_back(representative[j]); found = true; break; }
            }
            if (!found) representative.push_back(i);
        }
        std::map<int,int> indices;
        for (auto &v : representative) v = indices.emplace(v,indices.size()).first->second;
        require(indices.size() <= 128);
        Set all = 0;
        for (auto e : p.edges) {
            for (int &v : e) { v = representative[v]; all |= point(v); }
            for (int u : e) for (int v : e) for (int w : e)
                if (u != v && v != w && u != w) link[u][v] |= point(w);
        }
        for (int v = 0; v < int(indices.size()); ++v) {
            Set rest = all;
            for (;;) {
                int score = 0, chosen = -1;
                for (Set s = rest; s; s &= s-1) {
                    int i = low(s);
                    int d = size(link[v][i] & rest);
                    if (d > score) { score = d; chosen = i; }
                }
                if (!score) break;
                cover[v] |= point(chosen);
                rest ^= point(chosen);
            }
        }
        Set none[128]{};
        walk(all,0,none);
        std::cout << calls << " hypergraph calls, exact count " << solutions << '\n';
    }
};
} // namespace

int main(int argc, char **argv) {
    Problem p;
    bool triples = argc == 2 && std::string(argv[1]) == "--triples";
    p.read(argc == 2 && !triples ? argv[1] : "");
    if (triples) TripleChecker().run(p);
    else Verify().run(p);
}
