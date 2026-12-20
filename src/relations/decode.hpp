// SPDX-License-Identifier: MIT
#pragma once

#include "problem.hpp"
#include "../circuit/disjoint_sets.hpp"
#include <map>


namespace GanakInt::relations::detail {

struct ContradictoryUnits {};

// After independent Boolean complementation every clause must be either a
// cover or a pairwise conflict. Resolve ambiguous binary clauses by parity
// of their literals. The orientation only proposes a representation.
struct Incidence {
    unsigned n;
    Lists covers, adj;
    Graph conflict;
    std::vector<int> units;

    Incidence(unsigned size, const circuit::Clauses& cnf, Work& w) : n(size), adj(n), units(n) {
        w.pay(2*n);
        circuit::DisjointSets signs(2*n);
        auto id = [](int x) { return 2u*(circuit::var_of(x)-1) + (x < 0); };
        List frequency(2*n);
        for (const auto& c : cnf) {
            require(!c.empty() && c.size() <= 64);
            w.pay(1 + c.size());
            for (int x : c) {
                require(x && x >= -int(n) && x <= int(n));
                ++frequency[id(x)];
                signs.join(id(x), id(c[0]));
                signs.join(id(x)^1, id(c[0])^1);
            }
        }
        List orientation(2*n);
        auto choose = [&](unsigned key) {
            orientation[signs.find(key)] = 1;
            orientation[signs.find(key^1)] = 2;
        };
        for (const auto& c : cnf) if (c.size() > 2) choose(id(c[0]));
        for (const auto& c : cnf) if (c.size() == 1 && !orientation[signs.find(id(c[0]))])
            choose(id(c[0]));
        for (unsigned v = 0; v < 2*n; ++v) {
            require(signs.find(v) != signs.find(v^1));
            if (!orientation[signs.find(v)] && frequency[v] > 1) choose(v^1);
        }
        w.pay(uint64_t(n)*n);
        conflict.assign(n, std::vector<uint8_t>(n));
        std::vector<bool> covered(n);
        for (const auto& c : cnf) {
            List row;
            for (int x : c) row.push_back(id(x)/2);
            std::sort(row.begin(), row.end());
            require(std::adjacent_find(row.begin(), row.end()) == row.end());
            if (!orientation[signs.find(id(c[0]))]) choose(id(c[0])^1);
            bool positive = orientation[signs.find(id(c[0]))] == 1;
            if (row.size() == 1) {
                int& pin = units[row.front()];
                if (pin && (pin > 0) != positive) throw ContradictoryUnits{};
                pin = positive ? 1 : -1;
            } else if (positive) {
                for (auto v : row) covered[v] = true;
                covers.push_back(std::move(row));
            } else {
                require(row.size() == 2);
                auto a = row[0], b = row[1];
                if (!conflict[a][b]) {
                    conflict[a][b] = conflict[b][a] = 1;
                    adj[a].push_back(b);
                    adj[b].push_back(a);
                }
            }
        }
        for (unsigned v = 0; v < n; ++v) if (units[v] == 1 && !covered[v]) {
            covers.push_back({v});
            units[v] = 0;
        }
        std::sort(covers.begin(), covers.end());
        covers.erase(std::unique(covers.begin(), covers.end()), covers.end());
        require(!covers.empty());
    }

    void apply_unit(Problem& p, unsigned row, unsigned label, unsigned v) const {
        if (!units[v]) return;
        p.requires_singleton.push_back(row);
        p.eligible[row] &= units[v] > 0 ? bit(label) : ~bit(label);
    }

    // One disjoint positive row per vertex. Every component of the negative
    // graph must be a complete copy of the same conflict relation. Variables
    // outside a row's positive clause have no name yet, so explicitly match
    // them against the named vertices, checking both edges and nonedges.
    Problem layers(Work& w) const {
        const unsigned m = covers.size(), q = n/m;
        require(m <= 256 && q >= 2 && q <= 64 && q*m == n);
        Problem p(m, q, false);
        List owner(n, m), degree(m);
        for (unsigned i = 0; i < m; ++i) for (unsigned v : covers[i]) {
            require(owner[v] == m && adj[v].size() == adj[covers[i][0]].size());
            degree[i] = adj[v].size();
            owner[v] = i;
        }
        Lists copies;
        std::vector<bool> seen(n);
        for (unsigned v = 0; v < n; ++v) if (!seen[v]) {
            List component{v};
            seen[v] = true;
            for (size_t j = 0; j < component.size(); ++j) {
                w.pay(1 + adj[component[j]].size());
                for (auto u : adj[component[j]]) if (!seen[u]) {
                    seen[u] = true;
                    component.push_back(u);
                }
            }
            require(component.size() == m);
            copies.push_back(std::move(component));
        }
        Lists names(q, List(m, n)), unknown(q);
        Graph known(m, std::vector<uint8_t>(m, 2));
        unsigned best = 0;
        for (unsigned a = 0; a < q; ++a) {
            w.pay(m*m);
            for (unsigned v : copies[a]) {
                if (owner[v] == m) { unknown[a].push_back(v); continue; }
                require(names[a][owner[v]] == n);
                names[a][owner[v]] = v;
                p.eligible[owner[v]] |= bit(a);
            }
            if (unknown[a].size() < unknown[best].size()) best = a;
            for (unsigned i = 0; i < m; ++i) if (names[a][i] != n)
                for (unsigned j = 0; j < m; ++j) if (names[a][j] != n) {
                    const auto e = conflict[names[a][i]][names[a][j]];
                    require(known[i][j] == 2 || known[i][j] == e);
                    known[i][j] = e;
                }
        }
        // Try the most constrained copy first. A failed alignment may
        // decline, but no unverified match contributes to the result.
        auto align = [&](auto&& self, unsigned a, size_t depth) -> bool {
            if (depth == unknown[a].size()) return true;
            unsigned v = unknown[a][depth];
            w.pay(m);
            for (unsigned i = 0; i < m; ++i) if (names[a][i] == n && degree[i] == adj[v].size()) {
                w.pay(m);
                bool ok = true;
                for (unsigned j = 0; j < m; ++j) if (names[a][j] != n && known[i][j] != 2)
                    if (known[i][j] != conflict[v][names[a][j]]) { ok = false; break; }
                if (!ok) continue;
                names[a][i] = v;
                if (self(self, a, depth+1)) return true;
                names[a][i] = n;
            }
            return false;
        };
        require(align(align, best, 0));
        for (unsigned i = 0; i < m; ++i) for (unsigned j = 0; j < i; ++j)
            if (conflict[names[best][i]][names[best][j]]) p.connect(i,j);
        known = p.edges;
        for (unsigned a = 0; a < q; ++a) if (a != best) require(align(align, a, 0));
        for (unsigned a = 0; a < q; ++a) for (unsigned i = 0; i < m; ++i)
            apply_unit(p, i, a, names[a][i]);
        return p;
    }

    // Compact encodings may supply only lower bounds on rows and only
    // upper bounds on cells. If each variable occurs r times in the
    // q-covers, their sum gives r * #true >= r * n/q. A partition into
    // negative q-cliques gives #true <= n/q. Equality forces every one
    // of these constraints to be exact. Keep every other conflict too.
    void tighten(Work& w) {
        unsigned q = covers.front().size();
        require(q >= 3 && n%q == 0 && n/q <= 256);
        List multiplicity(n);
        bool missing = false;
        for (const auto& c : covers) {
            require(c.size() == q);
            w.pay(q*q);
            for (auto v : c) {
                ++multiplicity[v];
                for (auto u : c) if (u != v && !conflict[u][v]) missing = true;
            }
        }
        if (!missing) return;
        require(std::find(multiplicity.begin(), multiplicity.end(), 0u) == multiplicity.end());
        std::vector<bool> taken(n);
        Lists cells;
        for (unsigned v = 0; v < n; ++v) if (!taken[v]) {
            List cell{v}, candidates;
            for (auto u : adj[v]) if (!taken[u]) candidates.push_back(u);
            std::sort(candidates.begin(), candidates.end());
            auto extend = [&](auto&& self, const List& pool) -> bool {
                if (cell.size() == q) return true;
                w.pay(1 + pool.size());
                for (size_t j = 0; j + q-cell.size() <= pool.size(); ++j) {
                    w.pay(pool.size());
                    List next;
                    for (size_t k = j+1; k < pool.size(); ++k)
                        if (conflict[pool[j]][pool[k]]) next.push_back(pool[k]);
                    cell.push_back(pool[j]);
                    if (self(self, next)) return true;
                    cell.pop_back();
                }
                return false;
            };
            require(extend(extend, candidates));
            for (auto u : cell) taken[u] = true;
            cells.push_back(std::move(cell));
        }
        if (std::any_of(multiplicity.begin(), multiplicity.end(),
                        [&](unsigned k) { return k != multiplicity[0]; })) {
            // Irregular incidence can still be tight locally. Each set
            // of k cells has capacity k. If k disjoint covers live on
            // exactly those cells they must each consume one unit.
            List index(n);
            for (unsigned i = 0; i < cells.size(); ++i) for (auto v : cells[i]) index[v] = i;
            std::map<List, List> scopes;
            for (auto& c : covers) {
                w.pay(q*q);
                List key;
                for (auto v : c) key.push_back(index[v]);
                std::sort(key.begin(), key.end());
                key.erase(std::unique(key.begin(), key.end()), key.end());
                auto& vars = scopes[key];
                vars.insert(vars.end(), c.begin(), c.end());
            }
            for (auto& [key, vars] : scopes) {
                require(vars.size() == q*key.size());
                std::sort(vars.begin(), vars.end());
                require(std::adjacent_find(vars.begin(), vars.end()) == vars.end());
            }
        }
        for (auto& c : covers) for (auto u : c) for (auto v : c) if (v != u && !conflict[u][v]) {
            conflict[u][v] = 1;
            adj[u].push_back(v);
        }
        covers.insert(covers.end(), cells.begin(), cells.end());
        std::sort(covers.begin(), covers.end());
        covers.erase(std::unique(covers.begin(), covers.end()), covers.end());
    }

    // Explicit exactly-one covers can overlap. A proposed cell propagates
    // the names of its labels through the perfect matchings to nearby cells.
    // Validate the entire product graph before dropping redundant covers.
    Problem product(const List& seed, Work& w) const {
        const unsigned q = seed.size(), m = n/q;
        require(q >= 3 && q*m == n && m <= 256);
        w.pay(n + m*m);
        Problem p(m, q, true);
        Lists cells{seed};
        cells.reserve(m);
        List owner(n, m), label(n);
        for (unsigned j = 0; j < q; ++j) { owner[seed[j]] = 0; label[seed[j]] = j; }
        for (unsigned i = 0; i < cells.size(); ++i) {
            const auto& cell = cells[i];
            List cover = cell;
            std::sort(cover.begin(), cover.end());
            require(std::binary_search(covers.begin(), covers.end(), cover));
            w.pay(q*q);
            for (auto x : cell) for (auto y : cell) require(x == y || conflict[x][y]);
            for (unsigned y : adj[cell[0]]) if (owner[y] == m) {
                List next{y};
                for (unsigned j = 1; j < q; ++j) {
                    w.pay(1 + adj[y].size());
                    for (auto z : adj[y]) if (owner[z] != i && conflict[cell[j]][z]) next.push_back(z);
                    require(next.size() == j + 1);
                }
                require(cells.size() < m);
                for (unsigned j = 0; j < q; ++j) {
                    require(owner[next[j]] == m);
                    owner[next[j]] = cells.size();
                    label[next[j]] = j;
                }
                cells.push_back(std::move(next));
            }
        }
        require(cells.size() == m);
        for (unsigned v = 0; v < n; ++v) {
            w.pay(1 + adj[v].size());
            for (auto u : adj[v]) if (owner[v] != owner[u]) {
                require(label[v] == label[u]);
                p.connect(owner[v], owner[u]);
            }
        }
        for (unsigned i = 0; i < m; ++i) for (auto j : p.adj[i]) {
            w.pay(q);
            for (unsigned k = 0; k < q; ++k) require(conflict[cells[i][k]][cells[j][k]]);
        }
        for (unsigned v = 0; v < n; ++v) apply_unit(p, owner[v], label[v], v);
        // Each cover is a q-clique in the verified product, hence a cell
        // or a fixed label on q pairwise conflicting cells. Both are met.
        for (const auto& row : covers) {
            require(row.size() == q);
            w.pay(q*q);
            for (auto x : row) for (auto y : row) require(x == y || conflict[x][y]);
        }
        return p;
    }
};

} // namespace GanakInt::relations::detail
