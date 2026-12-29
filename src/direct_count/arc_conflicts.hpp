// SPDX-License-Identifier: MIT
#pragma once
#include "circuit/formula.hpp"
#include "circuit/disjoint_sets.hpp"

#include <array>
#include <bit>
#include <climits>
#include <cstdlib>
#include <map>
#include <set>


namespace GanakInt::arc_conflicts {
using circuit::Budget;
using circuit::Clause;
using circuit::Clauses;
using circuit::DisjointSets;
using Price = std::array<mpq_class, 2>;
using Z = mpz_class;
using Pair = std::array<Z, 2>;
using Word = unsigned long;
struct Unsupported {};
inline void require(bool test) {
    if (!test) throw Unsupported{};
}

// Arc (i,j) conflicts with (j,k) when the two variables are distinct.
// Loops thus exclude every other incident arc. Recover signed literals
// from this graph without any ordering or polarity assumptions.
struct Graph {
    unsigned size = 0, root = 0;
    std::vector<std::vector<int>> arc;
    Clauses local;
};

class Counter {
    unsigned n;
    Budget &work;
    std::vector<Pair> w;
    using Values = std::vector<int>;

    bool propagate(Clauses &rows, Values &v) {
        bool changed;
        do {
            changed = false;
            unsigned kept = 0;
            for (auto &row : rows) {
                work.charge(row.size() + 1);
                unsigned size = 0;
                bool sat = false;
                for (int x : row) {
                    int y = v[std::abs(x)];
                    if (y == x) {
                        sat = true;
                        break;
                    }
                    if (!y) row[size++] = x;
                }
                if (sat) continue;
                if (!size) return false;
                if (size == 1) {
                    v[std::abs(row[0])] = row[0];
                    changed = true;
                } else {
                    row.resize(size);
                    rows[kept++].swap(row);
                }
            }
            rows.resize(kept);
        } while (changed);
        return true;
    }

    Graph recognize(const Clauses &rows) {
        // Only one common star may interact with other constraints.
        // Its complement consists of variables used exclusively in
        // exclusions. Propose the largest such connected component,
        // together with its neighbors, then verify every edge.
        std::vector<int> pure(n + 1);
        for (const auto &c : rows) {
            work.charge(c.size() + 1);
            for (int x : c) {
                int &u = pure[std::abs(x)];
                if (c.size() != 2 || (u && u != x)) u = INT_MAX;
                else u = x;
            }
        }
        DisjointSets sets(n + 1);
        for (const auto &c : rows)
            if (c.size() == 2 && pure[std::abs(c[0])] == c[0] && pure[std::abs(c[1])] == c[1])
                sets.join(std::abs(c[0]), std::abs(c[1]));
        std::vector<unsigned> freq(n + 1);
        for (unsigned i = 1; i <= n; ++i)
            if (pure[i] && pure[i] != INT_MAX) ++freq[sets.find(i)];
        unsigned largest = unsigned(std::max_element(freq.begin(), freq.end()) - freq.begin());
        require(freq[largest] >= 2);
        std::set<unsigned> vars;
        for (const auto &c : rows)
            if (c.size() == 2 && (sets.find(std::abs(c[0])) == largest || sets.find(std::abs(c[1])) == largest))
                for (int x : c) vars.insert(std::abs(x));
        unsigned m = 1;
        while (m * m < vars.size()) ++m;
        // The subset loop and its arithmetic are charged in full before use.
        require(m >= 3 && m <= 30 && m * m == vars.size());
        const unsigned count = m * m;
        work.charge(uint64_t(count) * count * 2);
        std::vector<int> index(n + 1, -1), label(count);
        int next = 0;
        for (auto x : vars) index[x] = next++;
        std::vector<std::vector<bool>> adj(count, std::vector<bool>(count));
        Graph g;
        std::set<int> touched;
        for (auto &c : rows) {
            if (c.size() == 2 && index[std::abs(c[0])] >= 0 && index[std::abs(c[1])] >= 0) {
                for (int x : c) {
                    int &lit = label[index[std::abs(x)]];
                    require(!lit || lit == -x);
                    lit = -x;
                }
                int i = index[std::abs(c[0])], j = index[std::abs(c[1])];
                adj[i][j] = adj[j][i] = true;
            } else {
                for (int x : c)
                    if (index[std::abs(x)] >= 0) touched.insert(index[std::abs(x)]);
                g.local.push_back(c);
            }
        }
        std::vector<unsigned> loops;
        for (unsigned i = 0; i < count; ++i) {
            unsigned deg = std::count(adj[i].begin(), adj[i].end(), true);
            require(label[i] && (deg == 2 * m - 2 || deg == 2 * m - 1));
            if (deg == 2 * m - 2) loops.push_back(i);
        }
        require(loops.size() == m);
        std::map<std::pair<unsigned, unsigned>, std::vector<unsigned>> pairs;
        for (unsigned i = 0; i < count; ++i) {
            if (std::find(loops.begin(), loops.end(), i) != loops.end()) continue;
            std::vector<unsigned> endpoints;
            for (unsigned j = 0; j < m; ++j)
                if (adj[i][loops[j]]) endpoints.push_back(j);
            require(endpoints.size() == 2);
            pairs[{endpoints[0], endpoints[1]}].push_back(i);
        }
        // Choose one of the two opposite arcs arbitrarily. Incidence
        // with that row then determines all directions up to transpose.
        std::vector<std::vector<unsigned>> id(m, std::vector<unsigned>(m));
        for (unsigned i = 0; i < m; ++i) {
            id[i][i] = loops[i];
            for (unsigned j = i + 1; j < m; ++j) {
                auto &e = pairs[{i, j}];
                require(e.size() == 2);
                if (i ? !adj[id[0][i]][e[0]] : j > 1 && adj[id[0][1]][e[0]]) std::swap(e[0], e[1]);
                id[i][j] = e[0];
                id[j][i] = e[1];
            }
        }
        for (unsigned i = 0; i < count; ++i)
            for (unsigned j = 0; j < i; ++j)
                require(adj[id[i / m][i % m]][id[j / m][j % m]] == (i / m == j % m || i % m == j / m));

        g.size = m;
        g.arc.resize(m, std::vector<int>(m));
        for (unsigned root = 0; root < m; ++root)
            for (bool transposed : {false, true}) {
                unsigned hits = 0;
                for (unsigned j = 0; j < m; ++j)
                    hits += touched.count(transposed ? id[j][root] : id[root][j]);
                if (hits != touched.size()) continue;
                g.root = root;
                for (unsigned i = 0; i < m; ++i)
                    for (unsigned j = 0; j < m; ++j)
                        g.arc[i][j] = label[transposed ? id[j][i] : id[i][j]];
                return g;
            }
        throw Unsupported{};
    }

    struct Component {
        Clause vars;
        Clauses rows;
        std::vector<unsigned> columns;
    };
    struct Term {
        Z factor;
        std::vector<Pair> price;
    };
    // Small local CNF only. A complete term has one price pair per
    // exposed arc, absorbing every assignment to its private component.
    Z local(const Component &c, Values &value, unsigned depth) {
        work.charge(c.vars.size() + 1);
        int branch = 0;
        size_t best = SIZE_MAX;
        for (auto &row : c.rows) {
            work.charge(row.size());
            bool sat = false;
            unsigned live = 0;
            int candidate = 0;
            for (int x : row) {
                int y = value[std::abs(x)];
                if (y == x) {
                    sat = true;
                    break;
                }
                if (!y) {
                    ++live;
                    candidate = x;
                }
            }
            if (sat) continue;
            if (!live) return 0;
            if (live < best) {
                branch = candidate;
                best = live;
            }
        }
        if (!branch) {
            Z sum = 1;
            for (int x : c.vars)
                if (value[x]) sum *= w[x][value[x] > 0];
                else sum *= w[x][0] + w[x][1];
            return sum;
        }
        require(depth < 128);
        int x = std::abs(branch);
        value[x] = branch;
        Z result = local(c, value, depth + 1);
        if (best != 1) {
            value[x] = -branch;
            result += local(c, value, depth + 1);
        }
        value[x] = 0;
        return result;
    }

    void separate(const Graph &g, const std::vector<bool> &external, Clauses rows, Values fixed,
                  int sign, unsigned depth, std::vector<Term> &terms) {
        work.charge(n + 1);
        if (!propagate(rows, fixed)) return;
        DisjointSets sets(n + 1);
        std::vector<unsigned> degree(n + 1);
        for (const auto &c : rows)
            for (int x : c) {
                sets.join(std::abs(c[0]), std::abs(x));
                ++degree[std::abs(x)];
            }
        std::map<unsigned, Component> components;
        Term t{sign, std::vector<Pair>(g.size)};
        for (unsigned x = 1; x <= n; ++x)
            if (!external[x]) {
                if (fixed[x]) t.factor *= w[x][fixed[x] > 0];
                else if (!degree[x]) t.factor *= w[x][0] + w[x][1];
                else components[sets.find(x)].vars.push_back(int(x));
            }
        for (unsigned j = 0; j < g.size; ++j) {
            unsigned x = std::abs(g.arc[g.root][j]);
            components[sets.find(x)].columns.push_back(j);
            components[sets.find(x)].vars.push_back(int(x));
        }
        for (auto &c : rows) components[sets.find(std::abs(c[0]))].rows.push_back(c);
        for (auto &[id, c] : components)
            if (c.columns.size() > 1) {
                require(depth < 16);
                int y = *std::max_element(c.vars.begin(), c.vars.end(),
                    [&](int a, int b) { return degree[a] < degree[b]; });
                for (int lit : {y, -y}) {
                    fixed[y] = lit;
                    separate(g, external, rows, fixed, sign, depth + 1, terms);
                }
                return;
            }
        for (auto &[id, c] : components) {
            if (c.columns.empty()) {
                t.factor *= local(c, fixed, 0);
            } else {
                unsigned j = c.columns.front();
                int lit = g.arc[g.root][j], x = std::abs(lit);
                int old = fixed[x];
                for (unsigned b = 0; b < 2; ++b) {
                    int choice = b ? lit : -lit;
                    if (old && old != choice) continue;
                    fixed[x] = choice;
                    t.price[j][b] = local(c, fixed, 0);
                }
                fixed[x] = old;
            }
        }
        if (t.factor != 0) {
            require(terms.size() < 64);
            terms.push_back(std::move(t));
        }
    }

    // Price one row of arcs. For a proposed set S of sinks, an arc
    // outside S is forced absent. Tabulate the choices of the other
    // arcs on two halves of S. Exclude the loop from both products.
    template<class T> struct Row {
        T empty, loop, inactive;
        std::vector<T> halves[2];
        Row(const std::vector<std::array<T, 2>> &p, unsigned i, unsigned split) {
            unsigned m = p.size();
            for (unsigned side = 0; side < 2; ++side) {
                auto &a = halves[side];
                a.push_back(1);
                for (unsigned j = side ? split : 0; j < (side ? m : split); ++j) {
                    size_t size = a.size();
                    a.resize(2 * size);
                    for (size_t u = 0; u < size; ++u) {
                        a[u + size] = a[u];
                        if (j != i) {
                            a[u + size] *= p[j][0] + p[j][1];
                            a[u] *= p[j][0];
                        }
                    }
                }
            }
            empty = halves[0][0] * halves[1][0];
            loop = empty * p[i][1];
            empty *= p[i][0];
            inactive = p[i][0];
        }
        T cost(bool sink, unsigned a, unsigned b) const {
            if (sink) return empty;
            return loop + halves[0][a] * halves[1][b] * inactive - empty;
        }
    };

    Z evaluate(const Graph &g, const Values &fixed) {
        const unsigned m = g.size, root = g.root, split = m / 2;
        std::vector<bool> external(n + 1);
        for (auto &row : g.arc)
            for (int x : row) external[std::abs(x)] = true;
        std::vector<Term> terms;
        // Delete a long clause by subtracting the branch falsifying it.
        // This often disconnects the local factors without a large table.
        auto rows = g.local;
        if (!rows.empty()) {
            auto it = std::max_element(rows.begin(), rows.end(),
                [](auto &a, auto &b) { return a.size() < b.size(); });
            if (it->size() >= 3) {
                auto cut = *it;
                rows.erase(it);
                auto off = fixed;
                for (int x : cut) off[std::abs(x)] = -x;
                separate(g, external, rows, off, -1, 0, terms);
            }
        }
        separate(g, external, rows, fixed, 1, 0, terms);
        if (terms.empty()) return 0;
        work.charge(uint64_t(m + terms.size()) * ((1u << m) + (4u << (m - split))));
        std::vector<Row<Word>> simple;
        for (unsigned i = 0; i < m; ++i) {
            if (i == root) continue;
            Z bound = 1;
            std::vector<std::array<Word, 2>> price(m);
            for (unsigned j = 0; j < m; ++j) {
                int x = g.arc[i][j];
                auto &pair = w[std::abs(x)];
                bound *= pair[0] + pair[1];
                require(mpz_fits_ulong_p(bound.get_mpz_t()));
                price[j] = {pair[x < 0].get_ui(), pair[x > 0].get_ui()};
            }
            simple.emplace_back(price, i, split);
        }
        std::vector<Row<Z>> special;
        size_t bytes = 0;
        for (auto &t : terms) {
            size_t bits = m;
            for (auto &p : t.price)
                bits += std::max(mpz_sizeinbase(p[0].get_mpz_t(), 2), mpz_sizeinbase(p[1].get_mpz_t(), 2));
            bytes += (size_t(2) << (m - split)) * (64 + bits / 8);
            require(bytes < (size_t(1) << 28));
            special.emplace_back(t.price, root, split);
        }
        // S is precisely the set of vertices with no outgoing arcs.
        // Each other vertex either has only a loop, or a nonempty
        // subset of arcs into S. Rows are now independent. Accumulate
        // each term separately to keep common scalar factors outside.
        std::vector<Z> sums(terms.size());
        for (unsigned mask = 0; mask < (1u << m); ++mask) {
            unsigned a = mask & ((1u << split) - 1), b = mask >> split;
            Z value = 1;
            for (unsigned i = 0; i < m; ++i)
                if (i != root) value *= simple[i - (i > root)].cost((mask >> i) & 1, a, b);
            for (unsigned j = 0; j < terms.size(); ++j) {
                Z factor = special[j].cost((mask >> root) & 1, a, b);
                mpz_addmul(sums[j].get_mpz_t(), value.get_mpz_t(), factor.get_mpz_t());
            }
        }
        Z sum = 0;
        for (unsigned j = 0; j < terms.size(); ++j) sum += terms[j].factor * sums[j];
        return sum;
    }

    // A verified exactly-one clause gives disjoint cases. No dependency
    // on clause order in verification of the graph or coverage of cases.
    Clause choose(const Clauses &rows) {
        std::vector<std::vector<int>> implied(2 * n + 1);
        std::vector<unsigned> candidates;
        auto id = [&](int x) { return x + int(n); };
        for (unsigned j = 0; j < rows.size(); ++j) {
            auto &c = rows[j];
            if (c.size() == 2) {
                implied[id(-c[0])].push_back(c[1]);
                implied[id(-c[1])].push_back(c[0]);
            } else if (c.size() >= 3)
                candidates.push_back(j);
        }
        // A path x => !y also proves the exclusion, e.g. for a
        // sequential at-most-one encoding. Bound unsuccessful probing.
        std::stable_sort(candidates.begin(), candidates.end(),
            [&](unsigned a, unsigned b) { return rows[a].size() > rows[b].size(); });
        const auto start = work.used();
        std::vector<unsigned> seen(2 * n + 1);
        unsigned epoch = 0;
        std::vector<int> queue;
        for (unsigned j : candidates) {
            auto &c = rows[j];
            bool ok = true;
            for (unsigned i = 0; ok && i + 1 < c.size(); ++i) {
                if (work.used() - start > (1u << 20)) return {};
                ++epoch;
                queue.assign(1, c[i]);
                seen[id(c[i])] = epoch;
                for (size_t t = 0; t < queue.size(); ++t) {
                    const auto &next = implied[id(queue[t])];
                    work.charge(next.size() + 1);
                    for (int x : next)
                        if (seen[id(x)] != epoch) {
                            queue.push_back(x);
                            seen[id(x)] = epoch;
                        }
                }
                for (unsigned r = i + 1; r < c.size(); ++r)
                    if (seen[id(-c[r])] != epoch) {
                        ok = false;
                        break;
                    }
            }
            if (ok) return c;
        }
        return {};
    }

  public:
    Counter(unsigned vars, Budget &b) : n(vars), work(b), w(n + 1) {}
    mpq_class run(const Clauses &input, const std::vector<Price> &prices) {
        require(prices.empty() || prices.size() == n + 1);
        Z den = 1;
        for (unsigned i = 1; i <= n; ++i) {
            if (prices.empty()) w[i] = {1, 1};
            else {
                const auto &p = prices[i];
                require(p[0] > 0 && p[1] > 0);
                for (const auto &q : p)
                    require(mpz_sizeinbase(q.get_den_mpz_t(), 2) <= 128);
                Z d;
                mpz_lcm(d.get_mpz_t(), p[0].get_den_mpz_t(), p[1].get_den_mpz_t());
                for (unsigned b = 0; b < 2; ++b) {
                    w[i][b] = d / p[b].get_den() * p[b].get_num();
                    require(mpz_sizeinbase(w[i][b].get_mpz_t(), 2) <= 64);
                }
                den *= d;
            }
        }
        Clauses rows;
        Values fixed(n + 1);
        std::vector<int> marks(n + 1);
        for (auto row : input) {
            work.charge(row.size() + 1);
            for (int x : row) require(x && x >= -int(n) && x <= int(n));
            if (circuit::normalize_clause(row, marks)) rows.push_back(std::move(row));
        }
        if (!propagate(rows, fixed)) throw Unsupported{};
        auto split = choose(rows);
        if (split.empty()) split.push_back(0);
        Z sum = 0;
        for (int x : split) {
            auto v = fixed;
            auto sub = rows;
            if (x) v[std::abs(x)] = x;
            if (!propagate(sub, v)) continue;
            sum += evaluate(recognize(sub), v);
        }
        mpq_class q(sum, den);
        q.canonicalize();
        return q;
    }
};

// Every complete matrix of order >= 3 has at least nine signed
// variables incident on at least four conflicting neighbors each.
// This cheap prefilter can miss exclusions exposed only by propagation.
inline bool candidate(unsigned n, const Clauses &rows) {
    if (n < 9 || n > 8192 || rows.size() > 150000 || rows.size() < 21) return false;
    std::vector<unsigned> degree(2 * n + 1);
    unsigned hits = 0;
    for (const auto &row : rows)
        if (row.size() == 2)
            for (int x : row) {
                if (!x || x < -int(n) || x > int(n)) return false;
                if (++degree[int(n) + x] == 4 && ++hits == 9) return true;
            }
    return false;
}

inline std::optional<mpq_class> count(unsigned n, const Clauses &rows, const std::vector<Price> &prices,
                                      Budget &budget) try {
    budget.charge(n + rows.size());
    if (!candidate(n, rows)) return {};
    return Counter(n, budget).run(rows, prices);
} catch (const Unsupported &) {
    return {};
} catch (const circuit::OutOfBudget &) {
    return {};
}
} // namespace GanakInt::arc_conflicts
