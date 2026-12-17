// SPDX-License-Identifier: MIT
#include "subtotal.hpp"

#include "../color_count.hpp"
#include <algorithm>
#include <cstdlib>
#include <new>
#include <utility>

namespace GanakInt::finite_domain {
namespace {

// Contiguous table rows for small, densely connected CSPs. Restrict
// propagation to assignments and small domains, the cases where it can
// discard values most cheaply. Full propagation is just a pruning choice.
struct DenseSearch {
    const Problem &g;
    Budget &budget;
    uint64_t nodes = 0;
    using D = std::array<Word, 64>;
    std::array<Word, 64> adj{};
    std::vector<std::vector<D>> forb;
    explicit DenseSearch(const Problem &graph, Budget &c) : g(graph), budget(c), forb(g.n) {
        for (int i = 0; i < g.n; ++i) {
            forb[i].resize(64);
            for (int j : g.adj[i]) {
                adj[i] |= bit(j);
                for (int a = 0; a < 64; ++a)
                    forb[i][a][j] = g.row[i][j][a];
            }
        }
    }

    bool propagate(D &d, Word &active, Word pending) {
        while (pending) {
            const int u = take(pending);
            Word vs = adj[u] & active;
            Word s = d[u];
            if (!s)
                return false;
            const D &first = forb[u][take(s)];
            if (!s)
                active &= ~bit(u);
            while (vs) {
                int v = take(vs);
                Word cut = d[v] & first[v];
                for (Word z = s; cut && z;)
                    cut &= forb[u][take(z)][v];
                if (!cut)
                    continue;
                if (!(d[v] ^= cut))
                    return false;
                if (std::popcount(d[v]) <= 3)
                    pending |= bit(v);
            }
        }
        return true;
    }

    // Active neighbours of u that still forbid a pair of live labels with
    // u. Others no longer constrain u and are left out of degrees and
    // components.
    Word live_neighbors(const D &d, int u, Word active) const {
        Word live = 0;
        for (Word vs = adj[u] & active; vs;) {
            const int v = take(vs);
            for (Word as = d[u]; as;)
                if (forb[u][take(as)][v] & d[v]) {
                    live |= bit(v);
                    break;
                }
        }
        return live;
    }

    Subtotal solve(D &d, Word active, Word pending) {
        budget.visit(nodes);
        if (!propagate(d, active, pending))
            return 0;
        Subtotal factor = 1;
        int best = -1, degree = 0, size = 1;
        for (Word left = active; left;) {
            int u = take(left);
            int k = std::popcount(d[u]);
            int e = std::popcount(live_neighbors(d, u, active));
            if (!e) {
                factor.multiply(k);
                active ^= bit(u);
            } else if (e * size > degree * k) {
                best = u;
                degree = e;
                size = k;
            }
        }
        if (best < 0)
            return factor;
        if (std::popcount(active) <= 16) {
            Word comp = 0, todo = bit(best);
            while (todo) {
                int u = take(todo);
                comp |= bit(u);
                todo |= live_neighbors(d, u, active) & ~comp;
            }
            if (comp != active) {
                Subtotal other = solve(d, active ^ comp, 0);
                if (other.zero())
                    return 0;
                factor.multiply(other);
                active = comp;
            }
        }
        Subtotal sum;
        for (Word lab = d[best]; lab;) {
            int a = take(lab);
            D sub = d;
            sub[best] = bit(a);
            sum.add(solve(sub, active, bit(best)));
        }
        sum.multiply(factor);
        return sum;
    }
    Subtotal run() {
        D d{};
        std::copy_n(g.domain.begin(), g.n, d.begin());
        for (int u = 0; u < g.n; ++u)
            if (!d[u])
                return 0;
        return solve(d, low(g.n), low(g.n));
    }
};

struct SparseSearch {
    const Problem &g;
    Budget &budget;
    uint64_t nodes = 0;
    // Domains are copied along the recursion. Active excludes propagated
    // singletons, which have one extension. A missing support prunes a value.
    bool propagate(Domains &d, Set &active, int seed) {
        std::array<int, max_domains> todo{};
        Set pending;
        int count = 0;
        auto push = [&](int u) {
            if (!pending[u]) {
                pending.set(u);
                todo[count++] = u;
            }
        };
        if (seed >= 0)
            push(seed);
        else
            for (int u = 0; u < g.n; ++u)
                if (active[u])
                    push(u);
        while (count) {
            int u = todo[--count];
            pending.reset(u);
            if (!d[u])
                return false;
            if (std::has_single_bit(d[u]))
                active.reset(u);
            budget.tick(unsigned(g.adj[u].size() + 1));
            for (int v : g.adj[u])
                if (active[v]) {
                    Word cut = d[v], s = d[u];
                    const auto &f = g.row[u][v];
                    do {
                        cut &= f[take(s)];
                    } while (cut && s);
                    if (cut) {
                        if (!(d[v] &= ~cut))
                            return false;
                        push(v);
                    }
                }
        }
        return true;
    }

    // Exact sum-product on a tree. A child's message gives the number of
    // assignments below that edge for each possible parent value.
    mpz_class tree(const Domains &d, const std::vector<int> &order,
                   const std::array<int, max_domains> &parent) {
        int root = order.front();
        if (order.size() == 1)
            return std::popcount(d[root]);
        std::vector<std::vector<mpz_class>> values(g.n);
        for (int v : order)
            values[v].assign(64, 1);
        for (auto it = order.rbegin(); it != order.rend() && *it != root; ++it) {
            int v = *it, u = parent[v];
            for (Word as = d[u]; as;) {
                int a = take(as);
                Word possible = d[v] & ~g.row[u][v][a];
                budget.tick(64);
                mpz_class subtotal = 0;
                while (possible)
                    subtotal += values[v][take(possible)];
                values[u][a] *= subtotal;
            }
        }
        mpz_class total = 0;
        for (Word as = d[root]; as;)
            total += values[root][take(as)];
        return total;
    }

    mpz_class solve(Domains d, Set active, int seed) {
        budget.visit(nodes);
        if (!propagate(d, active, seed))
            return 0;
        if (active.none())
            return 1;
        std::array<int, max_domains> parent;
        Set rest = active;
        mpz_class answer = 1;
        for (int root = 0; root < g.n; ++root)
            if (rest[root]) {
                std::vector<int> order{root};
                rest.reset(root);
                int edges = 0, best = -1, score = 0, divisor = 1;
                for (size_t i = 0; i < order.size(); ++i) {
                    int u = order[i], degree = 0;
                    budget.tick(unsigned(g.adj[u].size() + 1));
                    for (int v : g.adj[u])
                        if (active[v]) {
                            Word as = d[u];
                            bool interacts = false;
                            while (as)
                                if (g.row[u][v][take(as)] & d[v]) {
                                    interacts = true;
                                    break;
                                }
                            if (!interacts)
                                continue;
                            ++degree;
                            if (rest[v]) {
                                rest.reset(v);
                                order.push_back(v);
                                parent[v] = u;
                            }
                        }
                    edges += degree;
                    int width = std::popcount(d[u]);
                    if (degree * divisor > score * width) {
                        best = u;
                        score = degree;
                        divisor = width;
                    }
                }
                if (edges == 2 * int(order.size() - 1))
                    answer *= tree(d, order, parent);
                else {
                    Set block;
                    for (int u : order)
                        block.set(u);
                    // Equal complete effects over the surviving neighbor domains
                    // can be counted once with the number of original labels.
                    Word labels = d[best];
                    mpz_class subtotal = 0;
                    while (labels) {
                        int a = take(labels);
                        unsigned mult = 1;
                        for (Word test = labels; test;) {
                            int b = take(test);
                            bool same = true;
                            for (int v : g.adj[best])
                                if (block[v]) {
                                    const auto &f = g.row[best][v];
                                    if ((f[a] ^ f[b]) & d[v]) {
                                        same = false;
                                        break;
                                    }
                                }
                            if (same) {
                                ++mult;
                                labels ^= bit(b);
                            }
                        }
                        d[best] = bit(a);
                        subtotal += mult * solve(d, block, best);
                    }
                    answer *= subtotal;
                }
                if (answer == 0)
                    break;
            }
        return answer;
    }
};
mpz_class solve_problem(const Problem &problem, Budget &budget, std::string &detail) {
    budget.check();
    unsigned arcs = 0;
    bool small_domains = true;
    for (int v = 0; v < problem.n; ++v) {
        const int labels = std::popcount(problem.domain[v]);
        if (labels == 0)
            return 0;
        small_domains &= labels <= 8;
        arcs += problem.adj[v].size();
    }
    if (small_domains && arcs >= 2u * problem.n) {
        std::string info;
        auto count = count_small_domains(problem, budget, info);
        detail += " " + info;
        return count;
    }
    if (problem.n <= 64 && arcs >= 4u * problem.n) {
        DenseSearch search(problem, budget);
        mpz_class answer = search.run().integer();
        detail += " dense nodes=" + std::to_string(search.nodes);
        return answer;
    }
    Set active;
    for (int v = 0; v < problem.n; ++v)
        active.set(v);
    SparseSearch search{problem, budget};
    mpz_class answer = search.solve(problem.domain, active, -1);
    detail += " nodes=" + std::to_string(search.nodes);
    return answer;
}

// Sorting and deduplicating literals makes probe scopes sets. A tautology
// contributes no restriction. Its variables remain in the declared universe.
void normalize(unsigned variables, Clauses &clauses, Budget &budget) {
    require(within_limits(variables, clauses));
    size_t kept = 0;
    for (size_t i = 0; i < clauses.size(); ++i) {
        auto &row = clauses[i];
        budget.tick(static_cast<unsigned>(row.size() + 1));
        for (int x : row)
            require(x && x >= -int(variables) && x <= int(variables));
        std::sort(row.begin(), row.end(), [](int a, int b) {
            if (std::abs(a) != std::abs(b))
                return std::abs(a) < std::abs(b);
            return a < b;
        });
        row.erase(std::unique(row.begin(), row.end()), row.end());
        if (std::adjacent_find(row.begin(), row.end(), [](int a, int b) { return a == -b; }) != row.end())
            continue;
        if (i != kept)
            clauses[kept] = std::move(row);
        ++kept;
    }
    clauses.resize(kept);
}

std::vector<uint32_t> find_anchor(const color::Coloring &coloring) {
    const auto &edges = coloring.edges;
    // A verified clique can have its colors fixed to distinct representatives.
    // Stop after finding a clique of four or spending the probe allowance.
    const size_t wanted = std::min<size_t>(4, coloring.colors);
    std::vector<uint32_t> best = coloring.fixed_triangle;
    unsigned inspected = 0;
    for (uint32_t a = 0; a < edges.size() && best.size() < wanted; ++a) {
        if (best.empty())
            best = {a};
        const auto &neighbors = edges[a];
        for (uint32_t b : neighbors)
            if (b > a) {
                if (best.size() < 2)
                    best = {a, b};
                if (best.size() >= wanted)
                    return best;
                std::vector<uint32_t> common;
                for (uint32_t c : neighbors)
                    if (c > b) {
                        if (++inspected > 100000)
                            return best;
                        if (!std::binary_search(edges[b].begin(), edges[b].end(), c))
                            continue;
                        if (best.size() < 3)
                            best = {a, b, c};
                        if (best.size() >= wanted)
                            return best;
                        for (uint32_t d : common) {
                            if (++inspected > 100000)
                                return best;
                            if (std::binary_search(edges[c].begin(), edges[c].end(), d))
                                return {a, b, c, d};
                        }
                        common.push_back(c);
                    }
            }
    }
    return best;
}

} // namespace

Result count_cnf(unsigned variables, Clauses clauses, Deadline deadline, std::string &detail) {
    detail.clear();
    Budget budget{deadline};
    try {
        budget.check();
        normalize(variables, clauses, budget);
        if (std::any_of(clauses.begin(), clauses.end(), [](const auto &row) { return row.empty(); }))
            return mpz_class(0);
        if (clauses.empty())
            return mpz_class(1) << variables;
        const bool binary =
            std::all_of(clauses.begin(), clauses.end(), [](const auto &row) { return row.size() <= 2; });
        if (binary && (variables > 4096 || clauses.size() > 60000))
            return {};
        Problem problem = lift(variables, clauses, budget, detail);
        const mpz_class orbit_size = order_orbits(problem, budget, detail);
        mpz_class answer = solve_problem(problem, budget, detail);
        answer *= orbit_size;
        answer <<= problem.free_vars;
        budget.check();
        return answer;
    } catch (const BudgetExceeded &) {
        detail += " budget exhausted";
    } catch (const Unsupported &) {
    } catch (const std::bad_alloc &) {
    }
    return {};
}

Result count_coloring(const color::Coloring &coloring, Deadline deadline) {
    Budget budget{deadline};
    try {
        budget.check();
        if (coloring.colors == 0)
            return mpz_class(0);
        require(coloring.colors <= 8 && coloring.edges.size() <= max_domains);
        Problem problem;
        problem.init(static_cast<int>(coloring.edges.size()));
        for (int v = 0; v < problem.n; ++v)
            problem.domain[v] = low(coloring.colors);
        for (int u = 0; u < problem.n; ++u) {
            for (uint32_t v : coloring.edges[u])
                if (v > unsigned(u)) {
                    for (int label = 0; label < int(coloring.colors); ++label)
                        problem.exclude(u, bit(label), v, bit(label));
                }
        }
        // Every injection of the clique's vertices into the palette has the
        // same number of extensions. For an input with a fixed triangle,
        // restore only the ratio of the two orbit sizes.
        const auto anchor = find_anchor(coloring);
        mpz_class multiplicity = 1;
        for (unsigned i = 0; i < anchor.size(); ++i) {
            problem.domain[anchor[i]] = bit(i);
            if (i >= coloring.fixed_triangle.size())
                multiplicity *= coloring.colors - i;
        }
        std::string detail;
        mpz_class answer = solve_problem(problem, budget, detail);
        answer *= multiplicity;
        return answer;
    } catch (const BudgetExceeded &) {
    } catch (const Unsupported &) {
    } catch (const std::bad_alloc &) {
    }
    return {};
}

} // namespace GanakInt::finite_domain
