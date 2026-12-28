// SPDX-License-Identifier: MIT
#include "subtotal.hpp"
#include "../circuit/inline.hpp"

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
            budget.charge(1 + std::popcount(vs) * std::popcount(d[u]));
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
        ++nodes;
        budget.charge(1 + std::popcount(active));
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

// Some dense tables are so restrictive that nearly all branches fail
// with many domains still open. In that case avoid scanning every live
// pair at every node. The fixed masks affect only branching, never the
// semantics of a constraint.
struct TightSearch {
    using State = std::array<uint32_t, 64>;
    Budget &budget;
    std::array<Word, 64> adj{}, heavy{}, thick{};
    std::vector<std::array<State, 32>> forb;
    Word decisions = 0, conflicts = 0;

    static bool applies(const Problem &g, Budget &work) {
        if (g.n < 4 || g.n > 64) return false;
        for (int u = 0; u < g.n; ++u)
            if (g.domain[u] > UINT32_MAX || std::popcount(g.domain[u]) <= 8 ||
                int(g.adj[u].size()) < std::max(3, g.n / 8)) return false;
        work.charge(32 * g.n * g.n);
        Word reached = 0, pending = bit(0);
        while (pending) {
            int u = take(pending);
            reached |= bit(u);
            for (int v : g.adj[u]) pending |= bit(v) & ~reached;
        }
        if (reached != low(g.n)) return false;
        // First moment under independent pair restrictions. This is
        // only a selection heuristic. Compute the comparison exactly.
        mpz_class assignments = 1, denominator = 1 << 20;
        for (int u = 0; u < g.n; ++u) {
            unsigned k = std::popcount(g.domain[u]);
            assignments *= k;
            for (int v : g.adj[u]) {
                if (u >= v) continue;
                unsigned pairs = k * std::popcount(g.domain[v]);
                unsigned allowed = pairs;
                for (Word z = g.domain[u]; z;)
                    allowed -= std::popcount(g.row[u][v][take(z)] & g.domain[v]);
                assignments *= allowed;
                denominator *= pairs;
            }
        }
        return assignments <= denominator;
    }

    TightSearch(const Problem &g, Budget &work) : budget(work), forb(g.n) {
        for (int u = 0; u < g.n; ++u) {
            for (int v : g.adj[u]) {
                int pairs = std::popcount(g.domain[u]) * std::popcount(g.domain[v]);
                int banned = 0;
                for (Word z = g.domain[u]; z;) {
                    int a = take(z);
                    auto mask = uint32_t(g.row[u][v][a] & g.domain[v]);
                    forb[u][a][v] = mask;
                    banned += std::popcount(mask);
                }
                adj[u] |= bit(v);
                if (8 * banned > 3 * pairs) heavy[u] |= bit(v);
                if (2 * banned > pairs) thick[u] |= bit(v);
            }
        }
    }

    // Propagate singletons first, then pairs. A label at a neighbor
    // can be removed only when all remaining values here forbid it.
    bool propagate(State &s, Word &active, Word units, unsigned &visits) const {
        Word pairs = 0;
        while (units || pairs) {
            int u = units ? take(units) : take(pairs);
            pairs &= ~bit(u);
            Word labels = s[u];
            const auto &a = forb[u][take(labels)];
            const auto &b = labels ? forb[u][std::countr_zero(labels)] : a;
            if (!labels) active &= ~bit(u);
            Word neighbors = adj[u] & active;
            visits += std::popcount(neighbors);
            while (neighbors) {
                int v = take(neighbors);
                uint32_t old = s[v], left = old & ~(a[v] & b[v]);
                if (!left) return false;
                s[v] = left;
                if (left != old && std::popcount(left) <= 2) {
                    if (std::has_single_bit(left)) units |= bit(v);
                    else pairs |= bit(v);
                }
            }
        }
        return true;
    }

    Subtotal solve(State &s, Word active, Word units) {
        unsigned visits = 0;
        bool ok = propagate(s, active, units, visits);
        // Cheap 32-bit mask visits, charged in groups of three.
        budget.charge(1 + (visits + (ok ? std::popcount(active) : 0) + 2) / 3);
        if (!ok) {
            ++conflicts;
            return 0;
        }
        if (!active) return 1;
        ++decisions;
        int choice = -1, high = 0, width = 1;
        for (Word remaining = active; remaining;) {
            int u = take(remaining);
            // Prefer a high effective degree, breaking close scores in
            // favor of domains with fewer surviving labels.
            int d = std::popcount(adj[u] & active) + std::popcount(heavy[u] & active) +
                    std::popcount(thick[u] & active);
            int score = d * d * d + 1, count = std::popcount(s[u]);
            if (score * width > high * count) {
                choice = u;
                high = score;
                width = count;
            }
        }
        Subtotal total;
        for (Word labels = s[choice]; labels;) {
            State child = s;
            child[choice] = uint32_t{1} << take(labels);
            auto count = solve(child, active, bit(choice));
            if (!count.zero()) total.add(count);
        }
        return total;
    }

    mpz_class run(const Problem &g) {
        State state{};
        for (int i = 0; i < g.n; ++i) state[i] = uint32_t(g.domain[i]);
        return solve(state, low(g.n), 0).integer();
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
            budget.charge(unsigned(g.adj[u].size() + 1));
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
                budget.charge(64);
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
        ++nodes;
        budget.charge(1);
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
                    budget.charge(unsigned(g.adj[u].size() + 1));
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
        const auto before = budget.used();
        if (TightSearch::applies(problem, budget)) {
            TightSearch tight(problem, budget);
            auto answer = tight.run(problem);
            detail += " tight decisions " + std::to_string(tight.decisions) +
                      " conflicts " + std::to_string(tight.conflicts);
            return answer;
        }
        if (budget.used() > before)
            detail += " tight screen work " + std::to_string(budget.used() - before);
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
    std::vector<int> marks(variables + 1);
    std::erase_if(clauses, [&](auto &row) {
        budget.charge(row.size() + 1);
        for (int x : row)
            require(x && x >= -int(variables) && x <= int(variables));
        return !circuit::normalize_clause(row, marks);
    });
}

Result tables(unsigned variables, const Clauses &clauses, Budget &budget, std::string &detail) {
    try {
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
        return answer;
    } catch (const circuit::OutOfBudget &) {
        detail += " budget exhausted";
    } catch (const Unsupported &) {
    }
    return {};
}
} // namespace

Result count_cnf(unsigned variables, Clauses clauses, Budget &budget, std::string &detail) {
    auto attempt = [&](unsigned n, Clauses &rows) {
        detail.clear();
        normalize(n, rows, budget);
        // A weak lift can tighten the ceiling for this attempt only.
        return budget.limited(budget.remaining(), [&](Budget &trial) {
            return tables(n, rows, trial, detail);
        });
    };
    try {
        auto result = attempt(variables, clauses);
        if (result || !budget.remaining()) return result;
        auto view = circuit::inline_disjunction_tree(variables, clauses, budget);
        if (!view) return {};
        result = attempt(view->n, view->clauses);
        if (result)
            detail = "inlined " + std::to_string(variables - view->n) + " ORs, " + detail;
        return result;
    } catch (const Unsupported &) {
        return {};
    }
}

Result count_cnf(unsigned variables, Clauses clauses, uint64_t work_limit, std::string &detail,
                 uint64_t *work_used) {
    return circuit::with_budget(work_limit, detail, work_used, [&](Budget &budget) {
        return finite_domain::count_cnf(variables, std::move(clauses), budget, detail);
    });
}

} // namespace GanakInt::finite_domain
