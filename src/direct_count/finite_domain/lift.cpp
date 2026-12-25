// SPDX-License-Identifier: MIT
// A domain label represents a distinct assignment of one group of CNF
// variables. Probing can discard a pattern only after deriving a conflict.
// The compiler then represents every original clause as a forbidden tuple.
#include "problem.hpp"

#include <algorithm>
#include <cstdlib>
#include <map>
#include <utility>

namespace GanakInt::finite_domain {
namespace {
using Row = std::vector<int>;

int slot(int literal) { return 2 * std::abs(literal) + (literal < 0); }

struct Probe {
    Budget &budget;
    const Clauses &clauses;
    std::vector<Row> implications, longer;
    Row assigned, trail, touched;
    std::vector<char> in_triple;
    std::vector<Word> fixed, truth;
    int labels = 0;
    unsigned work = 0;
    // Total propagation work over all proposals, independent of the clock.
    static constexpr unsigned max_work = 12000000;
    void charge(unsigned n = 1) {
        budget.charge(n);
        require((work += n) <= max_work);
    }
    Probe(int nv, const Clauses &cs, Budget &c)
        : budget(c), clauses(cs), implications(2 * nv + 2), longer(2 * nv + 2), assigned(nv + 1),
          in_triple(2 * nv + 2), fixed(nv + 1), truth(nv + 1) {
        for (const auto &row : cs)
            if (row.size() == 3) {
                for (int x : row)
                    in_triple[slot(-x)] = true;
                budget.charge();
            }
        for (int j = 0; j < int(cs.size()); ++j) {
            const auto &row = cs[j];
            budget.charge(unsigned(row.size()));
            if (row.size() == 2) {
                implications[slot(-row[0])].push_back(row[1]);
                implications[slot(-row[1])].push_back(row[0]);
            } else if (row.size() == 3 || (row.size() > 3 && row.size() <= 6 && cs.size() <= 40000) ||
                       (row.size() >= 5 && row.size() <= 16 &&
                        std::all_of(row.begin(), row.end(), [&](int x) { return in_triple[slot(x)]; })))
                for (int x : row)
                    longer[slot(-x)].push_back(j);
        }
    }
    bool force(int x) {
        int &here = assigned[std::abs(x)];
        if (here)
            return here == x;
        here = x;
        trail.push_back(x);
        return true;
    }
    // Clauses used here only prune the proposed table. It is safe to
    // ignore costly clauses while probing. ALL clauses are projected later.
    bool propagate(size_t start) {
        for (size_t t = start; t < trail.size(); ++t) {
            int s = slot(trail[t]);
            charge(unsigned(implications[s].size() + 1));
            for (int x : implications[s])
                if (!force(x))
                    return false;
            for (int j : longer[s]) {
                int open = 0;
                charge(unsigned(clauses[j].size()));
                bool skip = false;
                for (int x : clauses[j]) {
                    int y = assigned[std::abs(x)];
                    if (y == x || (!y && open)) {
                        skip = true;
                        break;
                    }
                    if (!y)
                        open = x;
                }
                if (!skip && (!open || !force(open)))
                    return false;
            }
        }
        return true;
    }
    void enumerate(const Row &scope, int i) {
        charge(unsigned(scope.size() + 1));
        while (i < int(scope.size()) && assigned[std::abs(scope[i])])
            ++i;
        if (i < int(scope.size())) {
            for (int x : {scope[i], -scope[i]}) {
                size_t start = trail.size();
                if (force(x) && propagate(start))
                    enumerate(scope, i + 1);
                while (trail.size() > start) {
                    assigned[std::abs(trail.back())] = 0;
                    trail.pop_back();
                }
                if (labels > max_labels)
                    return;
            }
            return;
        }
        // Scope is a clause. Its all-false pattern is impossible.
        if (std::none_of(scope.begin(), scope.end(), [&](int x) { return assigned[std::abs(x)] == x; }))
            return;
        if (++labels > max_labels)
            return;
        charge(unsigned(trail.size()));
        for (int x : trail) {
            int v = std::abs(x);
            if (!fixed[v])
                touched.push_back(v);
            fixed[v] |= bit(labels - 1);
            if (x > 0)
                truth[v] |= bit(labels - 1);
        }
    }
    void reset() {
        for (int v : touched)
            fixed[v] = truth[v] = 0;
        touched.clear();
        labels = 0;
    }
};

struct Term {
    int u;
    Word fail;
};
using Residual = std::vector<Term>;

// Factor a forbidden box over three or more blocks using extra variables
// with *unique* extensions. For repeated small coordinate pairs materialize
// their joint assignment once. This allows many clauses on the same tuple
// scope to share one relation instead of introducing a variable per clause.
struct Factor {
    Problem &g;
    Budget &budget;
    struct Pair {
        int id = -1;
        std::vector<std::pair<Word, Word>> code;
    };
    std::map<std::pair<int, int>, Pair> pairs;
    int witnesses = 0;
    Factor(Problem &graph, Budget &c) : g(graph), budget(c) {}
    int add(Word domain) {
        require(g.n < max_domains && domain);
        int id = g.n++;
        g.domain[id] = domain;
        for (auto &r : g.row)
            r.resize(g.n);
        g.row.emplace_back(g.n);
        g.adj.emplace_back();
        return id;
    }
    Term join(Term x, Term y) {
        if (x.u > y.u)
            std::swap(x, y);
        Pair &p = pairs[{x.u, y.u}];
        if (p.id < 0) {
            for (Word a = g.domain[x.u]; a;) {
                Word i = bit(take(a));
                for (Word b = g.domain[y.u]; b;)
                    p.code.emplace_back(i, bit(take(b)));
            }
            require(p.code.size() <= 64);
            p.id = add(low(int(p.code.size())));
            int k = 0;
            for (auto [i, j] : p.code) {
                g.exclude(p.id, bit(k), x.u, g.domain[x.u] ^ i);
                g.exclude(p.id, bit(k), y.u, g.domain[y.u] ^ j);
                ++k;
            }
        }
        Word mask = 0;
        int k = 0;
        for (auto [i, j] : p.code) {
            if ((i & x.fail) && (j & y.fail))
                mask |= bit(k);
            ++k;
        }
        return {p.id, mask};
    }
    void compile(Residual &r) {
        budget.charge(unsigned(r.size() * 64));
        // Unary restrictions may have shrunk domains since recording r.
        for (auto &t : r)
            if (!(t.fail &= g.domain[t.u]))
                return;
        std::erase_if(r, [&](auto t) { return t.fail == g.domain[t.u]; });
        if (r.empty()) {
            g.domain[0] = 0;
            return;
        }
        if (r.size() == 1) {
            g.domain[r[0].u] &= ~r[0].fail;
            return;
        }
        while (r.size() > 2) {
            auto smaller = [&](auto a, auto b) {
                int wa = std::popcount(g.domain[a.u]), wb = std::popcount(g.domain[b.u]);
                return wa != wb ? wa < wb : a.u < b.u;
            };
            std::partial_sort(r.begin(), r.begin() + 2, r.end(), smaller);
            if (std::popcount(g.domain[r[0].u]) * std::popcount(g.domain[r[1].u]) > 64)
                break;
            r[0] = join(r[0], r[1]);
            r[1] = r.back();
            r.pop_back();
        }
        if (r.size() == 2) {
            g.exclude(r[0].u, r[0].fail, r[1].u, r[1].fail);
            return;
        }
        // Value j means "term j is the first true term". Earlier terms
        // must fail and term j must succeed. Later terms are unconstrained.
        require(r.size() <= 64);
        int w = add(low(int(r.size())));
        ++witnesses;
        for (int j = 0; j < int(r.size()); ++j) {
            auto [u, f] = r[j];
            g.exclude(w, bit(j), u, f);
            g.exclude(w, g.domain[w] & ~low(j + 1), u, g.domain[u] ^ f);
        }
    }
};

// Recognition proceeds in phases. Each phase only decides how variables
// are grouped into domains; the final projection of ALL original clauses
// makes the count exact whatever grouping was chosen.
class Lifter {
    // Longest clause or implication path tried as a domain scope.
    static constexpr int max_scope = 128;
    // Proposals backed by implications on every literal outrank the rest.
    static constexpr int strong_bonus = max_scope + 1;
    // A word keeps every bit pattern, so it is limited to 2^6 = 64 labels.
    static constexpr int max_word_bits = 6;
    // Beyond this many constraints over three or more domains, decline.
    static constexpr size_t max_wide_constraints = 20000;
    // Further work allowed after a weak match (see run()), in budget units.
    static constexpr uint64_t weak_boolean = 2000000, weak_match = 25000000;

    const int nv;
    const Clauses &cs;
    Budget &budget;
    Probe probe;
    Problem g;
    // Proposed scopes, by priority: scope size, plus strong_bonus if strong.
    std::array<std::vector<const Row *>, 2 * strong_bonus> proposals;
    Clauses paths;
    // Indices of the clauses wider than two that contain each variable.
    std::vector<Row> incidence;
    std::vector<char> used, grouped;
    // Domain of each variable, a domain it is inferred in, and for each
    // variable the labels of its domain in which it is true.
    Row at, suggested;
    std::vector<Word> positive;
    int assigned = 0, inferred = 0, probed = 0, words = 0, singles = 0;
    std::vector<Residual> wide;

    bool linear(int v) const {
        return probe.implications[slot(v)].size() == 1 && probe.implications[slot(-v)].size() == 1;
    }

    // Series of binary implications can encode a threshold variable
    // without any single clause spanning all its bits. Follow maximal
    // paths of variables having one binary occurrence in each polarity,
    // including the endpoints. Each proposed scope contains the actual
    // disjunction (-root OR next), so its all-false pattern is impossible.
    void propose_paths() {
        std::vector<char> seen(nv + 1);
        for (int root = 1; root <= nv; ++root) {
            if (seen[root] || !linear(root))
                continue;
            Row todo{root}, endpoints;
            seen[root] = true;
            for (size_t j = 0; j < todo.size(); ++j) {
                budget.charge();
                int v = todo[j];
                for (int y : {v, -v}) {
                    int w = std::abs(probe.implications[slot(y)][0]);
                    if (!linear(w))
                        endpoints.push_back(w);
                    else if (!seen[w]) {
                        seen[w] = true;
                        todo.push_back(w);
                    }
                }
            }
            if (todo.size() < 4 || todo.size() + endpoints.size() > size_t(max_scope))
                continue;
            todo.insert(todo.end(), endpoints.begin(), endpoints.end());
            std::sort(todo.begin(), todo.end());
            todo.erase(std::unique(todo.begin(), todo.end()), todo.end());
            int next = probe.implications[slot(root)][0];
            if (std::abs(next) == root)
                continue;
            for (int &v : todo) {
                if (v == root)
                    v = -root;
                else if (v == std::abs(next))
                    v = next;
            }
            paths.push_back(std::move(todo));
        }
        for (const auto &path : paths)
            proposals[strong_bonus + path.size()].push_back(&path);
    }

    // Prefer clause scopes with strong implications. Try short arbitrary
    // clauses too when there is evidence of local restrictions.
    void propose_clauses() {
        for (int j = 0; j < int(cs.size()); ++j) {
            const auto &c = cs[j];
            budget.charge(unsigned(c.size()));
            bool linked = true, supported = c.size() >= 5 && c.size() <= 16;
            for (int x : c) {
                int v = std::abs(x);
                used[v] = true;
                if (c.size() > 2)
                    incidence[v].push_back(j);
                linked &= !probe.implications[slot(x)].empty();
                supported &= probe.in_triple[slot(x)];
            }
            const auto implied = [&](int x) {
                return !probe.implications[slot(x)].empty() || !probe.implications[slot(-x)].empty();
            };
            if (c.size() > 2 &&
                (linked || supported || (c.size() <= 12 && std::any_of(c.begin(), c.end(), implied))))
                proposals[c.size() + (linked ? strong_bonus : 0)].push_back(&c);
        }
    }

    // If every bit of a proposal recurs as part of a larger shared scope,
    // combining separate groups would discard the useful factorization.
    void mark_shared_scopes() {
        std::map<Row, Row> shared;
        for (int v = 1; v <= nv; ++v)
            if (incidence[v].size() > 1) {
                budget.charge(unsigned(incidence[v].size()));
                shared[incidence[v]].push_back(v);
            }
        for (auto &[key, vs] : shared)
            if (vs.size() > 1 && vs.size() <= size_t(max_word_bits))
                for (int v : vs)
                    grouped[v] = true;
    }

    // Probe proposals from the highest priority down. A scope becomes a
    // domain whose labels are its assignments that survive propagation.
    void assign_probed_domains() {
        for (int priority = int(proposals.size()) - 1; priority >= 3; --priority)
            for (const Row *c : proposals[priority]) {
                int k = int(c->size());
                if (std::all_of(c->begin(), c->end(), [&](int x) { return grouped[std::abs(x)]; }))
                    continue;
                budget.charge(k);
                if (std::any_of(c->begin(), c->end(), [&](int x) { return at[std::abs(x)] >= 0; }))
                    continue;
                probe.reset();
                probe.enumerate(*c, 0);
                int size = probe.labels;
                // Too many labels, or too few pruned to beat plain bits.
                if (size > max_labels || (k <= max_word_bits && size > (1 << (k - 1))))
                    continue;
                require(g.n < max_domains);
                Word domain = low(size);
                g.domain[g.n] = domain;
                for (int x : *c) {
                    int v = std::abs(x);
                    require(at[v] < 0);
                    at[v] = g.n;
                    positive[v] = probe.truth[v];
                    ++assigned;
                }
                // Other variables can be appended only if every local assignment
                // determines them. A later proposal can instead keep a variable
                // explicit. Projecting the original clauses enforces all dependencies.
                for (int v : probe.touched)
                    if (at[v] < 0 && suggested[v] < 0 && probe.fixed[v] == domain) {
                        suggested[v] = g.n;
                        positive[v] = probe.truth[v];
                    }
                ++g.n;
            }
        probed = g.n;
    }

    // Unused variables are free. Inferred variables join their domain.
    // Remaining variables with the same scope signature tend to encode
    // jointly tested words. Preserve EVERY pattern (including invalid codes
    // until their forbidding clauses are seen). Singletons are ordinary bits.
    void assign_remaining_variables() {
        std::map<Row, Row> signatures;
        for (int v = 1; v <= nv; ++v)
            if (at[v] < 0) {
                budget.charge(unsigned(incidence[v].size() + 1));
                if (!used[v])
                    ++g.free_vars;
                else if (suggested[v] >= 0) {
                    at[v] = suggested[v];
                    ++inferred;
                } else
                    signatures[std::move(incidence[v])].push_back(v);
            }
        for (const auto &[key, group] : signatures) {
            int width = key.empty() ? 1 : max_word_bits;
            for (int i = 0; i < int(group.size()); i += width) {
                int w = std::min(width, int(group.size()) - i);
                require(g.n < max_domains);
                for (int j = 0; j < w; ++j) {
                    int v = group[i + j];
                    at[v] = g.n;
                    for (int k = 0; k < (1 << w); ++k)
                        if (k & (1 << j))
                            positive[v] |= bit(k);
                }
                g.domain[g.n++] = low(1 << w);
                if (w > 1)
                    ++words;
                else
                    ++singles;
            }
        }
        require(probed || words);
    }

    // Each clause forbids the product of the labels that falsify it in each
    // domain it touches. One or two domains give unary or binary tables.
    // Wider constraints are kept for the factoring step.
    void project_clauses() {
        g.init(g.n);
        std::array<Word, max_domains> fail{};
        std::array<int, max_domains> scope{};
        for (const auto &c : cs) {
            int n = 0;
            budget.charge(unsigned(c.size()));
            bool possible = true;
            for (int x : c) {
                int v = std::abs(x), u = at[v];
                if (!fail[u]) {
                    scope[n++] = u;
                    fail[u] = g.domain[u];
                }
                if (!(fail[u] &= (x < 0 ? positive[v] : ~positive[v]))) {
                    possible = false;
                    break;
                }
            }
            if (possible) {
                int u = scope[0];
                if (n == 1)
                    g.domain[u] &= ~fail[u];
                else if (n == 2)
                    g.exclude(u, fail[u], scope[1], fail[scope[1]]);
                else {
                    require(wide.size() < max_wide_constraints);
                    auto &r = wide.emplace_back();
                    for (int i = 0; i < n; ++i)
                        r.push_back({scope[i], fail[scope[i]]});
                }
            }
            for (int i = 0; i < n; ++i)
                fail[scope[i]] = 0;
        }
    }

  public:
    Lifter(unsigned variables, const Clauses &clauses, Budget &b)
        : nv(static_cast<int>(variables)), cs(clauses), budget(b), probe(nv, cs, b), incidence(nv + 1),
          used(nv + 1), grouped(nv + 1), at(nv + 1, -1), suggested(nv + 1, -1), positive(nv + 1) {}

    Problem run(std::string &detail) {
        propose_paths();
        propose_clauses();
        mark_shared_scopes();
        assign_probed_domains();
        assign_remaining_variables();
        project_clauses();
        Factor factor(g, budget);
        for (auto &r : wide)
            factor.compile(r);
        detail = "tables domains=" + std::to_string(g.n) + " probes=" + std::to_string(probed) +
                 " inferred=" + std::to_string(inferred) + " words=" + std::to_string(words) +
                 " singles=" + std::to_string(singles) + " joins=" + std::to_string(factor.pairs.size()) +
                 " first=" + std::to_string(factor.witnesses);
        // A weak match should not consume the whole budget on what is mostly
        // a Boolean formula: cap the further work at weak_boolean when under
        // half of the variables are in probed domains or single bits
        // dominate, else at weak_match.
        if (singles || !wide.empty()) {
            const bool mostly_boolean = assigned * 2 < nv || singles * 4 > probed;
            budget.cap(mostly_boolean ? weak_boolean : weak_match);
        }
        return std::move(g);
    }
};

} // namespace

Problem lift(unsigned variables, const Clauses &cs, Budget &budget, std::string &detail) {
    return Lifter(variables, cs, budget).run(detail);
}

// An adjacent pair of variables can be exchanged after relabeling iff
// their effects on every third variable agree and their mutual relation
// is symmetric in the proposed labeling. We only exploit the case where
// equal labels are also forbidden. Then each orbit of m interchangeable
// variables has exactly m! members and exactly one increasing member.
mpz_class order_orbits(Problem &g, Budget &budget, std::string &detail) {
    if (g.n > 64 || g.n < 3)
        return 1;
    std::array<Word, 64> closed{};
    for (int u = 0; u < g.n; ++u) {
        closed[u] = bit(u);
        for (int v : g.adj[u])
            closed[u] |= bit(v);
    }
    mpz_class multiplier = 1;
    Word done = 0;
    unsigned work = 0;
    int ordered = 0;
    for (int u = 0; u < g.n && work < 2000000; ++u) {
        int width = std::popcount(g.domain[u]);
        if (width < 3 || (done & bit(u)) || g.adj[u].size() < 2)
            continue;
        Row members{u}, base;
        for (Word s = g.domain[u]; s;)
            base.push_back(take(s));
        std::vector<Row> map{base};
        for (int v = u + 1; v < g.n && work < 2000000; ++v) {
            if ((done & bit(v)) || closed[u] != closed[v] || std::popcount(g.domain[v]) != width)
                continue;
            // Group by effects on the first shared neighbor for cheap
            // rejection. Ties are arbitrary. Check the whole permutation.
            int t = g.adj[u][0] == v ? g.adj[u][1] : g.adj[u][0];
            Row a = base, b;
            for (Word s = g.domain[v]; s;)
                b.push_back(take(s));
            auto arrange = [&](Row &labels, int x) {
                std::sort(labels.begin(), labels.end(), [&](int i, int j) {
                    const auto &f = g.row[x][t];
                    return (f[i] & g.domain[t]) < (f[j] & g.domain[t]);
                });
            };
            arrange(a, u);
            arrange(b, v);
            bool valid = true;
            std::array<int, 64> image{};
            for (int i = 0; i < width; ++i) {
                image[a[i]] = b[i];
                if (!(g.row[u][v][a[i]] & bit(b[i]))) {
                    valid = false;
                    break;
                }
                for (int x : g.adj[u])
                    if (x != v && ((g.row[u][x][a[i]] ^ g.row[v][x][b[i]]) & g.domain[x])) {
                        valid = false;
                        break;
                    }
                if (!valid)
                    break;
                for (int j = 0; j < i; ++j)
                    if (bool(g.row[u][v][a[i]] & bit(b[j])) != bool(g.row[u][v][a[j]] & bit(b[i]))) {
                        valid = false;
                        break;
                    }
                if (!valid)
                    break;
            }
            unsigned cost = unsigned(width * (width + g.n));
            work += cost;
            budget.charge(cost);
            if (!valid)
                continue;
            Row perm;
            for (int i : base)
                perm.push_back(image[i]);
            map.push_back(std::move(perm));
            members.push_back(v);
            done |= bit(v);
        }
        // The verified swaps (u,v) generate the whole symmetric group.
        // Add order constraints only after completing the class proof.
        if (members.size() < 2)
            continue;
        ordered += int(members.size());
        for (int j = 0; j < int(members.size()); ++j) {
            // Increasing ranks need room for j smaller labels and the
            // remaining labels above. If there are too few, this is UNSAT.
            Word keep = 0;
            for (int k = j; k <= width - int(members.size()) + j; ++k)
                keep |= bit(map[j][k]);
            g.domain[members[j]] = keep;
        }
        for (size_t j = 1; j < members.size(); ++j) {
            multiplier *= static_cast<unsigned>(j + 1);
            Word earlier = 0;
            for (int k = 0; k < width; ++k) {
                earlier |= bit(map[j][k]);
                g.exclude(members[j - 1], bit(map[j - 1][k]), members[j], earlier);
            }
        }
    }
    if (ordered)
        detail += " ordered=" + std::to_string(ordered);
    return multiplier;
}

} // namespace GanakInt::finite_domain
