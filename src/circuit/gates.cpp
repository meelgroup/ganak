// SPDX-License-Identifier: MIT
// Gate recovery that does not depend on variable numbering, literal
// polarity, or the order of clauses and literals.
//
// A set D of clauses defines a variable v if, for every assignment of the
// other variables of D, exactly one value of v satisfies D. Then D is
// equivalent to v <-> f(inputs) and does not constrain the inputs.
#include "gates.hpp"

#include "disjoint_sets.hpp"

#include <algorithm>
#include <bit>
#include <map>
#include <optional>
#include <queue>
#include <tuple>
#include <unordered_map>

namespace GanakInt::circuit {

bool Gate::is_parity() const {
    if (is_and || inputs.size() < 2)
        return false;
    const bool first = table_bit(table, 0);
    for (uint64_t row = 0; row < (uint64_t(1) << inputs.size()); ++row)
        if (table_bit(table, row) != (first ^ bool(std::popcount(row) & 1)))
            return false;
    return true;
}

uint64_t Gate::evaluate(const std::vector<uint64_t> &values) const {
    if (is_and) {
        uint64_t r = ~uint64_t(0);
        for (int l : literals)
            r &= l > 0 ? values[l] : ~values[-l];
        return negated ? ~r : r;
    }
    if (is_parity()) {
        uint64_t r = table_bit(table, 0) ? ~uint64_t(0) : 0;
        for (int x : inputs)
            r ^= values[x];
        return r;
    }
    uint64_t r = 0;
    for (uint64_t row = 0; row < (uint64_t(1) << inputs.size()); ++row) {
        if (!table_bit(table, row))
            continue;
        uint64_t m = ~uint64_t(0);
        for (size_t j = 0; j < inputs.size(); ++j)
            m &= (row >> j & 1) ? values[inputs[j]] : ~values[inputs[j]];
        r |= m;
    }
    return r;
}

namespace {

uint64_t pair_key(int a, int b) {
    if (a > b)
        std::swap(a, b);
    return (uint64_t(uint32_t(a)) << 32) | uint32_t(b);
}

uint64_t table_tail(size_t k) { return k >= 6 ? ~uint64_t(0) : (uint64_t(1) << (1u << k)) - 1; }

// Column j of a k-input truth table: the rows in which input j is true.
Table column(size_t k, size_t j) {
    Table c(table_words(k), 0);
    for (uint64_t row = 0; row < (uint64_t(1) << k); ++row)
        if (row >> j & 1)
            c[row >> 6] |= uint64_t(1) << (row & 63);
    return c;
}

struct Candidate {
    Gate gate;
    // The clauses define no other of their variables. A parity family,
    // for instance, defines each of its variables.
    bool unique;
};

class Finder {
    const Clauses &clauses;
    Budget &budget;
    std::unordered_map<uint64_t, uint32_t> binary;

public:
    std::vector<std::vector<uint32_t>> occurrences;

    Finder(const Formula &f, Budget &b) : clauses(f.clauses), budget(b), occurrences(f.n + 1) {
        for (uint32_t i = 0; i < clauses.size(); ++i) {
            for (int l : clauses[i])
                occurrences[var_of(l)].push_back(i);
            if (clauses[i].size() == 2)
                binary.emplace(pair_key(clauses[i][0], clauses[i][1]), i);
        }
    }

    std::vector<int> inputs_of(int v, const std::vector<uint32_t> &d) const {
        std::vector<int> in;
        for (uint32_t i : d)
            for (int l : clauses[i])
                if (var_of(l) != v)
                    in.push_back(var_of(l));
        std::sort(in.begin(), in.end());
        in.erase(std::unique(in.begin(), in.end()), in.end());
        return in;
    }

    // Rows of the inputs in which v = false (m0) and v = true (m1)
    // satisfy all clauses of d.
    bool cofactors(int v, const std::vector<uint32_t> &d, const std::vector<int> &in, Table &m0,
                   Table &m1) const {
        const size_t k = in.size();
        if (k > size_t(max_table_inputs))
            return false;
        const size_t words = table_words(k);
        budget.charge(d.size() * words * (k + 1));
        std::vector<Table> columns(k);
        for (size_t j = 0; j < k; ++j)
            columns[j] = column(k, j);
        m0.assign(words, ~uint64_t(0));
        m1.assign(words, ~uint64_t(0));
        m0.back() &= table_tail(k);
        m1.back() &= table_tail(k);
        Table satisfied(words);
        for (uint32_t i : d) {
            std::fill(satisfied.begin(), satisfied.end(), 0);
            bool positive = false, negative = false;
            for (int l : clauses[i]) {
                if (var_of(l) == v) {
                    (l > 0 ? positive : negative) = true;
                    continue;
                }
                const size_t j = std::lower_bound(in.begin(), in.end(), var_of(l)) - in.begin();
                for (size_t w = 0; w < words; ++w)
                    satisfied[w] |= l > 0 ? columns[j][w] : ~columns[j][w];
            }
            for (size_t w = 0; w < words; ++w) {
                if (!negative)
                    m0[w] &= satisfied[w];
                if (!positive)
                    m1[w] &= satisfied[w];
            }
        }
        return true;
    }

    bool mentions_both_signs(int v, const std::vector<uint32_t> &d) const {
        bool positive = false, negative = false;
        for (uint32_t i : d)
            for (int l : clauses[i]) {
                positive |= l == v;
                negative |= l == -v;
            }
        return positive && negative;
    }

    // At most one value of v for every row of the inputs.
    bool at_most_one(int v, const std::vector<uint32_t> &d) const {
        Table m0, m1;
        if (!cofactors(v, d, inputs_of(v, d), m0, m1))
            return false;
        for (size_t w = 0; w < m0.size(); ++w)
            if (m0[w] & m1[w])
                return false;
        return true;
    }

    // Exactly one value of v for every row of the inputs.
    std::optional<Gate> table_gate(int v, const std::vector<uint32_t> &d) const {
        if (!mentions_both_signs(v, d))
            return {};
        auto in = inputs_of(v, d);
        Table m0, m1;
        if (!cofactors(v, d, in, m0, m1))
            return {};
        for (size_t w = 0; w < m0.size(); ++w) {
            const uint64_t all = w + 1 == m0.size() ? table_tail(in.size()) : ~uint64_t(0);
            if ((m0[w] & m1[w]) || (m0[w] | m1[w]) != all)
                return {};
        }
        Gate g;
        g.output = v;
        g.inputs = std::move(in);
        g.table = std::move(m1);
        g.clauses = d;
        std::sort(g.clauses.begin(), g.clauses.end());
        return g;
    }

    // Drops clauses as long as v stays determined. Dropping a clause never
    // removes a satisfying value, so some value always remains.
    std::vector<uint32_t> minimize(int v, std::vector<uint32_t> d) const {
        std::vector<uint32_t> order = d;
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
            return std::make_pair(clauses[a].size(), b) > std::make_pair(clauses[b].size(), a);
        });
        for (uint32_t drop : order) {
            std::vector<uint32_t> rest;
            for (uint32_t i : d)
                if (i != drop)
                    rest.push_back(i);
            if (mentions_both_signs(v, rest) && at_most_one(v, rest))
                d = std::move(rest);
        }
        return d;
    }

    // A clause (o | l1 | ... | lk) with all binaries (-o | -li) is
    // o <-> AND(-l1, ..., -lk). For o = -v, v is the NAND.
    std::optional<Gate> and_gate(int v, uint32_t c) const {
        const auto &clause = clauses[c];
        if (clause.size() < 3)
            return {};
        const int o = *std::find_if(clause.begin(), clause.end(), [&](int l) { return var_of(l) == v; });
        Gate g;
        g.is_and = true;
        g.negated = o < 0;
        g.output = v;
        g.clauses.push_back(c);
        for (int l : clause) {
            if (l == o)
                continue;
            auto it = binary.find(pair_key(-o, -l));
            if (it == binary.end())
                return {};
            g.clauses.push_back(it->second);
            g.literals.push_back(-l);
            g.inputs.push_back(var_of(l));
        }
        std::sort(g.inputs.begin(), g.inputs.end());
        std::sort(g.clauses.begin(), g.clauses.end());
        return g;
    }

    bool defines_another(const Gate &g) const {
        // Each candidate consumes work, so stop at the first successful one.
        for (int u : g.inputs)
            if (table_gate(u, g.clauses))
                return true;
        return false;
    }

    // Candidate definitions of v: AND patterns, and clause groups over the
    // same variables or connected through variables other than v.
    std::vector<Candidate> candidates(int v) const {
        std::vector<Candidate> out;
        auto add = [&](Gate g) {
            for (const auto &c : out)
                if (c.gate.clauses == g.clauses)
                    return;
            const bool unique = g.is_and || !defines_another(g);
            out.push_back({std::move(g), unique});
        };
        for (uint32_t c : occurrences[v]) {
            budget.charge(clauses[c].size());
            if (auto g = and_gate(v, c))
                add(std::move(*g));
        }
        std::vector<uint32_t> small;
        for (uint32_t c : occurrences[v])
            if (clauses[c].size() <= size_t(max_table_inputs) + 1)
                small.push_back(c);
        std::vector<std::vector<uint32_t>> groups;
        std::map<std::vector<int>, std::vector<uint32_t>> by_scope;
        for (uint32_t c : small) {
            std::vector<int> scope;
            for (int l : clauses[c])
                scope.push_back(var_of(l));
            std::sort(scope.begin(), scope.end());
            by_scope[scope].push_back(c);
        }
        for (auto &[scope, group] : by_scope)
            if (group.size() >= 2)
                groups.push_back(group);
        // Clusters connected through variables other than v.
        DisjointSets sets(small.size());
        std::unordered_map<int, uint32_t> first;
        for (uint32_t i = 0; i < small.size(); ++i)
            for (int l : clauses[small[i]])
                if (var_of(l) != v) {
                    auto [it, fresh] = first.emplace(var_of(l), i);
                    if (!fresh)
                        sets.join(i, it->second);
                }
        std::map<uint32_t, std::vector<uint32_t>> clusters;
        for (uint32_t i = 0; i < small.size(); ++i)
            clusters[sets.find(i)].push_back(small[i]);
        for (auto &[root, group] : clusters)
            groups.push_back(group);

        auto try_group = [&](const std::vector<uint32_t> &g) {
            if (!table_gate(v, g))
                return false;
            if (auto t = table_gate(v, minimize(v, g)))
                add(std::move(*t));
            return true;
        };
        for (auto &g : groups) {
            std::sort(g.begin(), g.end());
            const auto in = inputs_of(v, g);
            if (in.size() > size_t(max_table_inputs))
                continue;
            if (try_group(g))
                continue;
            // A cluster can join a definition with an unrelated clause
            // through a shared input. Retry without each single input.
            for (int x : in) {
                std::vector<uint32_t> rest;
                for (uint32_t c : g)
                    if (std::none_of(clauses[c].begin(), clauses[c].end(),
                                     [&](int l) { return var_of(l) == x; }))
                        rest.push_back(c);
                if (!rest.empty())
                    try_group(rest);
            }
        }
        return out;
    }
};

// A hash of each variable's neighbourhood that ignores names and signs.
// It breaks ties between candidates the same way under any renaming.
std::vector<uint64_t> neighbourhood_hash(const Formula &f) {
    auto mix = [](uint64_t x) {
        x ^= x >> 33;
        x *= 0xff51afd7ed558ccdULL;
        x ^= x >> 33;
        x *= 0xc4ceb9fe1a85ec53ULL;
        return x ^ (x >> 33);
    };
    std::vector<uint64_t> h(f.n + 1, 1);
    for (int round = 0; round < 3; ++round) {
        std::vector<uint64_t> next(f.n + 1, 0);
        for (const auto &c : f.clauses) {
            uint64_t sum = mix(c.size());
            for (int l : c)
                sum += mix(h[var_of(l)]);
            for (int l : c)
                next[var_of(l)] += mix(sum - mix(h[var_of(l)]) + 7);
        }
        for (unsigned v = 1; v <= f.n; ++v)
            h[v] = mix(next[v] + h[v]);
    }
    return h;
}

// Chooses definitions among the candidates of every variable. A
// definition of v is accepted once every other clause of v is used up,
// inside accepted gates or as a constraint. A variable with no other use
// only takes a unique definition, so parity families never choose an
// unused input as their output. Where definitions compete for clauses,
// the variable visited first wins: those nearest the constraints first
// (top down) or farthest from them.
class Orientation {
    const Formula &formula;
    const Finder &finder;
    Budget &budget;
    const unsigned n;
    const std::vector<std::vector<Candidate>> &candidates;
    const bool top_down;
    std::vector<bool> consumed;
    // Clauses of unique definitions of v are no uses of v.
    std::vector<std::vector<uint32_t>> alternative, any_definition;
    std::vector<uint32_t> uses, open_uses, distance;
    const std::vector<uint64_t> &hash;
    std::vector<int> chosen;
    std::vector<uint32_t> queue;
    std::vector<bool> queued;
    std::vector<unsigned> deadlock_order; // last is next

    bool is_alternative(unsigned v, uint32_t c) const {
        return std::binary_search(alternative[v].begin(), alternative[v].end(), c);
    }
    bool all_free(const std::vector<uint32_t> &d) const {
        return std::none_of(d.begin(), d.end(), [&](uint32_t c) { return consumed[c]; });
    }
    void consume(uint32_t c) {
        if (consumed[c])
            return;
        consumed[c] = true;
        for (int l : formula.clauses[c])
            if (!is_alternative(var_of(l), c))
                --open_uses[var_of(l)];
    }
    void enqueue(unsigned v) {
        if (!queued[v] && chosen[v] < 0) {
            queued[v] = true;
            queue.push_back(v);
        }
    }
    // The number of other uses of v if the candidate is ready, else -1.
    int64_t ready(unsigned v, const Candidate &c) {
        budget.charge(c.gate.clauses.size());
        if (!all_free(c.gate.clauses))
            return -1;
        uint32_t own = 0;
        for (uint32_t i : c.gate.clauses)
            own += !is_alternative(v, i);
        if (open_uses[v] != own)
            return -1;
        const int64_t other = int64_t(uses[v]) - own;
        return other == 0 && !c.unique ? -1 : other;
    }
    void accept(unsigned v, int index) {
        const auto &chosen_candidate = candidates[v][index];
        chosen[v] = index;
        for (uint32_t c : chosen_candidate.gate.clauses) {
            consume(c);
            for (int l : formula.clauses[c])
                enqueue(var_of(l));
        }
        // Other unique definitions of v assert equalities: constraints.
        for (const auto &other : candidates[v])
            if (other.unique && &other != &chosen_candidate && all_free(other.gate.clauses))
                for (uint32_t c : other.gate.clauses) {
                    consume(c);
                    for (int l : formula.clauses[c])
                        enqueue(var_of(l));
                }
    }
    // A variable whose only open clauses are several symmetric groups
    // that could each define it, such as the joined ends of two parity
    // chains, blocks every group. Then one group becomes its definition.
    // Returns the index of a free candidate of v if v is such a variable.
    int deadlocked(unsigned v) {
        if (chosen[v] >= 0 || candidates[v].empty())
            return -1;
        budget.charge(finder.occurrences[v].size() + 1);
        for (uint32_t c : finder.occurrences[v])
            if (!consumed[c] &&
                !std::binary_search(any_definition[v].begin(), any_definition[v].end(), c))
                return -1;
        for (int i = 0; i < int(candidates[v].size()); ++i)
            if (all_free(candidates[v][i].gate.clauses))
                return i;
        return -1;
    }
    // Deadlocked variables in the order of their neighbourhood hash, which
    // is the same under any renaming. Accepting one definition can settle
    // others, so each is checked again when its turn comes, and the list
    // is only rebuilt once it runs out.
    bool break_deadlock() {
        for (;;) {
            while (!deadlock_order.empty()) {
                const unsigned v = deadlock_order.back();
                deadlock_order.pop_back();
                if (const int i = deadlocked(v); i >= 0) {
                    accept(v, i);
                    return true;
                }
            }
            for (unsigned v = 1; v <= n; ++v)
                if (deadlocked(v) >= 0)
                    deadlock_order.push_back(v);
            if (deadlock_order.empty())
                return false;
            std::sort(deadlock_order.begin(), deadlock_order.end(), [&](unsigned a, unsigned b) {
                return std::make_pair(hash[a], a) > std::make_pair(hash[b], b);
            });
        }
    }
    bool has_free_unique(unsigned u) const {
        return std::any_of(candidates[u].begin(), candidates[u].end(),
                           [&](const Candidate &c) { return c.unique && all_free(c.gate.clauses); });
    }
    void visit(unsigned v) {
        int best = -1;
        int64_t best_uses = -1;
        auto key = [&](int j) {
            const auto &c = candidates[v][j];
            return std::make_tuple(!c.unique, c.gate.inputs.size(), c.gate.clauses.size());
        };
        for (int i = 0; i < int(candidates[v].size()); ++i) {
            const int64_t u = ready(v, candidates[v][i]);
            if (u >= 0 && (best < 0 || key(i) < key(best))) {
                best = i;
                best_uses = u;
            }
        }
        if (best < 0)
            return;
        unsigned output = v;
        if (!candidates[v][best].unique) {
            // A symmetric group: among its ready variables without a
            // definition of their own, the output is the one nearest the
            // constraints, then the one with most other uses.
            const auto group_clauses = candidates[v][best].gate.clauses;
            std::vector<unsigned> group{v};
            for (int x : candidates[v][best].gate.inputs)
                if (chosen[x] < 0)
                    group.push_back(unsigned(x));
            for (unsigned u : group) {
                if (has_free_unique(u))
                    continue;
                for (int j = 0; j < int(candidates[u].size()); ++j) {
                    if (candidates[u][j].gate.clauses != group_clauses)
                        continue;
                    const int64_t r = ready(u, candidates[u][j]);
                    if (r >= 0 && std::make_tuple(distance[u], -r, hash[u]) <
                                      std::make_tuple(distance[output], -best_uses, hash[output])) {
                        output = u;
                        best = j;
                        best_uses = r;
                    }
                }
            }
        }
        accept(output, best);
    }

    void compute_distances(const std::vector<uint32_t> &in_candidates) {
        distance.assign(n + 1, UINT32_MAX);
        std::vector<bool> expanded(formula.clauses.size());
        std::vector<unsigned> bfs;
        auto expand = [&](uint32_t c, uint32_t d) {
            if (expanded[c])
                return;
            expanded[c] = true;
            for (int l : formula.clauses[c])
                if (distance[var_of(l)] == UINT32_MAX) {
                    distance[var_of(l)] = d;
                    bfs.push_back(var_of(l));
                }
        };
        for (uint32_t c = 0; c < formula.clauses.size(); ++c)
            if (!in_candidates[c])
                expand(c, 0);
        for (size_t k = 0; k < bfs.size(); ++k)
            for (uint32_t c : finder.occurrences[bfs[k]])
                expand(c, distance[bfs[k]] + 1);
    }

public:
    Orientation(const Formula &f, const Finder &fi, Budget &b,
                const std::vector<std::vector<Candidate>> &all, const std::vector<uint64_t> &h,
                bool from_constraints)
        : formula(f), finder(fi), budget(b), n(f.n), candidates(all), top_down(from_constraints),
          consumed(f.clauses.size()), alternative(n + 1), any_definition(n + 1), uses(n + 1),
          open_uses(n + 1), hash(h), chosen(n + 1, -1), queued(n + 1) {
        std::vector<uint32_t> in_candidates(f.clauses.size(), 0);
        for (unsigned v = 1; v <= n; ++v) {
            for (const auto &c : candidates[v]) {
                for (uint32_t i : c.gate.clauses)
                    ++in_candidates[i];
                if (c.unique)
                    alternative[v].insert(alternative[v].end(), c.gate.clauses.begin(),
                                          c.gate.clauses.end());
                any_definition[v].insert(any_definition[v].end(), c.gate.clauses.begin(),
                                         c.gate.clauses.end());
            }
            std::sort(alternative[v].begin(), alternative[v].end());
            std::sort(any_definition[v].begin(), any_definition[v].end());
        }
        // Clauses of no candidate are constraints from the start.
        for (uint32_t c = 0; c < f.clauses.size(); ++c)
            consumed[c] = !in_candidates[c];
        for (unsigned v = 1; v <= n; ++v)
            for (uint32_t c : finder.occurrences[v])
                if (!is_alternative(v, c)) {
                    ++uses[v];
                    open_uses[v] += !consumed[c];
                }
        compute_distances(in_candidates);
    }

    std::vector<Gate> run() {
        for (unsigned v = 1; v <= n; ++v) {
            queue.push_back(v);
            queued[v] = true;
        }
        std::sort(queue.begin(), queue.end(), [&](unsigned a, unsigned b) {
            return std::make_tuple(distance[a], hash[a], a) < std::make_tuple(distance[b], hash[b], b);
        });
        if (!top_down)
            std::reverse(queue.begin(), queue.end());
        for (size_t q = 0;;) {
            if (q == queue.size()) {
                if (!break_deadlock())
                    break;
                continue;
            }
            const unsigned v = queue[q++];
            queued[v] = false;
            if (chosen[v] < 0)
                visit(v);
        }
        // Open uses can block even an unambiguous definition. Once
        // orientation settles, complete the circuit with the remaining
        // disjoint AND/NAND gates. As usual acyclic_order drops feedback.
        for (unsigned v = 1; v <= n; ++v) {
            if (chosen[v] >= 0)
                continue;
            for (int i = 0; i < int(candidates[v].size()); ++i) {
                const auto &g = candidates[v][i].gate;
                if (g.is_and && all_free(g.clauses)) {
                    accept(v, i);
                    break;
                }
            }
        }
        std::vector<Gate> gates;
        for (unsigned v = 1; v <= n; ++v)
            if (chosen[v] >= 0)
                gates.push_back(candidates[v][chosen[v]].gate);
        return gates;
    }
};

// Orders the gates inputs first. Gates on a cycle are dropped: their
// clauses become constraints and their outputs leaves.
std::vector<Gate> acyclic_order(std::vector<Gate> gates, unsigned n) {
    for (;;) {
        std::vector<int> index(n + 1, -1);
        for (int i = 0; i < int(gates.size()); ++i)
            index[gates[i].output] = i;
        std::vector<int> state(gates.size(), 0), order, cyclic;
        for (int s = 0; s < int(gates.size()); ++s) {
            if (state[s])
                continue;
            std::vector<std::pair<int, size_t>> stack{{s, 0}};
            state[s] = 1;
            while (!stack.empty()) {
                auto &[g, k] = stack.back();
                if (k < gates[g].inputs.size()) {
                    const int h = index[gates[g].inputs[k++]];
                    if (h < 0 || state[h] == 2)
                        continue;
                    if (state[h] == 1) {
                        cyclic.push_back(h);
                        continue;
                    }
                    state[h] = 1;
                    stack.emplace_back(h, 0);
                } else {
                    state[g] = 2;
                    order.push_back(g);
                    stack.pop_back();
                }
            }
        }
        if (cyclic.empty()) {
            std::vector<Gate> sorted;
            for (int g : order)
                sorted.push_back(std::move(gates[g]));
            return sorted;
        }
        std::sort(cyclic.begin(), cyclic.end());
        std::vector<Gate> kept;
        for (int i = 0; i < int(gates.size()); ++i)
            if (!std::binary_search(cyclic.begin(), cyclic.end(), i))
                kept.push_back(std::move(gates[i]));
        gates = std::move(kept);
    }
}

Table parity_table(size_t k, bool constant) {
    Table t(table_words(k), 0);
    for (uint64_t row = 0; row < (uint64_t(1) << k); ++row)
        if (constant ^ bool(std::popcount(row) & 1))
            t[row >> 6] |= uint64_t(1) << (row & 63);
    return t;
}

// Gates in the cones of the constraint variables, with each gate counted
// once per constraint variable. Every step is charged to the budget and
// counted, so that callers can stop after a fixed amount of work.
class ConeSize {
    const Circuit &c;
    Budget &budget;
    std::vector<int> roots, stack;
    std::vector<uint32_t> stamp;
    uint32_t round = 0;

public:
    uint64_t steps = 0;

    ConeSize(const Circuit &circuit, Budget &b)
        : c(circuit), budget(b), stamp(circuit.formula->n + 1, 0) {
        std::vector<bool> seen(c.formula->n + 1);
        for (uint32_t i : c.constraints)
            for (int l : c.formula->clauses[i])
                if (!seen[var_of(l)]) {
                    seen[var_of(l)] = true;
                    roots.push_back(var_of(l));
                }
    }
    uint64_t total() {
        uint64_t sum = 0;
        for (int r : roots) {
            ++round;
            stack.assign(1, r);
            while (!stack.empty()) {
                const int v = stack.back();
                stack.pop_back();
                budget.charge();
                ++steps;
                if (stamp[v] == round || c.gate_of[v] < 0)
                    continue;
                stamp[v] = round;
                ++sum;
                for (int x : c.gates[c.gate_of[v]].inputs)
                    stack.push_back(x);
            }
        }
        return sum;
    }
    // Whether `target` is in the cone of v.
    bool reaches(int v, int target) {
        ++round;
        stack.assign(1, v);
        while (!stack.empty()) {
            const int u = stack.back();
            stack.pop_back();
            budget.charge();
            ++steps;
            if (u == target)
                return true;
            if (stamp[u] == round || c.gate_of[u] < 0)
                continue;
            stamp[u] = round;
            for (int x : c.gates[c.gate_of[u]].inputs)
                stack.push_back(x);
        }
        return false;
    }
};

void index_gates(Circuit &c) {
    c.gate_of.assign(c.formula->n + 1, -1);
    for (int i = 0; i < int(c.gates.size()); ++i)
        c.gate_of[c.gates[i].output] = i;
    c.leaves.clear();
    for (unsigned v = 1; v <= c.formula->n; ++v)
        if (c.gate_of[v] < 0)
            c.leaves.push_back(int(v));
}

} // namespace

Circuit recover_gates(const Formula &formula, Budget &budget) {
    Finder finder(formula, budget);
    std::vector<std::vector<Candidate>> candidates(formula.n + 1);
    for (unsigned v = 1; v <= formula.n; ++v)
        candidates[v] = finder.candidates(int(v));
    const auto hash = neighbourhood_hash(formula);
    // Orient both ways and keep the circuit with fewer constraints, then
    // fewer leaves.
    std::optional<Circuit> best;
    for (bool top_down : {true, false}) {
        Circuit c;
        c.formula = &formula;
        c.hash = hash;
        c.gates = acyclic_order(Orientation(formula, finder, budget, candidates, hash, top_down).run(),
                                formula.n);
        index_gates(c);
        std::vector<bool> in_gate(formula.clauses.size());
        for (const auto &g : c.gates)
            for (uint32_t clause : g.clauses)
                in_gate[clause] = true;
        for (uint32_t i = 0; i < formula.clauses.size(); ++i)
            if (!in_gate[i])
                c.constraints.push_back(i);
        if (!best || std::make_pair(c.constraints.size(), c.leaves.size()) <
                         std::make_pair(best->constraints.size(), best->leaves.size()))
            best = std::move(c);
    }
    return std::move(*best);
}

void reorient_parities(Circuit &c, Budget &budget) {
    std::vector<size_t> parities;
    for (size_t i = 0; i < c.gates.size(); ++i)
        if (c.gates[i].is_parity())
            parities.push_back(i);
    if (parities.empty())
        return;
    // Any orientation is exact, so the search can stop at any point. It
    // stops once it has gone long without an improvement: past a base
    // amount of work plus four times the work up to the last improvement.
    // Inputs where exchanges keep helping (the cones of MC2023 161 shrink
    // from 50000 gates to 63 over 1600 exchanges) run to the end, while
    // those with huge cones and nothing to gain stop early.
    constexpr uint64_t base_steps = 20000000;
    ConeSize cones(c, budget);
    uint64_t best = cones.total(), last_improvement = cones.steps;
    auto patient = [&] { return cones.steps < base_steps + 4 * last_improvement; };
    bool improved = true;
    for (int round = 0; improved && round < 4; ++round) {
        improved = false;
        for (size_t gi : parities)
            for (size_t j = 0; j < c.gates[gi].inputs.size() && patient(); ++j) {
                Gate &g = c.gates[gi];
                const int output = g.output, leaf = g.inputs[j];
                if (c.gate_of[leaf] >= 0)
                    continue;
                bool cycle = false;
                for (int x : g.inputs)
                    if (x != leaf && cones.reaches(x, leaf)) {
                        cycle = true;
                        break;
                    }
                if (cycle)
                    continue;
                const Gate old = g;
                g.output = leaf;
                g.inputs[j] = output;
                std::sort(g.inputs.begin(), g.inputs.end());
                g.table = parity_table(g.inputs.size(), table_bit(old.table, 0));
                c.gate_of[leaf] = int(gi);
                c.gate_of[output] = -1;
                if (const uint64_t now = cones.total(); now < best) {
                    best = now;
                    last_improvement = cones.steps;
                    improved = true;
                } else {
                    g = old;
                    c.gate_of[output] = int(gi);
                    c.gate_of[leaf] = -1;
                }
            }
    }
    // The exchanges kept the gates acyclic, so sorting drops none.
    c.gates = acyclic_order(std::move(c.gates), c.formula->n);
    index_gates(c);
}

// Some inputs pin the root of a circuit. Propagating the pin first may
// erase the clauses that distinguish a gate output from an input. Find
// definitions on the original clauses, but test the restrictions left by
// the pins using the smaller original clauses, keeping their shared guards.
std::optional<Circuit> recover_conditioned(const Formula &f, Formula &residual, Budget &budget) {
    if (!f.n || f.n > 20000 || f.clauses.size() > 100000)
        return {};
    std::vector<uint32_t> seen(f.n + 1);
    std::vector<int> queue;
    std::vector<int> left;
    for (uint32_t i = 0; i < f.clauses.size(); ++i) {
        const auto &cl = f.clauses[i];
        if (cl.empty() || cl.size() > 16)
            return {};
        for (int l : cl) {
            if (!l || l < -int(f.n) || l > int(f.n) || seen[var_of(l)] == i + 1)
                return {};
            seen[var_of(l)] = i + 1;
        }
        if (cl.size() == 1)
            queue.push_back(cl.front());
        left.push_back(int(cl.size()));
        budget.charge(cl.size());
    }
    if (queue.empty())
        return {};
    Finder finder(f, budget);
    std::vector<int> fixed(f.n + 1);
    for (size_t j = 0; j < queue.size(); ++j) {
        const int l = queue[j], v = var_of(l);
        if (fixed[v]) {
            if (fixed[v] != l)
                return {};
            continue;
        }
        fixed[v] = l;
        for (uint32_t i : finder.occurrences[v]) {
            const auto &cl = f.clauses[i];
            budget.charge(cl.size());
            if (left[i] < 0)
                continue;
            if (std::find(cl.begin(), cl.end(), l) != cl.end()) {
                left[i] = -1;
                continue;
            }
            if (!--left[i])
                return {};
            if (left[i] == 1)
                for (int x : cl)
                    if (!fixed[var_of(x)])
                        queue.push_back(x);
        }
    }

    // Peel a gate only if its entire remaining non-unit neighbourhood
    // defines the output on every row. At removal it cannot be an input
    // to any gate still to be found. Reversing this order is acyclic.
    Circuit c;
    residual = {f.n, {}};
    c.formula = &residual;
    c.hash = neighbourhood_hash(f);
    std::vector<bool> live(f.clauses.size()), omit(f.clauses.size());
    std::vector<unsigned> degree(f.n + 1), uses(f.n + 1), tried(f.n + 1);
    std::vector<unsigned> depth(f.n + 1, f.n);
    for (uint32_t i = 0; i < f.clauses.size(); ++i) {
        const auto &cl = f.clauses[i];
        if (cl.size() == 1) {
            depth[var_of(cl.front())] = 0;
            continue;
        }
        live[i] = true;
        for (int x : cl)
            ++degree[var_of(x)];
    }
    // Prefer outputs with little fanout, retaining shared operands as
    // leaves when an XOR can be oriented in either direction.
    using Rank = std::tuple<unsigned, int, unsigned, uint64_t, int>;
    std::priority_queue<Rank, std::vector<Rank>, std::greater<Rank>> candidates;
    auto schedule = [&](int v) {
        if (degree[v] >= 2 && degree[v] <= 64)
            candidates.emplace(uses[v], -int(depth[v]), degree[v], c.hash[v], v);
    };
    for (unsigned v = 1; v <= f.n; ++v)
        schedule(int(v));
    while (!candidates.empty()) {
        const int v = std::get<4>(candidates.top());
        const unsigned n = std::get<2>(candidates.top());
        candidates.pop();
        budget.charge();
        if (n != degree[v] || n == tried[v])
            continue;
        tried[v] = n;
        std::vector<uint32_t> ids;
        for (uint32_t i : finder.occurrences[v])
            if (live[i])
                ids.push_back(i);
        budget.charge(finder.occurrences[v].size());
        auto def = finder.table_gate(v, ids);
        if (!def || def->inputs.empty())
            continue;
        for (uint32_t i : ids) {
            live[i] = false;
            omit[i] = !fixed[v];
            for (int l : f.clauses[i])
                --degree[var_of(l)];
        }
        Gate gate;
        gate.output = v;
        for (int x : def->inputs) {
            // Only count fanout leading to a unit. Unused auxiliary
            // outputs otherwise bias the orientation of parity gates.
            if (depth[v] != f.n)
                ++uses[x];
            depth[x] = std::min(depth[x], depth[v] + 1);
            schedule(x);
            if (!fixed[x])
                gate.inputs.push_back(x);
        }
        // An output fixed by propagation is no longer a definition. All
        // its restricted clauses must still be satisfied. An unfixed
        // output is instead determined by its restricted truth table.
        if (fixed[v])
            continue;
        if (gate.inputs.empty())
            return {};
        gate.table.resize(table_words(gate.inputs.size()));
        const unsigned rows = 1u << gate.inputs.size();
        budget.charge(rows * def->inputs.size());
        for (unsigned r = 0; r < rows; ++r) {
            unsigned original = 0, j = 0;
            for (unsigned k = 0; k < def->inputs.size(); ++k) {
                const int pin = fixed[def->inputs[k]];
                original |= (pin ? unsigned(pin > 0) : ((r >> j++) & 1)) << k;
            }
            if (table_bit(def->table, original))
                gate.table[r / 64] |= uint64_t(1) << (r % 64);
        }
        c.gates.push_back(std::move(gate));
    }
    std::reverse(c.gates.begin(), c.gates.end());
    index_gates(c);
    std::erase_if(c.leaves, [&](int v) { return fixed[v] != 0; });
    for (uint32_t i = 0; i < f.clauses.size(); ++i) {
        if (omit[i] || left[i] < 0)
            continue;
        c.constraints.push_back(uint32_t(residual.clauses.size()));
        auto &cl = residual.clauses.emplace_back();
        for (int l : f.clauses[i])
            if (!fixed[var_of(l)])
                cl.push_back(l);
        if (cl.empty())
            return {};
    }
    return c;
}

} // namespace GanakInt::circuit
