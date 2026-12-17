// SPDX-License-Identifier: MIT
#include "simplify.hpp"

#include "disjoint_sets.hpp"

#include <algorithm>
#include <unordered_set>

namespace GanakInt::circuit {
namespace {

// Equalities between literals as a forest: each variable points to a
// signed literal it equals, and a root can have a fixed value.
class Literals {
    std::vector<int> parent;
    std::vector<int8_t> fixed; // of a root: 1 true, -1 false, 0 open

public:
    explicit Literals(unsigned n) : parent(n + 1), fixed(n + 1, 0) {
        std::iota(parent.begin(), parent.end(), 0);
    }

    bool is_root(unsigned v) const { return parent[v] == int(v); }
    bool is_fixed_root(unsigned v) const { return is_root(v) && fixed[v] != 0; }

    // The root literal equal to `literal`, compressing the path to it.
    int find(int literal) {
        int root = var_of(literal), sign = 1;
        while (parent[root] != root) {
            if (parent[root] < 0)
                sign = -sign;
            root = var_of(parent[root]);
        }
        for (int v = var_of(literal), s = sign; parent[v] != v;) {
            const int next = parent[v];
            parent[v] = s * root;
            if (next < 0)
                s = -s;
            v = var_of(next);
        }
        return literal < 0 ? -sign * root : sign * root;
    }
    // 1 if the literal is true, -1 if false, 0 if open.
    int value(int literal) {
        const int root = find(literal), x = fixed[var_of(root)];
        return root < 0 ? -x : x;
    }
    // False on a contradiction.
    bool assign(int literal) {
        const int root = find(literal), want = root < 0 ? -1 : 1;
        int8_t &x = fixed[var_of(root)];
        if (x == -want)
            return false;
        x = int8_t(want);
        return true;
    }
    // Makes a and b equal. False on a contradiction.
    bool merge(int a, int b) {
        a = find(a);
        b = find(b);
        if (a == b)
            return true;
        if (a == -b)
            return false;
        const int v = var_of(a);
        parent[v] = a < 0 ? -b : b;
        const int8_t old = fixed[v];
        fixed[v] = 0;
        return old == 0 || assign(old * v);
    }
};

struct Unsatisfiable {};

uint64_t pair_key(int a, int b) {
    if (a > b)
        std::swap(a, b);
    return (uint64_t(uint32_t(a)) << 32) | uint32_t(b);
}

class Simplifier {
    unsigned n;
    Literals literals;
    Budget &budget;
    bool changed = false;

    void assign(int literal) {
        if (literals.value(literal) > 0)
            return;
        if (!literals.assign(literal))
            throw Unsatisfiable{};
        changed = true;
    }
    void merge(int a, int b) {
        if (literals.find(a) == literals.find(b))
            return;
        if (!literals.merge(a, b))
            throw Unsatisfiable{};
        changed = true;
    }

    // Rewrites each clause over root literals and drops satisfied clauses,
    // false literals, repeated literals and tautologies. Units are assigned.
    Clauses rewrite(const Clauses &clauses) {
        Clauses out;
        out.reserve(clauses.size());
        for (const auto &clause : clauses) {
            budget.charge(clause.size() + 1);
            Clause c;
            bool satisfied = false;
            for (int literal : clause) {
                const int root = literals.find(literal), value = literals.value(root);
                satisfied |= value > 0;
                if (value == 0)
                    c.push_back(root);
            }
            if (satisfied)
                continue;
            std::sort(c.begin(), c.end(), [](int a, int b) {
                return var_of(a) != var_of(b) ? var_of(a) < var_of(b) : a < b;
            });
            c.erase(std::unique(c.begin(), c.end()), c.end());
            if (std::adjacent_find(c.begin(), c.end(), [](int a, int b) { return a == -b; }) !=
                c.end())
                continue;
            if (c.empty())
                throw Unsatisfiable{};
            if (c.size() == 1)
                assign(c[0]);
            else
                out.push_back(std::move(c));
        }
        return out;
    }

    // Unit propagation to a fixpoint, visiting only clauses of newly
    // assigned variables.
    void propagate(const Clauses &clauses) {
        std::vector<std::vector<unsigned>> occurrences(n + 1);
        for (unsigned i = 0; i < clauses.size(); ++i)
            for (int literal : clauses[i])
                occurrences[var_of(literal)].push_back(i);
        std::vector<int> queue;
        for (unsigned v = 1; v <= n; ++v)
            if (literals.is_fixed_root(v) && !occurrences[v].empty())
                queue.push_back(int(v));
        for (size_t q = 0; q < queue.size(); ++q)
            for (unsigned i : occurrences[queue[q]]) {
                budget.charge(clauses[i].size());
                int open = 0, last = 0;
                bool satisfied = false;
                for (int literal : clauses[i]) {
                    const int value = literals.value(literal);
                    satisfied |= value > 0;
                    if (value == 0) {
                        ++open;
                        last = literal;
                    }
                }
                if (satisfied || open > 1)
                    continue;
                if (open == 0)
                    throw Unsatisfiable{};
                assign(last);
                queue.push_back(var_of(literals.find(last)));
            }
    }

    // (a | b) and (-a | b) imply b.
    void failed_pairs(const Clauses &clauses) {
        std::unordered_set<uint64_t> binaries;
        for (const auto &c : clauses)
            if (c.size() == 2)
                binaries.insert(pair_key(c[0], c[1]));
        for (const auto &c : clauses)
            if (c.size() == 2) {
                budget.charge(2);
                for (int k = 0; k < 2; ++k)
                    if (binaries.count(pair_key(-c[k], c[1 - k])))
                        assign(c[1 - k]);
            }
    }

    // Literals on a cycle of binary implications are equal. A literal and
    // its complement on one cycle are a contradiction. The strongly
    // connected components come from two iterative depth-first searches
    // (Kosaraju), the second on the reversed graph.
    void merge_cycles(const Clauses &clauses) {
        auto node = [](int literal) { return 2 * unsigned(var_of(literal) - 1) + (literal < 0); };
        auto literal = [](unsigned x) { return x & 1 ? -int(x / 2 + 1) : int(x / 2 + 1); };
        std::vector<std::vector<unsigned>> forward(2 * n), backward(2 * n);
        for (const auto &c : clauses)
            if (c.size() == 2) // -a -> b and -b -> a
                for (int k = 0; k < 2; ++k) {
                    forward[node(-c[k])].push_back(node(c[1 - k]));
                    backward[node(c[1 - k])].push_back(node(-c[k]));
                }
        std::vector<unsigned> finished, stack, next(2 * n, 0);
        std::vector<bool> seen(2 * n);
        for (unsigned start = 0; start < 2 * n; ++start) {
            if (seen[start] || forward[start].empty())
                continue;
            seen[start] = true;
            stack.push_back(start);
            while (!stack.empty()) {
                const unsigned x = stack.back();
                budget.charge();
                if (next[x] == forward[x].size()) {
                    finished.push_back(x);
                    stack.pop_back();
                } else if (const unsigned y = forward[x][next[x]++]; !seen[y]) {
                    seen[y] = true;
                    stack.push_back(y);
                }
            }
        }
        std::vector<bool> assigned(2 * n);
        for (auto it = finished.rbegin(); it != finished.rend(); ++it) {
            if (assigned[*it])
                continue;
            assigned[*it] = true;
            stack.assign(1, *it);
            while (!stack.empty()) {
                const unsigned x = stack.back();
                stack.pop_back();
                budget.charge();
                merge(literal(*it), literal(x));
                for (unsigned y : backward[x])
                    if (!assigned[y]) {
                        assigned[y] = true;
                        stack.push_back(y);
                    }
            }
        }
    }

    // A variable whose clauses together define it, so that for every
    // assignment of their other variables exactly one value of it
    // satisfies them, goes away with those clauses: each model of the
    // other clauses extends to exactly one model. Removing them can leave
    // more such variables, such as the inputs of an unused gate. Returns
    // the number of variables removed.
    unsigned remove_definitions(Clauses &clauses, const Projection &protected_roots) {
        constexpr size_t max_inputs = 10, max_clauses = 64;
        std::vector<std::vector<uint32_t>> occurrences(n + 1);
        for (uint32_t i = 0; i < clauses.size(); ++i)
            for (int literal : clauses[i])
                occurrences[var_of(literal)].push_back(i);
        std::vector<bool> removed(clauses.size());
        std::vector<uint32_t> live(n + 1);
        std::vector<unsigned> work;
        for (unsigned v = 1; v <= n; ++v) {
            live[v] = uint32_t(occurrences[v].size());
            if (live[v] && live[v] <= max_clauses)
                work.push_back(v);
        }
        unsigned count = 0;
        while (!work.empty()) {
            const unsigned v = work.back();
            work.pop_back();
            budget.charge();
            if (!live[v] || live[v] > max_clauses || (!protected_roots.empty() && protected_roots[v]))
                continue;
            std::vector<uint32_t> d;
            std::vector<int> inputs;
            for (uint32_t i : occurrences[v]) {
                budget.charge();
                if (!removed[i]) {
                    // Rewritten clauses contain distinct variables. A single
                    // wide clause already rules out a small truth table.
                    if (clauses[i].size() > max_inputs + 1)
                        break;
                    d.push_back(i);
                    for (int literal : clauses[i])
                        if (var_of(literal) != int(v))
                            inputs.push_back(var_of(literal));
                }
            }
            if (d.size() != live[v])
                continue;
            std::sort(inputs.begin(), inputs.end());
            inputs.erase(std::unique(inputs.begin(), inputs.end()), inputs.end());
            if (inputs.size() > max_inputs || !defines(int(v), d, inputs, clauses))
                continue;
            ++count;
            for (uint32_t i : d) {
                removed[i] = true;
                for (int literal : clauses[i])
                    if (--live[var_of(literal)] && var_of(literal) != int(v))
                        work.push_back(unsigned(var_of(literal)));
            }
        }
        Clauses kept;
        for (uint32_t i = 0; i < clauses.size(); ++i)
            if (!removed[i])
                kept.push_back(std::move(clauses[i]));
        clauses = std::move(kept);
        return count;
    }
    // Whether exactly one value of v satisfies the clauses d for each
    // assignment of the inputs (input j is bit j of a row). A clause fails
    // on the rows that falsify its other literals, for the value of v that
    // falsifies its literal of v.
    bool defines(int v, const std::vector<uint32_t> &d, const std::vector<int> &inputs,
                 const Clauses &clauses) {
        struct Pattern {
            uint32_t mask = 0, falsified = 0;
            bool positive = false; // fails for v false
        };
        std::vector<Pattern> patterns;
        bool both[2] = {false, false};
        for (uint32_t i : d) {
            Pattern p;
            for (int literal : clauses[i]) {
                if (var_of(literal) == v) {
                    p.positive = literal > 0;
                    continue;
                }
                const auto j = uint32_t(std::lower_bound(inputs.begin(), inputs.end(), var_of(literal)) -
                                        inputs.begin());
                p.mask |= 1u << j;
                p.falsified |= uint32_t(literal < 0) << j;
            }
            both[p.positive] = true;
            patterns.push_back(p);
        }
        if (!both[0] || !both[1])
            return false;
        const uint32_t rows = 1u << inputs.size();
        budget.charge(uint64_t(rows) * patterns.size());
        for (uint32_t row = 0; row < rows; ++row) {
            bool fails[2] = {false, false};
            for (const auto &p : patterns)
                if ((row & p.mask) == p.falsified)
                    fails[p.positive] = true;
            if (fails[0] == fails[1])
                return false;
        }
        return true;
    }

public:
    Simplifier(unsigned variables, Budget &b) : n(variables), literals(variables), budget(b) {}

    Simplified run(Clauses clauses, Projection *visible) {
        Simplified result;
        // Each round can expose new binary clauses, but long chains of
        // rounds are rare. After the last one only propagation continues.
        constexpr int binary_rounds = 32;
        try {
            for (int round = 0;; ++round) {
                changed = false;
                clauses = rewrite(clauses);
                propagate(clauses);
                if (round < binary_rounds) {
                    failed_pairs(clauses);
                    merge_cycles(clauses);
                }
                if (!changed)
                    break;
            }
        } catch (const Unsatisfiable &) {
            result.unsatisfiable = true;
            return result;
        }
        // An observable gate output cannot be forgotten: some of its
        // inputs may be hidden. Protect its whole equivalence class.
        Projection roots;
        if (visible) {
            roots.resize(n + 1);
            for (unsigned v = 1; v <= n; ++v)
                if ((*visible)[v])
                    roots[var_of(literals.find(int(v)))] = 1;
        }
        const unsigned removed = remove_definitions(clauses, roots);
        std::sort(clauses.begin(), clauses.end());
        clauses.erase(std::unique(clauses.begin(), clauses.end()), clauses.end());
        // Renumber the occurring variables densely.
        std::vector<int> index(n + 1, 0);
        unsigned occurring = 0;
        for (auto &clause : clauses)
            for (int &literal : clause) {
                int &id = index[var_of(literal)];
                if (!id)
                    id = int(++occurring);
                literal = literal < 0 ? -id : id;
            }
        if (visible) {
            visible->assign(occurring + 1, 0);
            for (unsigned v = 1; v <= n; ++v) {
                if (!roots[v] || literals.is_fixed_root(v))
                    continue;
                if (index[v])
                    (*visible)[index[v]] = 1;
                else
                    ++result.free;
            }
            result.formula = {occurring, std::move(clauses)};
            return result;
        }
        unsigned open_roots = 0;
        for (unsigned v = 1; v <= n; ++v)
            open_roots += literals.is_root(v) && !literals.is_fixed_root(v);
        result.formula = {occurring, std::move(clauses)};
        result.free = open_roots - occurring - removed;
        return result;
    }
};

} // namespace

Simplified simplify(const Formula &input, Budget &budget, Projection *visible) {
    return Simplifier(input.n, budget).run(input.clauses, visible);
}

std::vector<Formula> components(const Formula &formula, unsigned &unused) {
    DisjointSets sets(formula.n + 1);
    std::vector<bool> occurs(formula.n + 1);
    for (const auto &clause : formula.clauses)
        for (int literal : clause) {
            sets.join(var_of(literal), var_of(clause.front()));
            occurs[var_of(literal)] = true;
        }
    std::vector<int> part(formula.n + 1, -1), index(formula.n + 1);
    std::vector<Formula> parts;
    unused = 0;
    for (unsigned v = 1; v <= formula.n; ++v) {
        if (!occurs[v]) {
            ++unused;
            continue;
        }
        int &p = part[sets.find(v)];
        if (p < 0) {
            p = int(parts.size());
            parts.emplace_back();
        }
        index[v] = int(++parts[p].n);
    }
    for (const auto &clause : formula.clauses) {
        auto &c = parts[part[sets.find(var_of(clause.front()))]].clauses.emplace_back(clause);
        for (int &literal : c)
            literal = literal < 0 ? -index[-literal] : index[literal];
    }
    std::stable_sort(parts.begin(), parts.end(),
                     [](const Formula &a, const Formula &b) { return a.n > b.n; });
    return parts;
}

} // namespace GanakInt::circuit
