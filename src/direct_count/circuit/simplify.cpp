// SPDX-License-Identifier: MIT
#include "simplify.hpp"

#include "binary_clauses.hpp"
#include "disjoint_sets.hpp"
#include "truth_table.hpp"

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
    unsigned remove_definitions(Clauses &clauses, const Projection &protected_roots,
                                std::vector<bool> *removed_variables = nullptr) {
        constexpr size_t max_clauses = 64;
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
            for (uint32_t i : occurrences[v]) {
                budget.charge();
                if (!removed[i]) {
                    // Rewritten clauses contain distinct variables. A single
                    // wide clause already rules out a small truth table.
                    if (clauses[i].size() > max_table_inputs + 1)
                        break;
                    d.push_back(i);
                }
            }
            if (d.size() != live[v])
                continue;
            if (!table_definition(clauses, int(v), d, budget))
                continue;
            ++count;
            if (removed_variables)
                (*removed_variables)[v] = true;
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

public:
    Simplifier(unsigned variables, Budget &b) : n(variables), literals(variables), budget(b) {}

    Simplified run(Clauses clauses, Projection *visible, const Weights *weights) {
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
        // The weights of a class of equal literals, at its root.
        Weights merged;
        std::vector<bool> removed_variables;
        if (weights) {
            uint64_t limbs = 1;
            for (unsigned v = 1; v <= n; ++v) {
                if (!weights->weighted[v]) continue;
                const uint64_t size = 1 + mpz_size(weights->pos[v].get_mpz_t()) + mpz_size(weights->neg[v].get_mpz_t());
                limbs += size;
                budget.charge(limbs * size);
            }
            merged = *weights;
            budget.charge(n);
            for (unsigned v = 1; v <= n; ++v) {
                if (!weights->weighted[v] || literals.is_root(v))
                    continue;
                const int root = literals.find(int(v));
                const unsigned r = unsigned(var_of(root));
                merged.set(r, merged.pos[r] * (root > 0 ? weights->pos[v] : weights->neg[v]),
                           merged.neg[r] * (root > 0 ? weights->neg[v] : weights->pos[v]));
                // A class of plain weight products still has to keep its variable.
                merged.weighted[r] = 1;
            }
            roots.assign(n + 1, 0);
            for (unsigned v = 1; v <= n; ++v) {
                if (!literals.is_root(v) || !merged.weighted[v])
                    continue;
                if (const int value = literals.value(int(v)))
                    result.factor *= value > 0 ? merged.pos[v] : merged.neg[v];
                else
                    roots[v] = 1;
            }
            removed_variables.assign(n + 1, false);
        }
        const unsigned removed = remove_definitions(clauses, roots, weights ? &removed_variables : nullptr);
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
        if (weights) {
            result.weights = Weights(occurring);
            for (unsigned v = 1; v <= n; ++v) {
                if (!roots[v])
                    continue;
                if (index[v])
                    result.weights.set(unsigned(index[v]), merged.pos[v], merged.neg[v]);
                else {
                    // Protected, so it is free and not a removed definition.
                    result.factor *= merged.pos[v] + merged.neg[v];
                    --result.free;
                }
            }
        }
        return result;
    }
};

} // namespace

Simplified simplify(const Formula &input, Budget &budget, Projection *visible, const Weights *weights) {
    return Simplifier(input.n, budget).run(input.clauses, visible, visible ? nullptr : weights);
}

std::optional<Formula> coalesce_aliases(unsigned n, const Clauses &rows, Budget &budget) {
    if (!within_limits(n, rows)) return {};
    // Both endpoints must occur with both signs in binary clauses.
    // Ordinary exclusion lists usually need no hash table at all.
    budget.charge(n + rows.size());
    std::vector<uint8_t> signs(n + 1);
    for (const auto &row : rows) {
        if (row.size() != 2) continue;
        for (int l : row) {
            if (!l || l < -int(n) || l > int(n)) return {};
            signs[var_of(l)] |= (l < 0 ? 1 : 2);
        }
    }
    if (std::count(signs.begin(), signs.end(), 3) < 2) return {};
    budget.charge(n + rows.size());
    Literals literals(n);
    std::unordered_set<uint64_t> pairs;
    for (const auto &row : rows) {
        if (row.size() != 2) continue;
        const int a = row[0], b = row[1];
        if (var_of(a) == var_of(b) || signs[var_of(a)] != 3 || signs[var_of(b)] != 3) continue;
        budget.charge(6);
        // (a OR b) AND (!a OR !b) proves a = !b in every model.
        if (pairs.contains(pair_key(-a, -b)) && !literals.merge(a, -b)) return {};
        pairs.insert(pair_key(a, b));
    }
    Formula f;
    Clause id(n + 1), marks(n + 1);
    for (unsigned v = 1; v <= n; ++v)
        if (literals.is_root(v)) id[v] = int(++f.n);
    if (f.n == n) return {};
    for (auto row : rows) {
        budget.charge(1 + 4 * row.size());
        for (int &l : row) {
            if (!l || l < -int(n) || l > int(n)) return {};
            int root = literals.find(l);
            l = root < 0 ? -id[-root] : id[root];
        }
        if (normalize_clause(row, marks, false)) f.clauses.push_back(std::move(row));
    }
    return f;
}

std::vector<Component> partition(unsigned n, const Clauses &rows, unsigned &unused,
                                 Budget &budget, std::optional<unsigned> cut, ComponentSources *sources) {
    budget.charge(4ULL * n + rows.size());
    DisjointSets sets(n + 1);
    std::vector<int> owner(n + 1, -1), index(n + 1);
    for (unsigned i = 0; i < rows.size(); ++i) {
        const auto &row = rows[i];
        budget.charge(3 * row.size());
        for (int lit : row) {
            unsigned v = var_of(lit);
            index[v] = 1;
            if (i != cut) sets.join(v, var_of(row.front()));
        }
    }

    // Include variables used only by the cut as singleton blocks.
    std::vector<Component> blocks;
    unused = 0;
    for (unsigned v = 1; v <= n; ++v) {
        if (!index[v]) {
            ++unused;
            continue;
        }
        int &id = owner[sets.find(v)];
        if (id < 0) {
            id = int(blocks.size());
            blocks.emplace_back();
        }
        owner[v] = id;
        index[v] = int(++blocks[id].n);
    }
    if (sources) {
        budget.charge(n + blocks.size());
        sources->assign(blocks.size(), {0});
        for (unsigned v = 1; v <= n; ++v)
            if (index[v])
                (*sources)[owner[v]].push_back(v);
    }
    for (unsigned i = 0; i < rows.size(); ++i) {
        const auto &row = rows[i];
        if (i == cut) {
            for (int lit : row)
                blocks[owner[var_of(lit)]].pins.push_back(lit < 0 ? index[-lit] : -index[lit]);
            continue;
        }
        auto &out = blocks[owner[var_of(row.front())]].clauses.emplace_back(row);
        for (int &lit : out)
            lit = lit < 0 ? -index[-lit] : index[lit];
    }
    return blocks;
}

std::vector<Component> components(const Formula &formula, unsigned &unused, Budget &budget) {
    auto parts = partition(formula.n, formula.clauses, unused, budget);
    std::stable_sort(parts.begin(), parts.end(),
                     [](const Component &a, const Component &b) { return a.n > b.n; });
    return parts;
}

} // namespace GanakInt::circuit
