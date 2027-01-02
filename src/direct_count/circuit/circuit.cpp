// SPDX-License-Identifier: MIT
// Counting the leaf assignments of a recovered circuit that satisfy its
// constraints.
//
// The leaves split into components by the leaf support of the constraints.
// Each component is counted by one of:
//  * a BDD of the conjunction of its constraints over its leaves;
//  * a cut. The widest constraints couple blocks of leaves that are each
//    constrained only by narrower constraints. The block with most models
//    is Y, the others are X. The coupling constraints see X only through
//    frontier signals, the maximal signals that depend on X alone. The X
//    models are enumerated and grouped by their frontier values, 64 at a
//    time by bit-parallel gate evaluation. The count is the sum over the
//    groups of their size times the models of one BDD over the frontier
//    signals and Y with the frontier fixed to the group's values.
//
// With weights, a leaf level of a BDD has the weights of its variable. A
// weighted gate output is an observer: it has a level of its own, directly
// after the last level below it, and the BDD holds level <-> gate. The
// weighted count of the BDD then includes the weight of the gate's value.
// In a cut, the observers over X alone are evaluated with each X model and
// multiply its mass, those over Y alone are levels of the coupling BDD, and
// the others are levels too, with their X side among the frontier signals.
#include "bdd.hpp"
#include "disjoint_sets.hpp"
#include "gates.hpp"
#include "methods.hpp"
#include "quadratic.hpp"

#include <bit>
#include <functional>
#include <map>
#include <memory>
#include <type_traits>
#include <unordered_map>
#include <tuple>

namespace GanakInt::circuit {
namespace {

using Bits = std::vector<uint64_t>;

uint32_t popcount(const Bits &b) {
    uint32_t s = 0;
    for (uint64_t x : b)
        s += uint32_t(std::popcount(x));
    return s;
}
bool subset(const Bits &a, const Bits &b) {
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] & ~b[i])
            return false;
    return true;
}
bool disjoint(const Bits &a, const Bits &b) {
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] & b[i])
            return false;
    return true;
}
template <typename Fn> void for_bits(const Bits &b, Fn &&fn) {
    for (uint32_t w = 0; w < b.size(); ++w)
        for (uint64_t x = b[w]; x; x &= x - 1)
            fn(w * 64 + uint32_t(std::countr_zero(x)));
}

// The weights of the levels of a BDD, for the sum over the assignments of
// its open levels of the product of their weights. A fixed level has one
// value and no weight.
struct LevelMasses {
    std::vector<mpz_class> neg, pos, sum;
    std::vector<int8_t> fixed;         // -1 open, else the value
    std::vector<uint32_t> plain_below; // open levels with weights 1 and 1 in [level, levels)
    std::vector<uint32_t> next_heavy;  // the first open weighted level at or after this one
    std::vector<uint8_t> heavy;

    explicit LevelMasses(uint32_t levels)
        : neg(levels, 1), pos(levels, 1), sum(levels, 2), fixed(levels, -1), plain_below(levels + 1),
          next_heavy(levels + 1, levels), heavy(levels) {}
    void weigh(uint32_t level, const mpz_class &positive, const mpz_class &negative) {
        pos[level] = positive;
        neg[level] = negative;
        sum[level] = positive + negative;
        heavy[level] = positive != 1 || negative != 1;
    }
    // After the weights and the set of fixed levels are final. Which value
    // a fixed level has can still change.
    void index() {
        const uint32_t levels = uint32_t(neg.size());
        for (uint32_t l = levels; l-- > 0;) {
            const bool open = fixed[l] < 0;
            plain_below[l] = plain_below[l + 1] + (open && !heavy[l]);
            next_heavy[l] = open && heavy[l] ? l : next_heavy[l + 1];
        }
    }
    // Bits of the largest mass, for a memory estimate.
    uint64_t bits() const {
        uint64_t total = plain_below[0];
        for (uint32_t l = next_heavy[0]; l < neg.size(); l = next_heavy[l + 1])
            total += 1 + std::max(mpz_sizeinbase(pos[l].get_mpz_t(), 2), mpz_sizeinbase(neg[l].get_mpz_t(), 2));
        return total;
    }
    // Multiplies by the mass of the open levels in [from, to).
    void skip(mpz_class &x, uint32_t from, uint32_t to, Budget &budget) const {
        for (uint32_t l = next_heavy[from]; l < to; l = next_heavy[l + 1]) {
            budget.charge(1 + mpz_size(x.get_mpz_t()));
            x *= sum[l];
        }
        x <<= plain_below[from] - plain_below[to];
    }
};

// The mass of the assignments of the open levels that satisfy f. `stamp`
// and `value` have one entry per node; a new round forgets the old values.
mpz_class bdd_mass(const Bdd &bdd, Bdd::Ref f, const LevelMasses &w, std::vector<uint32_t> &stamp,
                   std::vector<mpz_class> &value, uint32_t round, Budget &budget) {
    // Below the level of r.
    auto below = [&](auto &self, Bdd::Ref r) -> const mpz_class & {
        if (stamp[r] == round)
            return value[r];
        stamp[r] = round;
        if (r <= Bdd::True)
            return value[r] = r;
        const uint32_t l = bdd.level(r);
        auto child = [&](Bdd::Ref ch) {
            mpz_class m = self(self, ch);
            if (m != 0)
                w.skip(m, l + 1, bdd.level(ch), budget);
            return m;
        };
        mpz_class result;
        if (w.fixed[l] >= 0)
            result = child(w.fixed[l] ? bdd.high(r) : bdd.low(r));
        else {
            result = child(bdd.low(r)) * w.neg[l];
            result += child(bdd.high(r)) * w.pos[l];
        }
        budget.charge(1 + mpz_size(result.get_mpz_t())); // the arithmetic grows with the number
        return value[r] = std::move(result);
    };
    mpz_class total = below(below, f);
    if (total != 0)
        w.skip(total, 0, bdd.level(f), budget);
    return total;
}

class CircuitCounter {
    const Circuit &c;
    const Clauses &clauses;
    Budget &budget;
    const CircuitLimits &limits;
    uint32_t words = 0;
    uint64_t nodes_used = 0;
    uint64_t reserved = 0; // of total_nodes, kept for a later BDD
    std::vector<int> leaf_index;        // variable -> leaf index, or -1
    std::vector<Bits> support;          // variable -> leaf support
    std::vector<const Clause *> constraint;
    std::vector<Bits> constraint_support;
    const Weights *weights;     // null: every model has the mass 1
    std::vector<int> observers; // weighted gate outputs
    // Masses of this many bits in all may be held at once.
    static constexpr uint64_t max_mass_bits = uint64_t(1) << 33;

public:
    unsigned by_bdd = 0, by_cut = 0;
    unsigned bulks = 0, joint_bulks = 0; // weighted bulk parts of cuts, and those over both sides

    CircuitCounter(const Circuit &circuit, Budget &b, const CircuitLimits &bounds, const Weights *w = nullptr)
        : c(circuit), clauses(circuit.formula->clauses), budget(b), limits(bounds), weights(w) {
        leaf_index.assign(c.formula->n + 1, -1);
        for (size_t i = 0; i < c.leaves.size(); ++i)
            leaf_index[c.leaves[i]] = int(i);
        words = uint32_t((c.leaves.size() + 63) / 64);
        support.assign(c.formula->n + 1, Bits(words, 0));
        for (int v : c.leaves)
            support[v][leaf_index[v] / 64] |= uint64_t(1) << (leaf_index[v] % 64);
        for (const auto &g : c.gates) {
            budget.charge(g.inputs.size() * words);
            for (int x : g.inputs)
                for (uint32_t w = 0; w < words; ++w)
                    support[g.output][w] |= support[x][w];
        }
        for (uint32_t i : c.constraints) {
            constraint.push_back(&clauses[i]);
            Bits s(words, 0);
            for (int l : clauses[i])
                for (uint32_t w = 0; w < words; ++w)
                    s[w] |= support[var_of(l)][w];
            constraint_support.push_back(std::move(s));
        }
        if (weights)
            for (const auto &g : c.gates)
                if (weights->weighted[g.output])
                    observers.push_back(g.output);
    }

    size_t weighted_gates() const { return observers.size(); }
    size_t weighted_leaves() const {
        return size_t(std::count_if(c.leaves.begin(), c.leaves.end(), [&](int v) { return weights->weighted[v]; }));
    }

    // The number of leaf assignments that satisfy the constraints or, with
    // weights, their mass, which includes the weights of the gate outputs.
    std::optional<mpz_class> count(bool conditioned = false) {
        DisjointSets sets(c.leaves.size());
        std::vector<bool> constrained(c.leaves.size());
        auto join = [&](const Bits &s) {
            int first = -1;
            for_bits(s, [&](uint32_t i) {
                constrained[i] = true;
                if (first < 0)
                    first = int(i);
                else
                    sets.join(i, unsigned(first));
            });
            return first;
        };
        for (const auto &s : constraint_support)
            join(s);
        for (int g : observers)
            if (join(support[g]) < 0)
                return {}; // a constant gate
        struct Part {
            std::vector<uint32_t> constraints;
            std::vector<int> observers;
        };
        std::map<unsigned, Part> parts; // by root leaf
        auto part_of = [&](const Bits &s) -> Part & {
            uint32_t first = 0;
            for_bits(s, [&](uint32_t i) { first = i; });
            return parts[sets.find(first)];
        };
        for (uint32_t k = 0; k < constraint.size(); ++k)
            part_of(constraint_support[k]).constraints.push_back(k);
        for (int g : observers)
            part_of(support[g]).observers.push_back(g);
        mpz_class total = 1;
        for (uint32_t i = 0; i < c.leaves.size(); ++i) {
            if (constrained[i])
                continue;
            if (weights && weights->weighted[c.leaves[i]])
                total *= weights->pos[c.leaves[i]] + weights->neg[c.leaves[i]];
            else
                total <<= 1;
        }
        std::vector<std::pair<std::vector<uint32_t>, const Part *>> components;
        for (const auto &[root, part] : parts) {
            std::vector<uint32_t> leaves;
            for (uint32_t i = 0; i < c.leaves.size(); ++i)
                if (constrained[i] && sets.find(i) == root)
                    leaves.push_back(i);
            components.push_back({std::move(leaves), &part});
        }
        // With weights a sum over frontier groups is costly, and lost if a
        // later component declines. The largest is the likeliest to decline.
        if (weights)
            std::stable_sort(components.begin(), components.end(), [](const auto &a, const auto &b) {
                return a.first.size() > b.first.size();
            });
        for (const auto &[leaves, part] : components) {
            auto r = count_component(leaves, part->constraints, part->observers, conditioned);
            if (!r)
                return {};
            total *= *r;
            if (total == 0)
                break;
        }
        return total;
    }

private:
    // BDDs of signals over the variables that have a level (leaves or
    // frontier signals). All other variables must be gate outputs.
    struct Builder {
        const Circuit &c;
        Bdd &bdd;
        std::unordered_map<int, Bdd::Ref> memo;

        // Iterative, since circuits can be deeper than the stack.
        Bdd::Ref signal(int v) {
            std::vector<int> stack{v};
            while (!stack.empty()) {
                const int u = stack.back();
                if (memo.count(u)) {
                    stack.pop_back();
                    continue;
                }
                const Gate &g = c.gates[c.gate_of[u]];
                const size_t pending = stack.size();
                for (int x : g.inputs)
                    if (!memo.count(x))
                        stack.push_back(x);
                if (stack.size() > pending)
                    continue;
                stack.pop_back();
                Bdd::Ref r = Bdd::True;
                if (g.is_and) {
                    for (int l : g.literals)
                        r = bdd.land(r, l > 0 ? memo.at(l) : bdd.lnot(memo.at(-l)));
                    if (g.negated)
                        r = bdd.lnot(r);
                } else {
                    std::vector<Bdd::Ref> in;
                    for (int x : g.inputs)
                        in.push_back(memo.at(x));
                    r = table(g, in, int(in.size()) - 1, 0);
                }
                memo[u] = r;
            }
            return memo.at(v);
        }
        Bdd::Ref literal(int l) { return l > 0 ? signal(l) : bdd.lnot(signal(-l)); }
        Bdd::Ref clause(const Clause &cl) {
            Bdd::Ref r = Bdd::False;
            for (int l : cl)
                r = bdd.lor(r, literal(l));
            return r;
        }
        Bdd::Ref table(const Gate &g, const std::vector<Bdd::Ref> &in, int j, uint64_t row) {
            if (j < 0)
                return table_bit(g.table, row) ? Bdd::True : Bdd::False;
            // Both branches allocate node IDs that feed the operation
            // cache. Fix the order independently of argument evaluation.
            const auto lo = table(g, in, j - 1, row);
            const auto hi = table(g, in, j - 1, row | (uint64_t(1) << j));
            return bdd.ite(in[j], hi, lo);
        }
    };

    // A BDD within the per-BDD limit and what is left of the total, less
    // what is reserved.
    std::unique_ptr<Bdd> new_bdd(size_t levels, size_t node_limit) {
        const uint64_t left = limits.total_nodes - std::min(limits.total_nodes, nodes_used + reserved);
        return std::make_unique<Bdd>(uint32_t(levels), size_t(std::min<uint64_t>(node_limit, left)), budget);
    }
    // Charges the nodes of a BDD once it is complete.
    void spend(const Bdd &bdd) { nodes_used += bdd.size(); }

    // Fan-in DFS order of the leaves (or `stop` variables) below `roots`.
    // Inputs with smaller support go first, so bit-level inputs come before
    // long carry chains, and words compared bitwise are interleaved
    // whatever the order of the input encoding.
    template <typename Stop>
    void dfs_order(const std::vector<int> &roots, Stop &&stop, std::vector<int> &order,
                   std::vector<bool> &seen) const {
        struct Frame {
            int v;
            std::vector<int> inputs;
            size_t next;
        };
        std::vector<Frame> stack;
        auto push = [&](int v) {
            seen[v] = true;
            Frame f{v, {}, 0};
            if (!stop(v)) {
                f.inputs = c.gates[c.gate_of[v]].inputs;
                std::stable_sort(f.inputs.begin(), f.inputs.end(),
                                 [&](int a, int b) { return variable_key(a) < variable_key(b); });
            }
            stack.push_back(std::move(f));
        };
        for (int r : roots) {
            if (seen[r])
                continue;
            push(r);
            while (!stack.empty()) {
                Frame &f = stack.back();
                if (stop(f.v)) {
                    order.push_back(f.v);
                    stack.pop_back();
                } else if (f.next < f.inputs.size()) {
                    const int x = f.inputs[f.next++];
                    if (!seen[x])
                        push(x);
                } else
                    stack.pop_back();
            }
        }
    }
    std::vector<int> clause_variables(const std::vector<uint32_t> &ks) const {
        std::vector<int> r;
        for (uint32_t k : ks) {
            const size_t first = r.size();
            for (int l : *constraint[k])
                r.push_back(var_of(l));
            std::stable_sort(r.begin() + first, r.end(),
                             [&](int a, int b) { return variable_key(a) < variable_key(b); });
        }
        return r;
    }
    // Order by support size and structural hash. Stable sorts preserve
    // discovery order when symmetric variables or constraints still tie.
    std::pair<uint32_t, uint64_t> variable_key(int v) const {
        return {popcount(support[v]), c.hash[v]};
    }
    std::pair<uint32_t, uint64_t> constraint_key(uint32_t k) const {
        uint64_t h = 0;
        for (int l : *constraint[k])
            h += c.hash[var_of(l)];
        return {popcount(constraint_support[k]), h};
    }

    // Variable orders for BDDs of the functions below `roots`, with the
    // `stop` variables as levels. In ripple arithmetic the depth of a bit
    // below the output tracks its position, so the orders follow depth. If
    // `side` splits the variables into frontier signals and leaves, the
    // two depth-sorted lists are interleaved by rank (the second both
    // ways). Then come all variables by depth, fan-in DFS, and by reverse
    // depth. Variables only below more_roots, then `rest`, come last.
    template <typename Stop>
    std::vector<std::vector<int>> orders_below(const std::vector<int> &roots, Stop &&stop,
                                               const std::vector<int> &more_roots,
                                               const std::vector<int> &rest,
                                               const std::function<bool(int)> &side = {}) const {
        std::vector<int> dfs;
        std::vector<bool> seen(c.formula->n + 1);
        dfs_order(roots, stop, dfs, seen);
        dfs_order(more_roots, stop, dfs, seen);
        std::vector<uint32_t> depth(c.formula->n + 1, UINT32_MAX);
        std::vector<int> bfs;
        for (int v : roots)
            if (depth[v] == UINT32_MAX) {
                depth[v] = 0;
                bfs.push_back(v);
            }
        for (size_t i = 0; i < bfs.size(); ++i) {
            if (stop(bfs[i]))
                continue;
            for (int x : c.gates[c.gate_of[bfs[i]]].inputs)
                if (depth[x] == UINT32_MAX) {
                    depth[x] = depth[bfs[i]] + 1;
                    bfs.push_back(x);
                }
        }
        auto key = [&](int v, bool down) {
            return std::make_pair(depth[v] == UINT32_MAX,
                                  down ? int64_t(depth[v]) : -int64_t(depth[v]));
        };
        auto sorted = [&](std::vector<int> o, bool down) {
            std::stable_sort(o.begin(), o.end(),
                             [&](int a, int b) { return key(a, down) < key(b, down); });
            return o;
        };
        std::vector<std::vector<int>> orders;
        if (side) {
            std::vector<int> a, b, tail;
            for (int v : sorted(dfs, true)) {
                if (depth[v] == UINT32_MAX)
                    tail.push_back(v);
                else
                    (side(v) ? a : b).push_back(v);
            }
            if (!a.empty() && !b.empty())
                for (int reversed = 0; reversed < 2; ++reversed) {
                    if (reversed)
                        std::reverse(b.begin(), b.end());
                    std::vector<int> o;
                    for (size_t i = 0; i < std::max(a.size(), b.size()); ++i) {
                        if (i < a.size())
                            o.push_back(a[i]);
                        if (i < b.size())
                            o.push_back(b[i]);
                    }
                    o.insert(o.end(), tail.begin(), tail.end());
                    orders.push_back(std::move(o));
                }
        }
        orders.push_back(sorted(dfs, true));
        orders.push_back(dfs);
        orders.push_back(sorted(dfs, false));
        for (auto &o : orders)
            for (int v : rest)
                if (!seen[v])
                    o.push_back(v);
        return orders;
    }

    // For broad disjunctions of signals, keep nearby inputs together in
    // the variable order, then combine terms with similar support first.
    // This changes only the order of variables and Boolean operations.
    std::vector<uint64_t> cluster(std::vector<int> &order, const std::vector<uint32_t> &ks) {
        if (words != 1 || std::none_of(ks.begin(), ks.end(), [&](uint32_t k) {
                return constraint[k]->size() >= 64;
            }))
            return {};
        // Affinity counts shared small constraints. Grow a prefix by the
        // variable most connected to it, keeping DFS order to break ties.
        uint32_t pairs[64][64]{};
        for (uint32_t k : ks) {
            budget.charge();
            const uint64_t s = constraint_support[k][0];
            if (std::popcount(s) <= 6)
                for (uint64_t x = s; x; x &= x - 1)
                    for (uint64_t y = s; y; y &= y - 1)
                        ++pairs[std::countr_zero(x)][std::countr_zero(y)];
        }
        uint32_t score[64]{};
        std::vector<uint64_t> mask(c.formula->n + 1);
        unsigned level = 0;
        for (auto it = order.begin(); it != order.end(); ++it) {
            auto best = std::max_element(it, order.end(), [&](int a, int b) {
                return score[leaf_index[a]] < score[leaf_index[b]];
            });
            std::rotate(it, best, best + 1);
            for (size_t j = 0; j < c.leaves.size(); ++j)
                score[j] += pairs[leaf_index[*it]][j];
            mask[*it] = uint64_t(1) << (63 - level++);
        }
        for (const auto &g : c.gates) {
            budget.charge(g.inputs.size());
            for (int x : g.inputs)
                mask[g.output] |= mask[x];
        }
        return mask;
    }

    // The BDD of the conjunction of the constraints ks over exactly the
    // given leaves. With `extra` clauses, also their conjunction, with an
    // order chosen for them. Each observer, which has to depend on these
    // leaves only, gets a level, and `root` holds its definition.
    struct Block {
        std::vector<int> variables; // variable of each level
        std::unique_ptr<Bdd> bdd;
        Bdd::Ref root = Bdd::False, extra = Bdd::True;
        mpz_class models;
        mpz_class mass; // with weights, else the models
    };
    // The levels of an order of leaves or frontier signals with each
    // observer directly after the last level that it depends on.
    // `last_level` gives that level.
    template <typename Last>
    std::vector<int> with_observers(const std::vector<int> &order, const std::vector<int> &obs,
                                    std::vector<uint8_t> &is_observer, Last &&last_level) const {
        std::vector<std::vector<int>> after(order.size());
        std::vector<uint32_t> position(c.formula->n + 1, UINT32_MAX);
        for (uint32_t i = 0; i < order.size(); ++i)
            position[order[i]] = i;
        for (int g : obs)
            after[last_level(g, position)].push_back(g);
        std::vector<int> levels;
        is_observer.clear();
        for (uint32_t i = 0; i < order.size(); ++i) {
            levels.push_back(order[i]);
            is_observer.push_back(0);
            for (int g : after[i]) {
                levels.push_back(g);
                is_observer.push_back(1);
            }
        }
        return levels;
    }
    // root AND (level <-> gate) for every observer level.
    Bdd::Ref observe(Bdd &bdd, Builder &builder, Bdd::Ref root, const std::vector<int> &levels,
                     const std::vector<uint8_t> &is_observer) {
        for (uint32_t i = 0; i < levels.size() && !bdd.over(); ++i)
            if (is_observer[i]) {
                const auto gate = builder.signal(levels[i]);
                // Fix the order in which the two operands allocate nodes.
                const auto differs = bdd.lnot(gate);
                root = bdd.land(root, bdd.ite(bdd.variable(i), gate, differs));
            }
        return root;
    }
    // The weights of the levels, all of them open.
    LevelMasses level_masses(const std::vector<int> &levels) const {
        LevelMasses w{uint32_t(levels.size())};
        for (uint32_t i = 0; i < levels.size(); ++i)
            if (weights->weighted[levels[i]])
                w.weigh(i, weights->pos[levels[i]], weights->neg[levels[i]]);
        return w;
    }
    // Declines where the masses of all nodes together could be too large.
    std::optional<mpz_class> mass(const Bdd &bdd, Bdd::Ref f, LevelMasses &w) {
        w.index();
        if (w.bits() > max_mass_bits / bdd.size())
            return {};
        std::vector<uint32_t> stamp(bdd.size(), 0);
        std::vector<mpz_class> value(bdd.size());
        return bdd_mass(bdd, f, w, stamp, value, 1, budget);
    }
    // Orders that suit the constraints can keep every observer open to the
    // last level, and the reverse of such an order closes them early. So
    // with observers all orders and their reverses are tried, each first
    // with a small node limit: which one stays small is not known before.
    // A probe stops before the full limit, and a final attempt after a
    // probe has only the full limit. All attempts at the full limit
    // together get one full limit of nodes, as the single BDD without
    // observers: a decline then costs about the same.
    enum class Stages { all, probe, final };
    template <typename Build>
    auto first_fit(const std::vector<std::vector<int>> &orders, size_t node_limit, bool escalate,
                   Build &&build, Stages stages = Stages::all) -> decltype(build(orders[0], node_limit)) {
        if (!escalate) {
            for (const auto &order : orders)
                if (auto r = build(order, node_limit))
                    return r;
            return {};
        }
        for (const size_t stage : {node_limit / 64, node_limit / 8, node_limit}) {
            const bool last = stage == node_limit;
            if (stages == Stages::probe && last)
                break;
            if (stages == Stages::final && !last)
                continue;
            const uint64_t start = nodes_used;
            for (const auto &order : orders)
                for (const bool reversed : {false, true}) {
                    const uint64_t spent = nodes_used - start;
                    // Less than the stage before would only repeat it.
                    if (last && spent + node_limit / 8 >= node_limit)
                        return {};
                    const size_t limit = last ? size_t(node_limit - spent) : stage;
                    if (reversed) {
                        const std::vector<int> back(order.rbegin(), order.rend());
                        if (auto r = build(back, limit))
                            return r;
                    } else if (auto r = build(order, limit))
                        return r;
                }
        }
        return {};
    }
    std::optional<Block> block_bdd(const std::vector<uint32_t> &leaves,
                                   const std::vector<uint32_t> &ks, const Clauses &extra = {},
                                   size_t node_limit = 0, const std::vector<int> &obs = {},
                                   Stages stages = Stages::all) {
        if (!node_limit)
            node_limit = limits.bdd_nodes;
        auto is_leaf = [&](int v) { return c.gate_of[v] < 0; };
        std::vector<uint32_t> sorted = ks;
        std::stable_sort(sorted.begin(), sorted.end(),
                         [&](uint32_t a, uint32_t b) { return constraint_key(a) < constraint_key(b); });
        std::vector<int> rest;
        for (uint32_t i : leaves)
            rest.push_back(c.leaves[i]);
        std::vector<std::vector<int>> orders;
        if (extra.empty()) {
            orders.resize(1);
            std::vector<bool> seen(c.formula->n + 1);
            dfs_order(clause_variables(sorted), is_leaf, orders[0], seen);
            if (!obs.empty())
                dfs_order(obs, is_leaf, orders[0], seen);
            for (int v : rest)
                if (!seen[v])
                    orders[0].push_back(v);
            // The depth below the constraints, as for a coupling BDD.
            if (!obs.empty())
                for (auto &o : orders_below(clause_variables(sorted), is_leaf, obs, rest))
                    orders.push_back(std::move(o));
        } else {
            std::vector<int> roots;
            for (const auto &cl : extra)
                for (int l : cl)
                    roots.push_back(var_of(l));
            std::vector<int> more = clause_variables(sorted);
            more.insert(more.end(), obs.begin(), obs.end());
            orders = orders_below(roots, is_leaf, more, rest);
        }
        auto last_leaf = [&](int g, const std::vector<uint32_t> &position) {
            uint32_t last = 0;
            for_bits(support[g], [&](uint32_t i) { last = std::max(last, position[c.leaves[i]]); });
            return last;
        };
        auto build = [&](std::vector<int> order, size_t limit) -> std::optional<Block> {
            Block block;
            const auto mask = cluster(order, sorted);
            std::vector<uint8_t> is_observer(order.size(), 0);
            block.variables = obs.empty() ? std::move(order) : with_observers(order, obs, is_observer, last_leaf);
            block.bdd = new_bdd(block.variables.size(), limit);
            Builder builder{c, *block.bdd, {}};
            for (uint32_t i = 0; i < block.variables.size(); ++i)
                if (!is_observer[i])
                    builder.memo[block.variables[i]] = block.bdd->variable(i);
            for (const auto &cl : extra)
                block.extra = block.bdd->land(block.extra, builder.clause(cl));
            block.root = Bdd::True;
            for (uint32_t k : sorted) {
                const auto &cl = *constraint[k];
                if (!mask.empty() && cl.size() >= 64) {
                    Clause terms = cl;
                    std::stable_sort(terms.begin(), terms.end(), [&](int a, int b) {
                        return mask[var_of(a)] < mask[var_of(b)];
                    });
                    block.root = block.bdd->land(block.root, builder.clause(terms));
                } else
                    block.root = block.bdd->land(block.root, builder.clause(cl));
                if (block.bdd->over())
                    break;
            }
            block.root = observe(*block.bdd, builder, block.root, block.variables, is_observer);
            spend(*block.bdd);
            if (block.bdd->over())
                return {};
            block.models = block.bdd->count(block.root);
            if (weights) {
                auto w = level_masses(block.variables);
                auto m = mass(*block.bdd, block.root, w);
                if (!m)
                    return {};
                block.mass = std::move(*m);
            } else
                block.mass = block.models;
            return block;
        };
        return first_fit(orders, node_limit, !obs.empty(), build, stages);
    }

    std::optional<mpz_class> count_component(const std::vector<uint32_t> &leaves,
                                             const std::vector<uint32_t> &ks, const std::vector<int> &obs,
                                             bool conditioned) {
        // A small BDD first, then cuts, then the full BDD budget. With
        // observers the small BDD is a probe of every order, at about the
        // cost of the one small BDD without them.
        if (auto b = block_bdd(leaves, ks, {}, limits.bdd_nodes / 16, obs, Stages::probe)) {
            ++by_bdd;
            return b->mass;
        }
        if (conditioned) {
            auto result = count_balanced(leaves, ks, obs);
            if (result)
                ++by_cut;
            return result;
        }
        std::vector<uint32_t> sizes;
        for (uint32_t k : ks)
            sizes.push_back(popcount(constraint_support[k]));
        std::sort(sizes.rbegin(), sizes.rend());
        std::vector<uint32_t> distinct = sizes;
        distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
        // Cuts that fail must leave the full BDD its chance. With observers
        // every order has had its chance above, so the cuts may use it all.
        reserved = obs.empty() ? limits.bdd_nodes : 0;
        for (int t = 0; t < std::min(limits.cut_sizes, int(distinct.size())); ++t) {
            const size_t wide = std::count_if(sizes.begin(), sizes.end(),
                                              [&](uint32_t s) { return s >= distinct[t]; });
            if (wide >= ks.size())
                break;
            if (auto r = count_cut(leaves, ks, obs, wide)) {
                ++by_cut;
                reserved = 0;
                return r;
            }
        }
        reserved = 0;
        if (auto b = block_bdd(leaves, ks, {}, 0, obs, Stages::final)) {
            ++by_bdd;
            return b->mass;
        }
        return {};
    }

    struct LeafBlock {
        std::vector<uint32_t> leaves, constraints;
        mpz_class models;
        Bits mask;
    };

    // A short clause can also straddle a good partition. Cutting by
    // constraint width alone would put both sides in a single block.
    // Try the support of an existing clause as the BDD side, minimizing
    // the number of crossing clauses among reasonably balanced cuts.
    std::optional<mpz_class> count_balanced(const std::vector<uint32_t> &leaves,
                                           const std::vector<uint32_t> &ks, const std::vector<int> &obs) {
        if (ks.size() > 512 || leaves.size() < 2)
            return {};
        std::vector<uint32_t> wide, x_leaves, x_constraints;
        LeafBlock y;
        auto best = std::make_tuple(size_t(-1), 0, uint64_t(0));
        for (uint32_t k : ks) {
            const auto &part = constraint_support[k];
            const unsigned size = popcount(part);
            if (size * 3 < leaves.size() || size * 3 > leaves.size() * 2)
                continue;
            std::vector<uint32_t> cross, ys, xs;
            budget.charge(ks.size() * words);
            for (uint32_t j : ks) {
                if (subset(constraint_support[j], part))
                    ys.push_back(j);
                else if (disjoint(constraint_support[j], part))
                    xs.push_back(j);
                else
                    cross.push_back(j);
            }
            if (cross.empty() || cross.size() > 10)
                continue;
            const auto cost = std::make_tuple(cross.size(), -int(size), constraint_key(k).second);
            if (cost < best) {
                best = cost;
                y.mask = part;
                wide = std::move(cross);
                y.constraints = std::move(ys);
                x_constraints = std::move(xs);
            }
        }
        if (y.mask.empty())
            return {};
        // Leaves below observers only have levels in the coupling BDD.
        if (!obs.empty()) {
            const Bits loose = unconstrained(leaves, ks);
            for (uint32_t w = 0; w < words; ++w)
                y.mask[w] |= loose[w];
        }
        Bits x_mask(words, 0);
        for (uint32_t i : leaves) {
            if ((y.mask[i / 64] >> (i % 64)) & 1)
                y.leaves.push_back(i);
            else {
                x_leaves.push_back(i);
                x_mask[i / 64] |= uint64_t(1) << (i % 64);
            }
        }
        auto block = block_bdd(y.leaves, y.constraints);
        if (!block)
            return {};
        y.models = block->models;
        block.reset();
        return join_blocks(wide, x_leaves, x_constraints, x_mask, y, true, obs);
    }

    // The leaves in none of the constraints: they are below observers only.
    Bits unconstrained(const std::vector<uint32_t> &leaves, const std::vector<uint32_t> &ks) {
        Bits loose(words, 0);
        for (uint32_t i : leaves)
            loose[i / 64] |= uint64_t(1) << (i % 64);
        budget.charge(ks.size() * words);
        for (uint32_t k : ks)
            for (uint32_t w = 0; w < words; ++w)
                loose[w] &= ~constraint_support[k][w];
        return loose;
    }

    std::optional<mpz_class> count_cut(const std::vector<uint32_t> &leaves,
                                       const std::vector<uint32_t> &ks, const std::vector<int> &obs,
                                       size_t wide_count) {
        std::vector<uint32_t> order = ks;
        std::stable_sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
            return popcount(constraint_support[a]) > popcount(constraint_support[b]);
        });
        const std::vector<uint32_t> wide(order.begin(), order.begin() + wide_count);
        const std::vector<uint32_t> narrow(order.begin() + wide_count, order.end());

        // Blocks of leaves connected by narrow constraints.
        std::unordered_map<uint32_t, uint32_t> position;
        for (uint32_t i = 0; i < leaves.size(); ++i)
            position[leaves[i]] = i;
        DisjointSets sets(leaves.size());
        for (uint32_t k : narrow) {
            int first = -1;
            for_bits(constraint_support[k], [&](uint32_t i) {
                if (first < 0)
                    first = int(position[i]);
                else
                    sets.join(position[i], uint32_t(first));
            });
        }
        // Leaves below observers only are in no block: they join Y.
        const Bits loose = obs.empty() ? Bits(words, 0) : unconstrained(leaves, ks);
        std::map<uint32_t, std::vector<uint32_t>> grouped;
        for (uint32_t i = 0; i < leaves.size(); ++i)
            if (!((loose[leaves[i] / 64] >> (leaves[i] % 64)) & 1))
                grouped[sets.find(i)].push_back(leaves[i]);
        if (grouped.size() < 2)
            return {};
        std::vector<LeafBlock> blocks;
        for (auto &[root, ls] : grouped) {
            LeafBlock b;
            b.leaves = ls;
            b.mask.assign(words, 0);
            for (uint32_t i : ls)
                b.mask[i / 64] |= uint64_t(1) << (i % 64);
            blocks.push_back(std::move(b));
        }
        for (uint32_t k : narrow)
            for (auto &b : blocks)
                if (subset(constraint_support[k], b.mask)) {
                    b.constraints.push_back(k);
                    break;
                }
        size_t y = 0;
        for (size_t i = 0; i < blocks.size(); ++i) {
            auto bdd = block_bdd(blocks[i].leaves, blocks[i].constraints);
            if (!bdd)
                return {};
            blocks[i].models = bdd->models;
            if (blocks[i].models > blocks[y].models)
                y = i;
        }
        for_bits(loose, [&](uint32_t i) {
            blocks[y].leaves.push_back(i);
            blocks[y].mask[i / 64] |= uint64_t(1) << (i % 64);
        });
        Bits x_mask(words, 0);
        std::vector<uint32_t> x_leaves, x_constraints;
        for (size_t i = 0; i < blocks.size(); ++i) {
            if (i == y)
                continue;
            for (uint32_t w = 0; w < words; ++w)
                x_mask[w] |= blocks[i].mask[w];
            x_leaves.insert(x_leaves.end(), blocks[i].leaves.begin(), blocks[i].leaves.end());
            x_constraints.insert(x_constraints.end(), blocks[i].constraints.begin(),
                                 blocks[i].constraints.end());
        }
        return join_blocks(wide, x_leaves, x_constraints, x_mask, blocks[y], false, obs);
    }

    std::optional<mpz_class> join_blocks(const std::vector<uint32_t> &wide,
                                         const std::vector<uint32_t> &x_leaves,
                                         const std::vector<uint32_t> &x_constraints,
                                         const Bits &x_mask, const LeafBlock &Y, bool common_guard,
                                         const std::vector<int> &obs) {
        // Observers over X alone, and those with a level in the coupling
        // BDD: first the ones over Y alone, then the ones over both sides.
        std::vector<int> x_obs, level_obs;
        size_t crossing = 0;
        for (int g : obs) {
            if (subset(support[g], x_mask))
                x_obs.push_back(g);
            else if (disjoint(support[g], x_mask))
                level_obs.push_back(g);
        }
        for (int g : obs)
            if (!subset(support[g], x_mask) && !disjoint(support[g], x_mask)) {
                level_obs.push_back(g);
                ++crossing;
            }

        // Frontier: the maximal signals over X alone below the coupling
        // constraints and the crossing observers.
        std::vector<int> frontier;
        {
            std::vector<bool> seen(c.formula->n + 1);
            std::vector<int> stack = clause_variables(wide);
            stack.insert(stack.end(), level_obs.end() - std::ptrdiff_t(crossing), level_obs.end());
            while (!stack.empty()) {
                const int v = stack.back();
                stack.pop_back();
                if (seen[v])
                    continue;
                seen[v] = true;
                if (subset(support[v], x_mask))
                    frontier.push_back(v);
                else if (!disjoint(support[v], x_mask))
                    for (int x : c.gates[c.gate_of[v]].inputs)
                        stack.push_back(x);
            }
        }

        // A cut replaces leaf inputs with independent frontier signals.
        // Bound the depth of the recursive BDD operations on this side too.
        if (frontier.size() + Y.leaves.size() + level_obs.size() > limits.max_leaves)
            return {};

        // X models that satisfy every coupling clause through literals over
        // X alone are counted in bulk. Only the others are enumerated.
        auto xb = block_bdd(x_leaves, x_constraints);
        if (!xb)
            return {};
        Bdd::Ref enumerate = xb->root;
        mpz_class bulk = 0;
        const auto enumeration_limit = integer(limits.enumerated);
        if (xb->models > enumeration_limit) {
            Clauses x_only;
            for (uint32_t k : wide) {
                Clause a;
                for (int l : *constraint[k])
                    if (subset(support[var_of(l)], x_mask))
                        a.push_back(l);
                if (a.empty())
                    return {};
                x_only.push_back(std::move(a));
            }
            // A literal common to every crossing clause is enough to
            // discharge the entire join. This weaker sufficient test can
            // have a much smaller BDD than all X-only disjunctions. The
            // complement is still checked against every crossing clause.
            if (common_guard && x_only.size() > 1) {
                Clause shared;
                const auto shortest = std::min_element(x_only.begin(), x_only.end(),
                    [](const Clause &a, const Clause &b) { return a.size() < b.size(); });
                for (int l : *shortest) {
                    bool common = true;
                    for (const Clause &a : x_only) {
                        budget.charge(1 + a.size());
                        if (std::find(a.begin(), a.end(), l) == a.end()) {
                            common = false;
                            break;
                        }
                    }
                    if (common)
                        shared.push_back(l);
                }
                if (!shared.empty())
                    x_only = {shared};
            }
            // An observer over both sides sees each X model, so the bulk
            // is then the mass of one BDD over all leaves, in which the X-only
            // literals stand for the coupling clauses. Otherwise the two sides
            // are independent, each with its own observers.
            xb = block_bdd(x_leaves, x_constraints, x_only, 0, crossing ? std::vector<int>{} : x_obs);
            if (!xb)
                return {};
            Bdd &bdd = *xb->bdd;
            const Bdd::Ref satisfied = bdd.land(xb->root, xb->extra);
            enumerate = bdd.land(xb->root, bdd.lnot(xb->extra));
            if (bdd.over() || bdd.count(enumerate) > enumeration_limit)
                return {};
            if (!weights)
                bulk = bdd.count(satisfied) * Y.models;
            else if (crossing) {
                std::vector<uint32_t> leaves = x_leaves, ks = x_constraints;
                leaves.insert(leaves.end(), Y.leaves.begin(), Y.leaves.end());
                ks.insert(ks.end(), Y.constraints.begin(), Y.constraints.end());
                const auto both = block_bdd(leaves, ks, x_only, 0, obs);
                if (!both)
                    return {};
                auto w = level_masses(both->variables);
                const auto m = mass(*both->bdd, both->bdd->land(both->root, both->extra), w);
                if (!m || both->bdd->over())
                    return {};
                bulk = *m;
                ++bulks, ++joint_bulks;
            } else {
                auto w = level_masses(xb->variables);
                const auto x_mass = mass(bdd, satisfied, w);
                if (!x_mass)
                    return {};
                const auto yb = block_bdd(Y.leaves, Y.constraints, {}, 0, level_obs);
                if (!yb)
                    return {};
                bulk = *x_mass * yb->mass;
                ++bulks;
            }
        }

        // A BDD over the frontier signals and the Y leaves of the coupling
        // and Y constraints, with a level for each of its observers.
        std::vector<bool> is_frontier(c.formula->n + 1);
        for (int v : frontier)
            is_frontier[v] = true;
        auto stop = [&](int v) { return is_frontier[v] || c.gate_of[v] < 0; };
        std::vector<int> y_leaves;
        for (uint32_t i : Y.leaves)
            y_leaves.push_back(c.leaves[i]);
        std::vector<int> more_roots = clause_variables(Y.constraints);
        more_roots.insert(more_roots.end(), level_obs.begin(), level_obs.end());
        const auto orders = orders_below(clause_variables(wide), stop, more_roots, y_leaves,
                                         [&](int v) { return bool(is_frontier[v]); });
        struct Coupling {
            std::unique_ptr<Bdd> bdd;
            std::vector<int> levels;
            std::vector<uint8_t> is_observer;
            Bdd::Ref f = Bdd::False;
        };
        // The last level among the frontier signals and Y leaves below g.
        std::vector<uint32_t> visited(c.formula->n + 1, 0);
        uint32_t visit = 0;
        auto last_below = [&](int g, const std::vector<uint32_t> &position) {
            uint32_t last = 0;
            ++visit;
            std::vector<int> stack{g};
            while (!stack.empty()) {
                const int v = stack.back();
                stack.pop_back();
                if (visited[v] == visit)
                    continue;
                visited[v] = visit;
                budget.charge();
                if (position[v] != UINT32_MAX)
                    last = std::max(last, position[v]);
                else if (c.gate_of[v] >= 0)
                    for (int x : c.gates[c.gate_of[v]].inputs)
                        stack.push_back(x);
            }
            return last;
        };
        auto build = [&](const std::vector<int> &o, size_t limit) -> std::optional<Coupling> {
            Coupling r;
            r.is_observer.assign(o.size(), 0);
            r.levels = level_obs.empty() ? o : with_observers(o, level_obs, r.is_observer, last_below);
            r.bdd = new_bdd(r.levels.size(), limit);
            Builder builder{c, *r.bdd, {}};
            for (uint32_t i = 0; i < r.levels.size(); ++i)
                if (!r.is_observer[i])
                    builder.memo[r.levels[i]] = r.bdd->variable(i);
            r.f = Bdd::True;
            for (uint32_t k : wide)
                r.f = r.bdd->land(r.f, builder.clause(*constraint[k]));
            for (uint32_t k : Y.constraints)
                r.f = r.bdd->land(r.f, builder.clause(*constraint[k]));
            r.f = observe(*r.bdd, builder, r.f, r.levels, r.is_observer);
            spend(*r.bdd);
            if (r.bdd->over())
                return {};
            return r;
        };
        const auto coupled = first_fit(orders, limits.bdd_nodes, !level_obs.empty(), build);
        if (!coupled)
            return {};
        const Bdd &coupling = *coupled->bdd;
        const std::vector<int> &levels = coupled->levels;
        const Bdd::Ref f = coupled->f;
        std::vector<int> frontier_level(c.formula->n + 1, -1);
        for (uint32_t i = 0; i < levels.size(); ++i)
            if (!coupled->is_observer[i] && is_frontier[levels[i]])
                frontier_level[levels[i]] = int(i);

        // Gates below the frontier and the observers over X, inputs first.
        std::vector<int> cone;
        {
            std::vector<bool> in_cone(c.gates.size());
            std::vector<int> stack(frontier.begin(), frontier.end());
            stack.insert(stack.end(), x_obs.begin(), x_obs.end());
            while (!stack.empty()) {
                const int v = stack.back();
                stack.pop_back();
                if (c.gate_of[v] < 0 || in_cone[c.gate_of[v]])
                    continue;
                in_cone[c.gate_of[v]] = true;
                for (int x : c.gates[c.gate_of[v]].inputs)
                    stack.push_back(x);
            }
            for (uint32_t g = 0; g < c.gates.size(); ++g)
                if (in_cone[g])
                    cone.push_back(int(g));
        }

        // The weighted signals over X: each X model has the product of
        // their weights as its mass.
        std::vector<int> x_heavy;
        uint64_t mass_bits = 0;
        if (weights) {
            for (uint32_t i : x_leaves)
                if (weights->weighted[c.leaves[i]])
                    x_heavy.push_back(c.leaves[i]);
            x_heavy.insert(x_heavy.end(), x_obs.begin(), x_obs.end());
            for (int v : x_heavy)
                mass_bits += std::max(mpz_sizeinbase(weights->pos[v].get_mpz_t(), 2),
                                      mpz_sizeinbase(weights->neg[v].get_mpz_t(), 2));
        }

        // Enumerate the X models 64 at a time and group them by frontier
        // values, one bit per frontier signal.
        std::unordered_map<std::string, uint64_t> groups;
        std::unordered_map<std::string, mpz_class> masses; // with weights, in place of `groups`
        std::vector<uint64_t> values(c.formula->n + 1, 0);
        uint32_t batch = 0;
        std::string key((frontier.size() + 7) / 8, '\0');
        const uint64_t max_groups = limits.group_bytes / (key.size() + 64 + mass_bits / 8);
        mpz_class model_mass;
        auto flush = [&]() {
            if (weights) budget.charge(uint64_t(batch) * ((mass_bits + 63) / 64) * (1 + x_heavy.size()));
            budget.charge(cone.size() + batch * (frontier.size() + x_heavy.size()));
            for (int g : cone)
                values[c.gates[g].output] = c.gates[g].evaluate(values);
            for (uint32_t b = 0; b < batch; ++b) {
                std::fill(key.begin(), key.end(), '\0');
                for (size_t i = 0; i < frontier.size(); ++i)
                    key[i / 8] = char(key[i / 8] | (values[frontier[i]] >> b & 1) << (i % 8));
                if (!weights) {
                    ++groups[key];
                    continue;
                }
                model_mass = 1;
                for (int v : x_heavy)
                    model_mass *= (values[v] >> b & 1) ? weights->pos[v] : weights->neg[v];
                masses[key] += model_mass;
            }
            for (int v : xb->variables)
                values[v] = 0;
            batch = 0;
            return groups.size() + masses.size() <= max_groups;
        };
        const bool complete = xb->bdd->for_each_model(
            enumerate,
            [&](const std::vector<uint8_t> &m) {
                for (uint32_t i = 0; i < m.size(); ++i)
                    values[xb->variables[i]] |= uint64_t(m[i]) << batch;
                return ++batch < 64 || flush();
            },
            limits.enumerated);
        if (!complete || (batch && !flush()))
            return {};
        if (groups.size() + masses.size() > limits.sum_work / coupling.size())
            return {};
        if (weights) {
            auto sum = sum_masses(coupling, f, masses, frontier, frontier_level, levels);
            if (!sum)
                return {};
            return bulk + *sum;
        }
        uint32_t y_levels = 0;
        for (int v : levels)
            y_levels += !is_frontier[v];
        return bulk + (y_levels < 63
                           ? sum_groups<uint64_t>(coupling, f, groups, frontier, frontier_level)
                           : sum_groups<mpz_class>(coupling, f, groups, frontier, frontier_level));
    }

    // The sum over the groups of their mass times the mass of the
    // assignments of the other levels of the BDD, with the frontier levels
    // fixed to the group's values.
    std::optional<mpz_class> sum_masses(const Bdd &bdd, Bdd::Ref f,
                                        const std::unordered_map<std::string, mpz_class> &masses,
                                        const std::vector<int> &frontier, const std::vector<int> &frontier_level,
                                        const std::vector<int> &levels) {
        auto w = level_masses(levels);
        for (int v : frontier) {
            // Its weight, if it has one, is in the mass of the group.
            const auto l = uint32_t(frontier_level[v]);
            w.weigh(l, 1, 1);
            w.fixed[l] = 0;
        }
        w.index();
        if (w.bits() > max_mass_bits / bdd.size())
            return {};
        std::vector<uint32_t> stamp(bdd.size(), 0);
        std::vector<mpz_class> value(bdd.size());
        uint32_t round = 0;
        mpz_class total = 0;
        for (const auto &[k, group_mass] : masses) {
            for (size_t i = 0; i < frontier.size(); ++i)
                w.fixed[frontier_level[frontier[i]]] = int8_t(k[i / 8] >> (i % 8) & 1);
            total += bdd_mass(bdd, f, w, stamp, value, ++round, budget) * group_mass;
        }
        return total;
    }

    // The sum over the groups of their size times the number of
    // assignments of the other levels of the BDD, with the frontier levels
    // fixed to the group's values. T must hold that count.
    template <typename T>
    mpz_class sum_groups(const Bdd &bdd, Bdd::Ref f,
                         const std::unordered_map<std::string, uint64_t> &groups,
                         const std::vector<int> &frontier, const std::vector<int> &frontier_level) {
        const uint32_t levels = bdd.levels();
        std::vector<int8_t> fixed(levels, -1);
        for (int v : frontier)
            fixed[frontier_level[v]] = 0;
        std::vector<uint32_t> open_below(levels + 1, 0); // open levels in [level, levels)
        for (uint32_t l = levels; l-- > 0;)
            open_below[l] = open_below[l + 1] + (fixed[l] < 0);
        std::vector<uint32_t> stamp(bdd.size(), 0);
        std::vector<T> value(bdd.size());
        uint32_t round = 0;
        // Models of the open levels in [level(r), levels).
        auto models = [&](auto &self, Bdd::Ref r) -> T {
            if (r <= Bdd::True)
                return T(r);
            if (stamp[r] == round)
                return value[r];
            budget.charge();
            const uint32_t l = bdd.level(r);
            auto child = [&](Bdd::Ref ch) -> T {
                return T(self(self, ch) << (open_below[l + 1] - open_below[bdd.level(ch)]));
            };
            const T result = fixed[l] >= 0 ? child(fixed[l] ? bdd.high(r) : bdd.low(r))
                                           : T(child(bdd.low(r)) + child(bdd.high(r)));
            stamp[r] = round;
            value[r] = result;
            return result;
        };
        // Each group starts a fresh traversal and contributes an exact
        // summand. The total work is independent of group iteration order.
        mpz_class total = 0;
        for (const auto &[k, size] : groups) {
            for (size_t i = 0; i < frontier.size(); ++i)
                fixed[frontier_level[frontier[i]]] = int8_t(k[i / 8] >> (i % 8) & 1);
            ++round;
            const T count = models(models, f) << (open_below[0] - open_below[bdd.level(f)]);
            if constexpr (std::is_same_v<T, uint64_t>)
                total += integer(count) * integer(size);
            else
                total += count * integer(size);
        }
        return total;
    }
};

} // namespace

std::optional<mpz_class> count_circuit(const Formula &formula, Budget &budget, std::string &detail,
                                       const CircuitLimits &limits, const Weights *weights) {
    Circuit c = recover_gates(formula, budget);
    detail = std::to_string(c.gates.size()) + " gates over " + std::to_string(c.leaves.size()) +
             " leaves, " + std::to_string(c.constraints.size()) + " constraints";
    // Mostly gates, and few enough leaves for the support bit sets. Few
    // leaves are cheap to count whatever the share of constraints.
    constexpr size_t few_leaves = 32;
    const bool mostly_gates = !c.gates.empty() && c.constraints.size() * 10 <= formula.clauses.size();
    if (c.leaves.size() > limits.max_leaves || !(mostly_gates || c.leaves.size() <= few_leaves))
        return {};
    // A weighted input that is declined here still has the weighted search.
    reorient_parities(c, budget, weights != nullptr);
    if (c.leaves.size() > few_leaves && !weights) {
        if (auto result = count_quadratic(c, budget, detail))
            return result;
    }
    CircuitCounter counter(c, budget, limits, weights);
    auto result = counter.count();
    if (weights)
        detail += ", weighted leaves " + std::to_string(counter.weighted_leaves()) + " gates " +
                  std::to_string(counter.weighted_gates()) + ", in bulk " + std::to_string(counter.bulks) +
                  " joint " + std::to_string(counter.joint_bulks);
    if (result)
        detail += ", components by BDD " + std::to_string(counter.by_bdd) + " by cut " +
                  std::to_string(counter.by_cut);
    return result;
}

std::optional<mpz_class> count_conditioned(const Formula &formula, Budget &budget,
                                           std::string &detail, CircuitLimits limits, const Weights *weights) {
    Formula residual;
    std::vector<int> pins;
    auto c = recover_conditioned(formula, residual, budget, weights ? &pins : nullptr);
    if (!c || c->gates.size() * 3 < formula.n || c->leaves.size() > limits.max_leaves ||
        c->constraints.size() * 5 > formula.clauses.size())
        return {};
    limits.total_nodes = std::min<uint64_t>(limits.total_nodes, 2000000);
    CircuitCounter counter(*c, budget, limits, weights);
    auto result = counter.count(true);
    if (result)
        detail = "conditioned gates " + std::to_string(c->gates.size()) + ", BDD " +
                 std::to_string(counter.by_bdd) + ", balanced cuts " + std::to_string(counter.by_cut);
    if (result && weights) {
        // A pinned variable is neither a leaf nor a gate.
        budget.charge(formula.n);
        for (unsigned v = 1; v <= formula.n; ++v)
            if (pins[v] && weights->weighted[v])
                *result *= pins[v] > 0 ? weights->pos[v] : weights->neg[v];
        detail += ", weighted leaves " + std::to_string(counter.weighted_leaves()) + " gates " +
                  std::to_string(counter.weighted_gates());
    }
    return result;
}

} // namespace GanakInt::circuit
