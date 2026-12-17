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
#include "bdd.hpp"
#include "disjoint_sets.hpp"
#include "gates.hpp"
#include "methods.hpp"

#include <bit>
#include <functional>
#include <map>
#include <memory>
#include <unordered_map>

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

public:
    unsigned by_bdd = 0, by_cut = 0;

    CircuitCounter(const Circuit &circuit, Budget &b, const CircuitLimits &bounds)
        : c(circuit), clauses(circuit.formula->clauses), budget(b), limits(bounds) {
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
    }

    std::optional<mpz_class> count() {
        DisjointSets sets(c.leaves.size());
        std::vector<bool> constrained(c.leaves.size());
        for (const auto &s : constraint_support) {
            int first = -1;
            for_bits(s, [&](uint32_t i) {
                constrained[i] = true;
                if (first < 0)
                    first = int(i);
                else
                    sets.join(i, unsigned(first));
            });
        }
        std::map<unsigned, std::vector<uint32_t>> parts; // root leaf -> constraints
        for (uint32_t k = 0; k < constraint.size(); ++k) {
            uint32_t first = 0;
            for_bits(constraint_support[k], [&](uint32_t i) { first = i; });
            parts[sets.find(first)].push_back(k);
        }
        mpz_class total = 1;
        for (bool x : constrained)
            if (!x)
                total <<= 1;
        for (const auto &[root, ks] : parts) {
            std::vector<uint32_t> leaves;
            for (uint32_t i = 0; i < c.leaves.size(); ++i)
                if (constrained[i] && sets.find(i) == root)
                    leaves.push_back(i);
            auto r = count_component(leaves, ks);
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
            return bdd.ite(in[j], table(g, in, j - 1, row | (uint64_t(1) << j)),
                           table(g, in, j - 1, row));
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
                std::sort(f.inputs.begin(), f.inputs.end(),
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
            std::sort(r.begin() + first, r.end(),
                      [&](int a, int b) { return variable_key(a) < variable_key(b); });
        }
        return r;
    }
    // Orders by support size, with ties broken the same under any renaming.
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

    // The BDD of the conjunction of the constraints ks over exactly the
    // given leaves. With `extra` clauses, also their conjunction, with an
    // order chosen for them.
    struct Block {
        std::vector<int> variables; // variable of each level
        std::unique_ptr<Bdd> bdd;
        Bdd::Ref root = Bdd::False, extra = Bdd::True;
        mpz_class models;
    };
    std::optional<Block> block_bdd(const std::vector<uint32_t> &leaves,
                                   const std::vector<uint32_t> &ks, const Clauses &extra = {},
                                   size_t node_limit = 0) {
        if (!node_limit)
            node_limit = limits.bdd_nodes;
        auto is_leaf = [&](int v) { return c.gate_of[v] < 0; };
        std::vector<uint32_t> sorted = ks;
        std::sort(sorted.begin(), sorted.end(),
                  [&](uint32_t a, uint32_t b) { return constraint_key(a) < constraint_key(b); });
        std::vector<int> rest;
        for (uint32_t i : leaves)
            rest.push_back(c.leaves[i]);
        std::vector<std::vector<int>> orders;
        if (extra.empty()) {
            orders.resize(1);
            std::vector<bool> seen(c.formula->n + 1);
            dfs_order(clause_variables(sorted), is_leaf, orders[0], seen);
            for (int v : rest)
                if (!seen[v])
                    orders[0].push_back(v);
        } else {
            std::vector<int> roots;
            for (const auto &cl : extra)
                for (int l : cl)
                    roots.push_back(var_of(l));
            orders = orders_below(roots, is_leaf, clause_variables(sorted), rest);
        }
        for (auto &order : orders) {
            Block block;
            block.variables = std::move(order);
            block.bdd = new_bdd(block.variables.size(), node_limit);
            Builder builder{c, *block.bdd, {}};
            for (uint32_t i = 0; i < block.variables.size(); ++i)
                builder.memo[block.variables[i]] = block.bdd->variable(i);
            for (const auto &cl : extra)
                block.extra = block.bdd->land(block.extra, builder.clause(cl));
            block.root = Bdd::True;
            for (uint32_t k : sorted)
                block.root = block.bdd->land(block.root, builder.clause(*constraint[k]));
            spend(*block.bdd);
            if (block.bdd->over())
                continue;
            block.models = block.bdd->count(block.root);
            return block;
        }
        return {};
    }

    std::optional<mpz_class> count_component(const std::vector<uint32_t> &leaves,
                                             const std::vector<uint32_t> &ks) {
        // A small BDD first, then cuts, then the full BDD budget.
        if (auto b = block_bdd(leaves, ks, {}, limits.bdd_nodes / 16)) {
            ++by_bdd;
            return b->models;
        }
        std::vector<uint32_t> sizes;
        for (uint32_t k : ks)
            sizes.push_back(popcount(constraint_support[k]));
        std::sort(sizes.rbegin(), sizes.rend());
        std::vector<uint32_t> distinct = sizes;
        distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
        // Cuts that fail must leave the full BDD its chance.
        reserved = limits.bdd_nodes;
        for (int t = 0; t < std::min(limits.cut_sizes, int(distinct.size())); ++t) {
            const size_t wide = std::count_if(sizes.begin(), sizes.end(),
                                              [&](uint32_t s) { return s >= distinct[t]; });
            if (wide >= ks.size())
                break;
            if (auto r = count_cut(leaves, ks, wide)) {
                ++by_cut;
                reserved = 0;
                return r;
            }
        }
        reserved = 0;
        if (auto b = block_bdd(leaves, ks)) {
            ++by_bdd;
            return b->models;
        }
        return {};
    }

    std::optional<mpz_class> count_cut(const std::vector<uint32_t> &leaves,
                                       const std::vector<uint32_t> &ks, size_t wide_count) {
        std::vector<uint32_t> order = ks;
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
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
        std::map<uint32_t, std::vector<uint32_t>> grouped;
        for (uint32_t i = 0; i < leaves.size(); ++i)
            grouped[sets.find(i)].push_back(leaves[i]);
        if (grouped.size() < 2)
            return {};
        struct LeafBlock {
            std::vector<uint32_t> leaves, constraints;
            mpz_class models;
            Bits mask;
        };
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
        const LeafBlock &Y = blocks[y];

        // Frontier: the maximal signals over X alone below the coupling
        // constraints.
        std::vector<int> frontier;
        {
            std::vector<bool> seen(c.formula->n + 1);
            std::vector<int> stack = clause_variables(wide);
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

        // X models that satisfy every coupling clause through literals over
        // X alone are counted in bulk. Only the others are enumerated.
        auto xb = block_bdd(x_leaves, x_constraints);
        if (!xb)
            return {};
        Bdd::Ref enumerate = xb->root;
        mpz_class bulk = 0;
        if (xb->models > limits.enumerated) {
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
            xb = block_bdd(x_leaves, x_constraints, x_only);
            if (!xb)
                return {};
            Bdd &bdd = *xb->bdd;
            const Bdd::Ref satisfied = bdd.land(xb->root, xb->extra);
            enumerate = bdd.land(xb->root, bdd.lnot(xb->extra));
            if (bdd.over() || bdd.count(enumerate) > limits.enumerated)
                return {};
            bulk = bdd.count(satisfied) * Y.models;
        }

        // A BDD over the frontier signals and the Y leaves of the coupling
        // and Y constraints.
        std::vector<bool> is_frontier(c.formula->n + 1);
        for (int v : frontier)
            is_frontier[v] = true;
        auto stop = [&](int v) { return is_frontier[v] || c.gate_of[v] < 0; };
        std::vector<int> y_leaves;
        for (uint32_t i : Y.leaves)
            y_leaves.push_back(c.leaves[i]);
        const auto orders = orders_below(clause_variables(wide), stop, clause_variables(Y.constraints),
                                         y_leaves, [&](int v) { return bool(is_frontier[v]); });
        std::unique_ptr<Bdd> coupling;
        std::vector<int> levels;
        Bdd::Ref f = Bdd::False;
        for (const auto &o : orders) {
            coupling = new_bdd(o.size(), limits.bdd_nodes);
            Builder builder{c, *coupling, {}};
            for (uint32_t i = 0; i < o.size(); ++i)
                builder.memo[o[i]] = coupling->variable(i);
            f = Bdd::True;
            for (uint32_t k : wide)
                f = coupling->land(f, builder.clause(*constraint[k]));
            for (uint32_t k : Y.constraints)
                f = coupling->land(f, builder.clause(*constraint[k]));
            spend(*coupling);
            if (!coupling->over()) {
                levels = o;
                break;
            }
        }
        if (levels.empty())
            return {};
        std::vector<int> frontier_level(c.formula->n + 1, -1);
        for (uint32_t i = 0; i < levels.size(); ++i)
            if (is_frontier[levels[i]])
                frontier_level[levels[i]] = int(i);

        // Gates below the frontier, inputs first.
        std::vector<int> cone;
        {
            std::vector<bool> in_cone(c.gates.size());
            std::vector<int> stack(frontier.begin(), frontier.end());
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

        // Enumerate the X models 64 at a time and group them by frontier
        // values, one bit per frontier signal.
        std::unordered_map<std::string, uint64_t> groups;
        std::vector<uint64_t> values(c.formula->n + 1, 0);
        uint32_t batch = 0;
        std::string key((frontier.size() + 7) / 8, '\0');
        const uint64_t max_groups = limits.group_bytes / (key.size() + 64);
        auto flush = [&]() {
            budget.charge(cone.size() + batch * frontier.size());
            for (int g : cone)
                values[c.gates[g].output] = c.gates[g].evaluate(values);
            for (uint32_t b = 0; b < batch; ++b) {
                std::fill(key.begin(), key.end(), '\0');
                for (size_t i = 0; i < frontier.size(); ++i)
                    key[i / 8] = char(key[i / 8] | (values[frontier[i]] >> b & 1) << (i % 8));
                ++groups[key];
            }
            for (int v : xb->variables)
                values[v] = 0;
            batch = 0;
            return groups.size() <= max_groups;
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
        if (double(groups.size()) * double(coupling->size()) > double(limits.sum_work))
            return {};
        uint32_t y_levels = 0;
        for (int v : levels)
            y_levels += !is_frontier[v];
        return bulk + (y_levels < 63
                           ? sum_groups<uint64_t>(*coupling, f, groups, frontier, frontier_level)
                           : sum_groups<mpz_class>(*coupling, f, groups, frontier, frontier_level));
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
        mpz_class total = 0, count;
        for (const auto &[k, size] : groups) {
            for (size_t i = 0; i < frontier.size(); ++i)
                fixed[frontier_level[frontier[i]]] = int8_t(k[i / 8] >> (i % 8) & 1);
            ++round;
            count = T(models(models, f) << (open_below[0] - open_below[bdd.level(f)]));
            mpz_addmul_ui(total.get_mpz_t(), count.get_mpz_t(), static_cast<unsigned long>(size));
        }
        return total;
    }
};

} // namespace

std::optional<mpz_class> count_circuit(const Formula &formula, Budget &budget, std::string &detail,
                                       const CircuitLimits &limits) {
    Circuit c = recover_gates(formula, budget);
    detail = std::to_string(c.gates.size()) + " gates over " + std::to_string(c.leaves.size()) +
             " leaves, " + std::to_string(c.constraints.size()) + " constraints";
    // Mostly gates, and few enough leaves for the support bit sets. Few
    // leaves are cheap to count whatever the share of constraints.
    constexpr size_t few_leaves = 32;
    const bool mostly_gates = !c.gates.empty() && c.constraints.size() * 10 <= formula.clauses.size();
    if (c.leaves.size() > limits.max_leaves || !(mostly_gates || c.leaves.size() <= few_leaves))
        return {};
    reorient_parities(c, budget);
    CircuitCounter counter(c, budget, limits);
    auto result = counter.count();
    if (result)
        detail += ", components by BDD " + std::to_string(counter.by_bdd) + " by cut " +
                  std::to_string(counter.by_cut);
    return result;
}

} // namespace GanakInt::circuit
