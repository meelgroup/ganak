// SPDX-License-Identifier: MIT
#pragma once

// A wide conjunction of implications can give an explicit function for
// each of many hidden inputs. Test the resulting restriction by checking
// the complete circuit, including every condition outside that conjunction.
#include "copy_witness.hpp"

#include <cadical.hpp>
#include <limits>
#include <set>

namespace GanakInt::circuit::completion::cofactor {

// Recover only conjunctions and signed aliases. Check a long row from
// just those outputs with enough incident binary rows for its definition.
inline bool recover(forward::Circuit &c, Projection &source, const Projection &visible) {
    auto &b = c.budget;
    const auto &rows = c.p.rows;
    const int n = int(c.size) - 1;
    b.charge(5 * n + 3 * rows.size());
    BinaryClauses pairs;
    Clause degree(2 * n + 1);
    for (unsigned i = 0; i < rows.size(); ++i)
        if (rows[i].size() == 2) {
            const int x = rows[i][0], y = rows[i][1];
            pairs.emplace(pair_key(x, y), i);
            ++degree[n + x];
            ++degree[n + y];
        }
    size_t entries = 0;
    for (unsigned i = 0; i < rows.size(); ++i) {
        const auto &row = rows[i];
        if (row.size() < 2) continue;
        if (row.size() == 2) {
            const int x = row[0], y = row[1];
            if (x < 0) continue;
            auto it = pairs.find(pair_key(-x, -y));
            if (it != pairs.end()) c.gates.push_back({0, {x, var_of(y)}, y > 0, {i, it->second}});
            continue;
        }
        b.charge(row.size());
        const size_t before = c.gates.size();
        for (int l : row) {
            if (visible[var_of(l)] || degree[n - l] + 1 < int(row.size())) continue;
            forward::Gate g{l, {}, false, {i}};
            b.charge(row.size());
            if (!prove_and(pairs, row, l, g.args, g.help)) continue;
            if ((entries += g.help.size()) > 2'000'000) return false;
            source[var_of(l)] = 0;
            c.gates.push_back(std::move(g));
        }
        if (before == c.gates.size()) return false;
    }
    // Start from every plausible primary input. A pair of aliases
    // needs just one, but visible variables must always stay inputs.
    for (const auto &g : c.gates)
        if (!g.out) {
            int x = g.args[0], y = g.args[1];
            if (source[x] && !visible[x]) source[x] = 0;
            else if (!visible[y]) source[y] = 0;
        }
    c.orient(true, false);
    for (unsigned i : c.tests)
        if (rows[i].size() != 1) return false;
    return !c.tests.empty();
}

// Signed references. The first n nodes are inputs, then a constant true,
// then hash-consed ANDs. Every AND references only earlier nodes.
struct Graph {
    const int one;
    Budget &b;
    Clauses nodes;
    std::map<Clause, int> intern;

    Graph(int n, Budget &budget) : one(n + 1), b(budget), nodes(n + 2) {}

    int land(Clause args) {
        b.charge(2 + args.size() * (4 + std::bit_width(args.size())));
        std::sort(args.begin(), args.end(), [](int x, int y) { return var_of(x) < var_of(y); });
        unsigned j = 0;
        for (int l : args) {
            if (l == -one || (j && args[j - 1] == -l)) return -one;
            if (l == one || (j && args[j - 1] == l)) continue;
            args[j++] = l;
        }
        if (!j) return one;
        if (j == 1) return args.front();
        args.resize(j);
        auto [it, added] = intern.emplace(args, int(nodes.size()));
        if (added) {
            if (nodes.size() >= 262144) throw forward::Decline{};
            nodes.push_back(std::move(args));
        }
        return it->second;
    }

    // Unit tests on hidden inputs can fix them immediately. Values
    // of gate outputs are overwritten in order before their first use.
    int circuit(const forward::Circuit &c, const Projection &visible) {
        Clause image(c.size);
        std::iota(image.begin(), image.end(), 0);
        const auto &rows = c.p.rows;
        for (unsigned i : c.tests) {
            const int l = rows[i].front();
            if (!visible[var_of(l)]) image[var_of(l)] = l > 0 ? one : -one;
        }
        for (auto [x, j] : c.order) {
            const auto &g = c.gates[j];
            if (!g.cubes.empty()) throw forward::Decline{};
            if (!g.out) {
                const int y = g.args[0] == x ? g.args[1] : g.args[0];
                image[x] = g.rhs ? -image[y] : image[y];
            } else {
                Clause args;
                for (int l : g.args) args.push_back(copies::rename(l, image));
                image[x] = land(std::move(args));
                if (g.out < 0) image[x] = -image[x];
            }
        }
        Clause tests;
        for (unsigned i : c.tests) tests.push_back(copies::rename(rows[i].front(), image));
        return land(std::move(tests));
    }

    void compose(Clause &image, const Clause &order) {
        for (int v : order) {
            Clause args;
            for (int l : nodes[v]) args.push_back(copies::rename(l, image));
            image[v] = land(std::move(args));
        }
    }

    Projection live(const Clause &targets) {
        b.charge(3 * nodes.size());
        Projection needed(nodes.size());
        for (int l : targets) needed[var_of(l)] = 1;
        for (int x = int(nodes.size()) - 1; x > one; --x)
            if (needed[x]) {
                b.charge(nodes[x].size());
                for (int l : nodes[x]) needed[var_of(l)] = 1;
            }
        return needed;
    }

    // In a conjunction, !(x & f) and !(!x & !f) suggest x := !f.
    // These are simultaneous substitutions of the ORIGINAL functions.
    // Any hidden inputs still in those functions are fresh parameters,
    // even if two suggestions refer to one another.
    int substitute(int root, const Projection &visible) {
        const auto used = live({root});
        auto hidden = [&](int l) { return var_of(l) < one && !visible[var_of(l)]; };
        Clause order;
        int best = 0;
        size_t score = 0;
        for (int x = one + 1; x < int(nodes.size()); ++x) {
            if (!used[x]) continue;
            order.push_back(x);
            if (nodes[x].size() <= score) continue;
            std::set<uint64_t> pairs;
            size_t rank = 0;
            b.charge(4 * nodes[x].size());
            for (int l : nodes[x]) {
                if (l > 0 || nodes[-l].size() != 2) continue;
                const int y = nodes[-l][0], z = nodes[-l][1];
                if (!hidden(y) && !hidden(z)) continue;
                if (pairs.contains(pair_key(-y, -z))) rank += 2;
                pairs.insert(pair_key(y, z));
            }
            if (rank > score) {
                best = x;
                score = rank;
            }
        }
        if (!best) return root;
        Clause image(nodes.size());
        std::iota(image.begin(), image.end(), 0);
        for (int l : nodes[best]) {
            if (hidden(l)) {
                image[var_of(l)] = l > 0 ? one : -one;
                continue;
            }
            if (l > 0 || nodes[-l].size() != 2) continue;
            int x = nodes[-l][0], y = nodes[-l][1];
            if (hidden(y)) std::swap(x, y);
            if (hidden(x)) image[var_of(x)] = x > 0 ? -y : y;
        }
        compose(image, order);
        return copies::rename(root, image);
    }

    // Rebuild only the nodes that can change between parameter choices.
    Clause expand(int top, const Projection &visible, const Limits &limits) {
        const auto used = live({top});
        Projection changed(nodes.size());
        Clause hidden, order, image(nodes.size());
        std::iota(image.begin(), image.end(), 0);
        for (int x = 1; x < one; ++x)
            if (used[x] && !visible[x]) {
                hidden.push_back(x);
                changed[x] = 1;
            }
        if (hidden.size() > limits.hidden || hidden.size() >= std::numeric_limits<unsigned>::digits) return {};
        b.charge(1u << hidden.size());
        for (int x = one + 1; x < int(nodes.size()); ++x) {
            if (!used[x]) continue;
            b.charge(nodes[x].size());
            if (std::any_of(nodes[x].begin(), nodes[x].end(), [&](int l) { return changed[var_of(l)]; })) {
                changed[x] = 1;
                order.push_back(x);
            }
        }
        Clause goals;
        for (unsigned mask = 0; mask < (1u << hidden.size()); ++mask) {
            for (unsigned i = 0; i < hidden.size(); ++i) image[hidden[i]] = (mask >> i) & 1 ? one : -one;
            compose(image, order);
            goals.push_back(copies::rename(top, image));
        }
        return goals;
    }

    // Ask whether all proposed witnesses can fail together.
    bool covered(const Clause &goals, Search &s) {
        if (goals.empty()) return false;
        const auto used = live(goals);
        Clause name(nodes.size());
        int count = 0;
        Extension ext;
        ext.fixed.push_back(0);
        for (int x = 1; x < int(nodes.size()); ++x) {
            if (!used[x]) continue;
            name[x] = ++count;
            if (x < one) {
                ext.fixed.push_back(1);
                continue;
            }
            b.charge(1 + nodes[x].size());
            auto &args = ext.definitions.emplace_back();
            for (int l : nodes[x]) args.push_back(copies::rename(l, name));
        }
        for (int l : goals) ext.test.push_back(copies::rename(l, name));
        return check_extension(ext, s, [&](auto &sat) { return refute(sat, goals, name, s); });
    }

    bool refute(CaDiCaL::Solver &sat, const Clause &goals, const Clause &name, Search &s) {
        // If a negative goal fails, its AND must hold. Each negative
        // input of that AND then names a failed conjunction. For two
        // wide ones, first learn easy units from the larger. Partition
        // the smaller failure into cases, requiring UNSAT for every one.
        int small = 0, large = 0;
        for (int g : goals)
            if (g < 0)
                for (int l : nodes[-g]) {
                    if (l > 0 || -l <= one || nodes[-l].size() < s.limits.split_width) continue;
                    if (!small || nodes[-l].size() < nodes[small].size()) small = -l;
                    if (!large || nodes[-l].size() > nodes[large].size()) large = -l;
                }
        if (small == large) return s.solve(sat) == 20;
        for (int v : {large, small})
            for (int l : nodes[v]) sat.freeze(var_of(copies::rename(l, name)));
        for (int v : {large, small})
            for (int l : nodes[v]) {
                b.charge();
                const int y = copies::rename(l, name);
                if (sat.fixed(y) > 0) continue;
                sat.reset_assumptions();
                sat.assume(-y);
                const int status = s.solve(sat, v == large ? s.limits.probe_conflicts : s.limits.case_conflicts);
                if (status == 20) sat.clause(y);
                else if (status == 10 || v == small) return false;
            }
        return true;
    }
};

inline bool prove(int n, const count_proof::Problem &p, const Projection &visible, Search &s,
                  std::string &detail) {
    auto &b = s.budget;
    detail = "unrecognized wide circuit";
    try {
        Projection source(n + 1, 1);
        source[0] = 0;
        forward::Circuit c(p, b, &source, n);
        if (!recover(c, source, visible)) return false;
        Graph graph(n, b);
        int root = graph.circuit(c, visible);
        auto goals = graph.expand(graph.substitute(root, visible), visible, s.limits);
        detail = "unproved cofactor cover";
        if (!graph.covered(goals, s)) return false;
        detail = "cofactor cover, choices " + std::to_string(goals.size());
        return true;
    } catch (const forward::Decline &) {
        return false;
    }
}

} // namespace GanakInt::circuit::completion::cofactor
