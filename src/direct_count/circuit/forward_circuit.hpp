// SPDX-License-Identifier: MIT

// What the provers for circuits on all values of their inputs share (forward_proof.cpp, join_proof.cpp): finding the gates,
// and splitting into parts.

#pragma once
#include "../count_proof/problem.hpp"
#include "binary_clauses.hpp"
#include "forward_proof.hpp"
#include "truth_table.hpp"

#include <bit>
#include <cassert>
#include <functional>
#include <map>
#include <numeric>

namespace GanakInt::circuit::forward {

using count_proof::Problem;
using count_proof::word;
// The checker compares the whole truth table of a gate with its clauses.
constexpr unsigned max_parity = 6;

struct Decline {};

struct Gate {
    int out = 0;       // an AND's output, 0 for a parity equation
    Clause args;       // an AND's inputs, the variables of a parity equation
    bool rhs = false;
    std::vector<uint32_t> help; // for an AND: the long clause, then one for each input
    Clauses cubes = {}; // if any: the output is their OR, and args are the variables
};

struct Circuit {
    const Problem &p;
    Budget &budget;
    size_t size;
    std::vector<Gate> gates;
    std::vector<std::pair<int, unsigned>> order; // variable, its gate
    std::vector<int> leaves;
    std::vector<unsigned> tests;

    // If given, these are inputs, and others only if no clauses define them. Otherwise only ANDs and parities are gates.
    const Projection *inputs;
    size_t limit;

    Circuit(const Problem &q, Budget &b, const Projection *in, size_t most)
        : p(q), budget(b), size(size_t(q.vars.back()) + 1), inputs(in), limit(most) {}

    void recover(bool paired_constants = false) {
        BinaryClauses pairs;
        std::map<Clause, std::map<unsigned, unsigned>> points;
        for (unsigned i = 0; i < p.rows.size(); ++i)
            if (p.rows[i].size() == 2) pairs.emplace(pair_key(p.rows[i][0], p.rows[i][1]), i);
        size_t entries = 0;
        for (unsigned i = 0; i < p.rows.size(); ++i) {
            const Clause &c = p.rows[i];
            budget.charge(c.size() * c.size() + 1);
            Clause sorted = c;
            std::sort(sorted.begin(), sorted.end(), [](int a, int b) { return var_of(a) < var_of(b); });
            if (std::adjacent_find(sorted.begin(), sorted.end(),
                                   [](int a, int b) { return var_of(a) == var_of(b); }) != sorted.end())
                continue;
            // (y or x) and (y or -x) prove -y = x and -x. Keep x
            // as an input so that no helper clause has an unknown wire.
            if (paired_constants && c.size() == 2)
                for (unsigned j = 0; j < 2; ++j) {
                    const int x = c[j], y = c[1 - j];
                    if (x < 0) continue;
                    auto it = pairs.find(pair_key(-x, y));
                    if (it != pairs.end()) gates.push_back({-y, {x, -x}, false, {i, it->second}});
                }
            if (c.size() > 2)
                for (int x : c) {
                    Gate g{x, {}, false, {i}};
                    if (!prove_and(pairs, c, x, g.args, g.help)) continue;
                    entries += g.help.size();
                    if (entries > 2000000) throw Decline{};
                    gates.push_back(std::move(g));
                }
            if (c.size() < 2 || c.size() > max_parity) continue;
            const auto point = forbidden_point(sorted);
            points[sorted].emplace(*point, i);
        }
        for (const auto &[scope, rows] : points)
            for (int odd : {0, 1}) {
                Gate g{0, scope, !odd, {}};
                for (auto [bits, i] : rows)
                    if ((std::popcount(bits) & 1) == odd) g.help.push_back(i);
                if (g.help.size() == size_t(1) << (scope.size() - 1)) gates.push_back(std::move(g));
            }
    }

    // A gate may be evaluated with only these wires available, even
    // when other known variables are outside the cone being counted.
    void cover(const Gate &g, int output, std::vector<char> &covered) const {
#ifndef NDEBUG
        auto in_scope = [&](int l) {
            return var_of(l) == output || std::any_of(g.args.begin(), g.args.end(),
                [&](int a) { return var_of(a) == var_of(l); });
        };
        for (auto i : g.help)
            assert(std::all_of(p.rows[i].begin(), p.rows[i].end(), in_scope));
#else
        (void)output;
#endif
        for (auto i : g.help) covered[i] = 1;
    }

    // When requested, prefer seeds that are neither directed outputs
    // nor endpoints of an equivalence. The choice only affects coverage.
    void orient(bool prefer_sources = false, bool allow_tables = true) {
        std::vector<std::vector<unsigned>> use(size);
        std::vector<int> missing, unknown;
        std::vector<char> known(size), candidate(size), covered(p.rows.size());
        for (unsigned j = 0; j < gates.size(); ++j) {
            const Gate &g = gates[j];
            if (g.out) candidate[var_of(g.out)] = 2;
            int id = 0;
            missing.push_back(int(g.args.size()) - !g.out);
            for (int x : g.args) {
                use[var_of(x)].push_back(j);
                if (!g.out) {
                    if (g.args.size() == 2) candidate[x] = 2;
                    else if (!candidate[x]) candidate[x] = 1;
                    id ^= x;
                }
            }
            unknown.push_back(id);
            budget.charge(g.args.size() + 1);
        }
        std::vector<int> queue;
        auto leaf = [&](int x) {
            if (leaves.size() >= limit) throw Decline{};
            leaves.push_back(x);
            known[x] = 1;
            queue.push_back(x);
        };
        for (int x : p.vars)
            if (inputs ? (*inputs)[size_t(x)] != 0 : !candidate[x]) leaf(x);
        const bool tables = inputs && allow_tables;
        std::vector<std::vector<unsigned>> rows(tables ? size : 0);
        std::vector<unsigned> open(p.rows.size()); // variables that are not known
        std::vector<int> changed; // they may have a definition now
        if (tables)
            for (unsigned i = 0; i < p.rows.size(); ++i)
                for (int l : p.rows[i]) {
                    rows[var_of(l)].push_back(i);
                    ++open[i];
                }
        for (size_t head = 0; queue.size() < p.vars.size() || head < queue.size();) {
            if (head == queue.size()) {
                if (tables && table_gates(rows, open, known, changed, covered, queue)) continue;
                int best = 0;
                for (int x : p.vars) {
                    if (known[x]) continue;
                    const bool rank = prefer_sources && candidate[x] != candidate[best];
                    if (!best || (rank ? candidate[x] < candidate[best] : use[x].size() > use[best].size()))
                        best = x;
                }
                budget.charge(p.vars.size());
                leaf(best);
            }
            const int x = queue[head++];
            budget.charge(use[x].size() + 1);
            if (tables)
                for (unsigned i : rows[x])
                    if (--open[i] == 1)
                        for (int l : p.rows[i])
                            if (!known[var_of(l)]) changed.push_back(var_of(l));
            for (unsigned j : use[x]) {
                const Gate &g = gates[j];
                if (!g.out) unknown[j] ^= x;
                if (--missing[j]) continue;
                const int v = g.out ? var_of(g.out) : unknown[j];
                if (known[v]) continue;
                known[v] = 1;
                queue.push_back(v);
                order.emplace_back(v, j);
                cover(g, v, covered);
            }
        }
        for (unsigned i = 0; i < covered.size(); ++i)
            if (!covered[i]) tests.push_back(i);
    }

    // Clauses out of `ready` that give x exactly one value, and its function. Others are constraints on it. In a definition,
    // a clause clashes with those with the other sign of x also in another variable.
    std::optional<FunctionTable> definition(int x, const std::vector<uint32_t> &ready, std::vector<uint32_t> &used) const {
        used = ready;
        if (auto t = table_definition(p.rows, x, used, budget)) return t;
        for (uint32_t i : ready) {
            std::vector<uint32_t> from{i};
            for (uint32_t j : ready) {
                unsigned clashes = 0;
                for (int l : p.rows[i]) clashes += std::count(p.rows[j].begin(), p.rows[j].end(), -l);
                const bool other = std::any_of(p.rows[i].begin(), p.rows[i].end(), [&](int l) {
                    return var_of(l) == x && std::find(p.rows[j].begin(), p.rows[j].end(), -l) != p.rows[j].end(); });
                if (other && clashes > 1) from.push_back(j);
                budget.charge(p.rows[i].size());
            }
            const Clause scope = inputs_of(p.rows, 0, from);
            used.clear();
            for (uint32_t k : ready)
                if (std::all_of(p.rows[k].begin(), p.rows[k].end(),
                                [&](int l) { return std::binary_search(scope.begin(), scope.end(), var_of(l)); }))
                    used.push_back(k);
            if (auto t = table_definition(p.rows, x, used, budget)) return t;
        }
        return {};
    }

    // Variables with exactly one value by clauses in which all others are known.
    bool table_gates(const std::vector<std::vector<unsigned>> &rows, const std::vector<unsigned> &open, std::vector<char> &known,
                     std::vector<int> &changed, std::vector<char> &covered, std::vector<int> &queue) {
        const size_t before = queue.size();
        std::sort(changed.begin(), changed.end());
        changed.erase(std::unique(changed.begin(), changed.end()), changed.end());
        for (int x : changed) {
            if (known[x]) continue;
            Gate g{x, {}, false, {}};
            std::vector<uint32_t> ready;
            for (unsigned i : rows[x])
                if (open[i] == 1) ready.push_back(i);
            auto table = definition(x, ready, g.help);
            if (!table) continue;
            g.args = std::move(table->inputs);
            cover(g, x, covered);
            for (unsigned i : g.help) {
                if (std::find(p.rows[i].begin(), p.rows[i].end(), x) == p.rows[i].end()) continue;
                Clause cube;
                for (int l : p.rows[i])
                    if (l != x) cube.push_back(-l);
                g.cubes.push_back(std::move(cube));
            }
            known[x] = 1;
            queue.push_back(x);
            order.emplace_back(x, unsigned(gates.size()));
            gates.push_back(std::move(g));
        }
        changed.clear();
        return queue.size() > before;
    }

    struct Op {
        int kind; // 1 input, 2 gate, 3 test
        int var;
        unsigned id;
    };
    void write(const std::vector<Op> &ops, std::string &out) const {
        for (const Op &op : ops) {
            word(out, op.kind);
            if (op.kind == 3) {
                word(out, op.id);
                continue;
            }
            word(out, op.var);
            if (op.kind == 1) continue;
            const Gate &g = gates[op.id];
            if (!g.cubes.empty()) {
                out += "0 ";
                word(out, g.cubes.size());
                for (const Clause &cube : g.cubes) {
                    word(out, cube.size());
                    for (int l : cube) count_proof::literal_form(out, l);
                }
                word(out, g.help.size());
                for (auto i : g.help) word(out, i);
                continue;
            }
            out += g.out < 0 ? "1 1 " : "0 1 ";
            if (g.out) {
                word(out, g.args.size());
                for (int l : g.args) count_proof::literal_form(out, l);
            } else {
                out += g.rhs ? "1 1 " : "1 0 ";
                for (int v : g.args)
                    if (v != op.var) word(out, v);
                out += "0 ";
            }
            word(out, g.help.size());
            for (auto i : g.help) word(out, i);
        }
        out += "0\n";
    }

    // Gates that no test needs, each after those that read it.
    std::vector<int> unused() const {
        std::vector<char> live(size);
        for (unsigned i : tests)
            for (int l : p.rows[i]) live[var_of(l)] = 1;
        std::vector<int> r;
        for (size_t k = order.size(); k--;) {
            const auto [v, j] = order[k];
            if (!live[v])
                r.push_back(v);
            else
                for (int x : gates[j].args) live[var_of(x)] = 1;
        }
        return r;
    }
};

struct Prover {
    Budget &budget;
    const Projection *inputs;
    size_t max_leaves;
    // Counts a circuit in which every gate is needed, and writes the line for it.
    std::function<mpz_class(const Circuit &, std::string &)> count;
    std::string out;
    std::string summary;

    mpz_class part(const Problem &p) {
        Circuit c(p, budget, inputs, max_leaves);
        c.recover();
        c.orient();
        if (const auto dead = c.unused(); !dead.empty()) {
            out += "g ";
            std::vector<char> gone(c.size);
            for (int v : dead) {
                word(out, v);
                gone[v] = 1;
            }
            out += "0\n";
            Problem q;
            for (int v : p.vars)
                if (!gone[v]) q.vars.push_back(v);
            for (const Clause &r : p.rows)
                if (std::none_of(r.begin(), r.end(), [&](int l) { return gone[var_of(l)]; })) q.rows.push_back(r);
            return solve(q);
        }
        summary += " (inputs " + std::to_string(c.leaves.size()) + " gates " + std::to_string(c.order.size()) +
                   " tests " + std::to_string(c.tests.size()) + ")";
        return count(c, out);
    }

    mpz_class solve(const Problem &p) {
        unsigned free = 0;
        const auto parts = count_proof::components(p, free, budget);
        mpz_class r = mpz_class(1) << free;
        for (const Problem &q : parts) {
            count_proof::part(q, out);
            r *= part(q);
        }
        out += "t\n";
        return r;
    }

    std::optional<CountProof> prove(const Formula &f, const char *name, std::string &detail) {
        detail = name;
        if (f.n > 60000 || f.clauses.size() > 250000) return {};
        try {
            Problem p;
            p.vars.resize(f.n);
            std::iota(p.vars.begin(), p.vars.end(), 1);
            p.rows = f.clauses;
            mpz_class total = 0;
            if (count_proof::propagate(p, out, budget))
                total = solve(p);
            else
                out += "f\n";
            detail += summary;
            return CountProof{total, count_proof::keep_all(f.clauses.size()) + out};
        } catch (const Decline &) {
            detail += " not a circuit with few inputs";
        } catch (const OutOfBudget &) {
            detail += " work limit";
        }
        return {};
    }
};

} // namespace GanakInt::circuit::forward
