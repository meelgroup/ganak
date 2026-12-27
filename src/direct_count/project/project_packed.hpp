// SPDX-License-Identifier: MIT
#pragma once
#include "project_order.hpp"
#include <utility>

namespace GanakInt::project_enum {

// One projection per bit. A lane can leave this solver in three ways:
// a propagation conflict, a checked extension, or unresolved for exact fallback.
class Packed {
    using Mask = uint64_t;
    OrderedResidual ordered;
    static constexpr Mask all = UINT64_MAX;
    static constexpr uint32_t binary = UINT32_MAX;
    struct Clause {
        uint32_t a, b, c;
    };
    struct Step {
        uint32_t rule;
        bool equivalence;
    };

    const Rows &rows;
    const std::vector<Threshold> &rules;
    circuit::Budget &work;

    // forced[l] is the set of lanes where propagation proved literal l.
    // root holds projections' common facts before any shown bits are fixed.
    std::vector<Mask> forced, root;
    Mask root_conflict = 0;
    std::vector<Clause> short_rows;
    std::vector<uint32_t> other; // Length-prefixed rows.

    // For a witness, group clauses by their largest variable. An earlier
    // value is never changed while the assignment is being constructed.
    std::vector<uint32_t> order, boundaries;
    std::vector<uint8_t> prefer_true;
    std::vector<Mask> assignment;
    uint64_t witness_cost = 0;

    // A gate whose inputs are fixed can run once. Others run on every
    // sweep and must also be checked against the candidate witness.
    std::vector<Step> once, repeat;
    uint64_t once_cost = 0, repeat_cost = 0;
    std::vector<Mask> scratch;
    std::optional<std::vector<uint32_t>> planned_show;

    static uint64_t gate_cost(const Threshold &g) { return 4ULL * g.inputs.size() + 1; }

    void plan(const std::vector<uint32_t> &show) {
        if (planned_show && *planned_show == show)
            return;
        planned_show.reset();
        once.clear();
        repeat.clear();
        once_cost = repeat_cost = 0;
        std::vector<uint8_t> known(root.size() / 2);
        for (size_t v = 0; v < known.size(); ++v)
            known[v] = (root[2 * v] | root[2 * v + 1]) == all;
        for (auto v : show)
            known[v] = true;
        for (uint32_t i = 0; i < rules.size(); ++i) {
            const auto &g = rules[i];
            work.charge(gate_cost(g));
            bool complete = true, fixed = true;
            unsigned hits = 0;
            for (auto l : g.inputs) {
                complete &= known[l / 2];
                fixed &= bool(root[l] | root[l ^ 1]);
                hits += bool(root[l]);
            }
            const bool pair = complete && i + 1 < rules.size() && complementary(g, rules[i + 1]);
            // Skip a rule only if its root inputs and required head are
            // already established in all lanes.
            const bool satisfied = hits >= g.k ? root[g.target] == all : !pair || root[g.target ^ 1] == all;
            if (!(fixed && satisfied)) {
                if (complete) {
                    once.push_back({i, pair});
                    once_cost += gate_cost(g);
                } else {
                    repeat.push_back({i, false});
                    repeat_cost += gate_cost(g);
                }
            }
            if (pair) {
                known[g.target / 2] = true;
                ++i;
            }
        }
        ordered.prepare(rows, rules, root, std::move(known), once, repeat, witness_cost + repeat_cost, work);
        planned_show = show;
    }

    // Population count across 64 lanes. Each triple emits parity at this
    // bit and majority at the next bit. Compare from least significant bit
    // upward: with k odd, equality of the high parts also needs an odd sum.
    template <class Value> Mask fires(const Threshold &g, Value value) {
        size_t n = 0;
        for (auto l : g.inputs)
            scratch[n++] = value(l);
        Mask pass = all;
        auto k = g.k;
        while (n) {
            size_t next = 0;
            Mask bit = scratch[0];
            for (size_t i = 1; i < n; i += 2) {
                const Mask x = scratch[i], y = i + 1 < n ? scratch[i + 1] : 0;
                scratch[next++] = (x & y) | ((x ^ y) & bit);
                bit ^= x ^ y;
            }
            pass = (k & 1) ? pass & bit : pass | bit;
            k >>= 1;
            n = next;
        }
        return k ? 0 : pass;
    }

    Mask propagate_rules(const std::vector<Step> &steps, uint64_t cost) {
        work.charge(cost);
        Mask bad = 0;
        for (auto [i, pair] : steps) {
            const auto &g = rules[i];
            const Mask pass = fires(g, [&](auto l) { return forced[l]; });
            forced[g.target] |= pass;
            if (pair)
                forced[g.target ^ 1] |= ~pass;
            bad |= forced[g.target] & forced[g.target ^ 1];
        }
        return bad;
    }

    Mask sweep(bool reverse) {
        work.charge(3ULL * short_rows.size() + 2ULL * other.size());
        Mask bad = 0;
        for (size_t j = 0; j < short_rows.size(); ++j) {
            const auto [a, b, c] = short_rows[reverse ? short_rows.size() - 1 - j : j];
            const Mask fa = forced[a ^ 1], fb = forced[b ^ 1];
            if (c == binary) {
                bad |= fa & fb;
                forced[a] |= fb;
                forced[b] |= fa;
            } else {
                const Mask fc = forced[c ^ 1];
                bad |= fa & fb & fc;
                forced[a] |= fb & fc;
                forced[b] |= fc & fa;
                forced[c] |= fa & fb;
            }
        }
        // Lanes with zero non-false literals conflict. Lanes with one can
        // propagate the sole remaining literal.
        for (size_t i = 0; i < other.size();) {
            const size_t stop = i + 1 + other[i];
            ++i;
            Mask zero = all, one = 0;
            for (size_t j = i; j < stop; ++j) {
                const Mask f = forced[other[j] ^ 1];
                one = (one & f) | (zero & ~f);
                zero &= f;
            }
            bad |= zero;
            if (one)
                for (size_t j = i; j < stop; ++j)
                    forced[other[j]] |= one & ~forced[other[j] ^ 1];
            i = stop;
        }
        return bad | propagate_rules(repeat, repeat_cost);
    }

    void index_rows(uint32_t n) {
        boundaries.assign(n + 1, 0);
        prefer_true.assign(n, 0);
        assignment.resize(n);
        order.resize(rows.size());
        // Counting sort by largest variable.
        for (uint32_t i = 0; i < rows.size(); ++i) {
            const auto &row = rows[i];
            if (row.empty()) {
                root_conflict = all;
                return;
            }
            uint32_t top = 0;
            for (auto l : row)
                top = std::max(top, l.var());
            ++boundaries[top];
            for (auto l : row)
                if (l.var() < top)
                    prefer_true[l.var()] = !l.sign();
            witness_cost += 1 + row.size();
        }
        witness_cost += n;
        work.charge(3 * witness_cost);
        uint32_t pos = 0;
        for (auto &x : boundaries) {
            pos += x;
            x = pos;
        }
        for (uint32_t i = 0; i < rows.size(); ++i) {
            uint32_t top = 0;
            for (auto l : rows[i])
                top = std::max(top, l.var());
            order[--boundaries[top]] = i;
        }
    }

    Mask value(uint32_t l) const { return (l & 1) ? ~assignment[l / 2] : assignment[l / 2]; }

    Mask witness(Mask live) {
        work.charge(witness_cost);
        for (uint32_t v = 0; v < assignment.size(); ++v) {
            Mask need[2] = {forced[2 * v], forced[2 * v + 1]};
            for (uint32_t k = boundaries[v]; k < boundaries[v + 1]; ++k) {
                unsigned signs = 0;
                Mask must = live;
                for (auto l : rows[order[k]]) {
                    if (l.var() == v)
                        signs |= 1U << l.sign();
                    else
                        must &= ~value(l.toInt());
                }
                // Both signs of v make this clause a tautology.
                if (signs == 1)
                    need[0] |= must;
                if (signs == 2)
                    need[1] |= must;
            }
            live &= ~(need[0] & need[1]);
            if (!live)
                return 0;
            assignment[v] = prefer_true[v] ? ~need[1] : need[0];
        }
        work.charge(repeat_cost);
        for (auto step : repeat) {
            const auto &g = rules[step.rule];
            live &= ~(fires(g, [&](auto l) { return value(l); }) & ~value(g.target));
        }
        return live;
    }

    // A witness can fail when an unconstrained auxiliary is guessed
    // before its uses. Look for pure literals separately in each lane.
    // In a threshold implication, the head occurs positively and the
    // inputs negatively. A failed guess here can never prove UNSAT.
    // Always check the full witness and leave other lanes to fallback.
    Mask pure_witness(Mask live) {
        std::vector<Mask> polarity(forced.size());
        for (unsigned pass = 0; pass < 64 && live; pass++) {
            work.charge(4 * witness_cost + 2 * repeat_cost + forced.size());
            std::fill(polarity.begin(), polarity.end(), 0);
            for (const auto &c : rows) {
                Mask need = live;
                for (auto l : c)
                    need &= ~forced[l.toInt()];
                if (need)
                    for (auto l : c)
                        polarity[l.toInt()] |= need;
            }
            for (auto step : repeat) {
                const auto &g = rules[step.rule];
                auto need = live & ~forced[g.target];
                if (need)
                    need &= fires(g, [&](auto x) { return ~forced[x ^ 1]; });
                if (need) {
                    polarity[g.target] |= need;
                    for (auto l : g.inputs)
                        polarity[l ^ 1] |= need;
                }
            }
            Mask changed = 0;
            for (unsigned l = 0; l < forced.size(); l++) {
                auto add = polarity[l] & ~(forced[l] | forced[l ^ 1] | polarity[l ^ 1]);
                forced[l] |= add;
                changed |= add;
            }
            if (!changed)
                break;
            live &= ~sweep(pass & 1);
        }
        return witness(live);
    }

  public:
    Packed(const Rows &input, uint32_t n, circuit::Budget &budget, const std::vector<Threshold> &gates)
        : rows(input), rules(gates), work(budget) {
        // Ganak has validated the variable ranges. Bound the scratch arrays
        // before any large allocation, including the gate schedule.
        work.charge(4ULL * n + rows.size() + rules.size());
        uint64_t words = 0, max_arity = 0;
        for (const auto &row : rows) {
            work.charge(row.size());
            if (row.size() < 2 || row.size() > 3)
                words += 1 + row.size();
        }
        for (const auto &g : rules)
            max_arity = std::max<uint64_t>(max_arity, g.inputs.size());
        const uint64_t bytes = 5ULL * n * sizeof(Mask) + 6ULL * n + 4ULL +
                               rows.size() * (sizeof(Clause) + 4ULL) + words * sizeof(uint32_t) +
                               max_arity * sizeof(Mask) + 2ULL * rules.size() * sizeof(Step);
        if (bytes > 256ULL * 1024 * 1024)
            throw circuit::OutOfBudget{};
        forced.resize(2ULL * n);
        short_rows.reserve(rows.size());
        other.reserve(words);
        for (const auto &row : rows) {
            if (row.size() == 2 || row.size() == 3)
                short_rows.push_back(
                    {row[0].toInt(), row[1].toInt(), row.size() == 3 ? row[2].toInt() : binary});
            else {
                other.push_back(uint32_t(row.size()));
                for (auto l : row)
                    other.push_back(l.toInt());
            }
        }
        scratch.resize(max_arity);
        once.reserve(rules.size());
        repeat.reserve(rules.size());
        for (uint32_t i = 0; i < rules.size(); ++i) {
            repeat.push_back({i, false});
            repeat_cost += gate_cost(rules[i]);
        }
        for (unsigned pass = 0; pass < 12 && !root_conflict; ++pass)
            root_conflict = sweep(pass & 1);
        root = forced;
        index_rows(n);
    }

    // Bit j of ones[i] is the value of show[i] in lane j. Return {SAT, UNSAT}.
    std::pair<Mask, Mask> classify(const std::vector<uint32_t> &show, const std::vector<Mask> &ones,
                                   Mask live) {
        work.charge(root.size() + show.size());
        if (root_conflict)
            return {0, live};
        plan(show);
        forced = root;
        Mask bad = root_conflict, sat = 0;
        for (size_t i = 0; i < show.size(); ++i) {
            const uint32_t a = 2 * show[i];
            forced[a] |= ones[i];
            forced[a ^ 1] |= ~ones[i];
            bad |= forced[a] & forced[a ^ 1];
        }
        bad |= propagate_rules(once, once_cost);
        auto gate = [&](uint32_t i, std::vector<Mask> &bits) {
            const auto &g = rules[i];
            bits[g.target] |= fires(g, [&](auto l) { return bits[l]; });
            return bits[g.target] & bits[g.target ^ 1];
        };
        if (auto conflict = ordered.conflicts(forced, live & ~bad, gate, work)) {
            bad |= *conflict;
            return {live & ~bad, live & bad};
        }
        // More propagation can resolve a failed witness. A failed witness
        // itself never proves a projection impossible.
        for (unsigned rounds : {6u, 8u}) {
            if (!(live & ~(sat | bad)))
                break;
            for (unsigned pass = 0; pass < rounds && (live & ~(sat | bad)); ++pass)
                bad |= sweep(pass & 1);
            if (auto pending = live & ~(sat | bad))
                sat |= witness(pending);
        }
        if (auto pending = live & ~(sat | bad); pending && !rules.empty() && forced.size() <= 16384)
            sat |= pure_witness(pending);
        return {sat, live & bad};
    }
};
} // namespace GanakInt::project_enum
