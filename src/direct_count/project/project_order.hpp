// SPDX-License-Identifier: MIT
#pragma once
#include "project_reduce.hpp"

namespace GanakInt::project_enum {

// Evaluate an acyclic residual without making search decisions. A variable
// may be set freely only if one sign satisfies every remaining use. For
// all other variables, the ready constraints must force its value in each
// live lane. Any doubt sends the batch back to ordinary propagation.
class OrderedResidual {
    using Mask = uint64_t;
    enum class Op : uint8_t { PreferTrue, PreferFalse, Forced, Gate, Check };
    struct Step {
        Op op;
        uint32_t var, begin, end;
    };
    std::vector<Step> steps;
    // Each entry is [sign mask of pivot, absolute end index, negated body...].
    // With no pivot (sign mask 0) the whole clause is checked for conflict.
    std::vector<uint32_t> terms;
    uint64_t cost = 0;
    bool enabled = false;

    // Ordering heuristic only. Prioritize a small gate when every assignment
    // of the other inputs forces one sign. Execution verifies the actual bits.
    static bool covers(const Rows &rows, const std::vector<uint32_t> &ids, uint32_t v,
                       const std::vector<Mask> &root, circuit::Budget &work) {
        std::vector<uint32_t> support;
        for (auto i : ids)
            for (auto l : rows[i]) {
                if (l.var() == v || root[l.toInt() ^ 1])
                    continue;
                if (std::find(support.begin(), support.end(), l.var()) == support.end()) {
                    if (support.size() == 9)
                        return false;
                    support.push_back(l.var());
                }
            }
        for (unsigned m = 0; m < (1U << support.size()); ++m) {
            bool forced = false;
            for (auto i : ids) {
                work.charge(rows[i].size());
                bool required = true;
                for (auto l : rows[i]) {
                    if (l.var() == v || root[l.toInt() ^ 1])
                        continue;
                    auto bit = std::find(support.begin(), support.end(), l.var()) - support.begin();
                    required &= ((m >> bit) & 1U) == l.sign();
                }
                if (required) {
                    forced = true;
                    break;
                }
            }
            if (!forced)
                return false;
        }
        return true;
    }

  public:
    // The caller supplies the variables already fixed by projection,
    // root facts and the first pass through complete threshold pairs.
    template <class Steps>
    void prepare(const Rows &rows, const std::vector<Threshold> &rules, const std::vector<Mask> &root,
                 std::vector<uint8_t> known, const Steps &once, const Steps &repeat, uint64_t scan_cost,
                 circuit::Budget &work) {
        enabled = false;
        if (known.size() > 8192 || rows.size() > 50000 || rules.size() > 5000 || scan_cost > 500000)
            return;
        const uint32_t n = known.size();
        steps.clear();
        terms.clear();
        cost = 0;
        std::vector<uint8_t> done(rows.size()), fired(repeat.size()), candidate(2 * n);
        for (auto op : once)
            candidate[rules[op.rule].target] = 1;
        std::vector<std::vector<uint32_t>> ready(n);
        auto add_row = [&](uint32_t i, uint32_t v) {
            auto pos = terms.size();
            terms.insert(terms.end(), {0, 0});
            for (auto l : rows[i]) {
                if (l.var() == v)
                    terms[pos] |= 1u << l.sign();
                else if (!root[l.toInt() ^ 1])
                    terms.push_back(l.toInt() ^ 1);
            }
            terms[pos + 1] = uint32_t(terms.size());
            done[i] = 1;
        };
        bool allow_partial = false;
        for (unsigned round = 0; round < 128; ++round) {
            work.charge(3 * scan_cost + n);
            // blocked[l] means a future constraint may still require l.
            // A pending threshold input conservatively blocks both signs.
            std::vector<uint8_t> blocked(2 * n);
            bool more = false;
            for (size_t j = 0; j < repeat.size(); ++j)
                if (!fired[j]) {
                    uint32_t i = repeat[j].rule;
                    const auto &g = rules[i];
                    bool complete = true;
                    for (uint32_t x : g.inputs)
                        complete &= known[x >> 1];
                    if (complete) {
                        steps.push_back({Op::Gate, i, 0, 0});
                        cost += 4 * g.inputs.size() + 1;
                        candidate[g.target] = 1;
                        fired[j] = 1;
                    } else {
                        more = true;
                        blocked[g.target] = 1;
                        for (uint32_t x : g.inputs)
                            blocked[x] = blocked[x ^ 1] = 1;
                    }
                }
            uint32_t start = uint32_t(terms.size());
            for (auto &u : ready)
                u.clear();
            for (uint32_t i = 0; i < rows.size(); ++i)
                if (!done[i]) {
                    uint32_t pivot = UINT32_MAX;
                    bool skip = false, several = false;
                    for (auto l : rows[i]) {
                        if (root[l.toInt()]) {
                            skip = true;
                            break;
                        }
                        if (known[l.var()])
                            continue;
                        if (pivot != UINT32_MAX && pivot != l.var())
                            several = true;
                        pivot = l.var();
                    }
                    if (skip) {
                        done[i] = 1;
                        continue;
                    }
                    if (pivot == UINT32_MAX) {
                        add_row(i, pivot);
                        continue;
                    }
                    more = true;
                    if (several) {
                        for (auto l : rows[i])
                            blocked[l.toInt()] = 1;
                    } else {
                        ready[pivot].push_back(i);
                        for (auto l : rows[i])
                            if (l.var() == pivot)
                                candidate[l.toInt()] = 1;
                    }
                }
            if (start < terms.size())
                steps.push_back({Op::Check, 0, start, uint32_t(terms.size())});
            if (!more) {
                cost += terms.size() + steps.size();
                enabled = true;
                return;
            }
            bool progress = false;
            for (uint32_t v = 0; v < n; ++v)
                if (!known[v]) {
                    uint32_t x = 2 * v;
                    const auto policy = !blocked[x + 1] ? Op::PreferTrue
                                        : !blocked[x]   ? Op::PreferFalse
                                                        : Op::Forced;
                    if (policy == Op::Forced) {
                        if (!(candidate[x] && candidate[x + 1]))
                            continue;
                        if (!allow_partial && !covers(rows, ready[v], v, root, work))
                            continue;
                    }
                    start = uint32_t(terms.size());
                    for (auto i : ready[v])
                        add_row(i, v);
                    steps.push_back({policy, v, start, uint32_t(terms.size())});
                    known[v] = 1;
                    progress = true;
                }
            if (!progress && allow_partial)
                return;
            allow_partial = !progress;
        }
    }

    // Only operate on a private copy. If any live bit lacks a justification,
    // discard every intermediate result and disable this schedule.
    template <class Gate>
    std::optional<Mask> conflicts(const std::vector<Mask> &initial, Mask live, Gate gate,
                                  circuit::Budget &work) {
        if (!enabled)
            return {};
        work.charge(cost + initial.size());
        auto bits = initial;
        Mask bad = 0;
        for (auto [op, v, start, stop] : steps) {
            if (op == Op::Gate) {
                bad |= gate(v, bits);
                continue;
            }
            Mask need[4] = {};
            while (start < stop) {
                const auto signs = terms[start++];
                const auto end = terms[start++];
                Mask fail = UINT64_MAX;
                while (start < end)
                    fail &= bits[terms[start++]];
                need[signs] |= fail;
            }
            if (op == Op::Check) {
                bad |= need[0];
                continue;
            }
            // need[3] corresponds to a tautological clause.
            Mask pos = bits[2 * v] | need[1], neg = bits[2 * v + 1] | need[2];
            if (op == Op::Forced && (live & ~bad & ~(pos | neg))) {
                enabled = false;
                return {};
            }
            bad |= pos & neg;
            bits[2 * v] = op == Op::PreferTrue ? ~neg : pos;
            bits[2 * v + 1] = ~bits[2 * v];
        }
        return bad & live;
    }
};
} // namespace GanakInt::project_enum
