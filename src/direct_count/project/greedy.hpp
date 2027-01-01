// SPDX-License-Identifier: MIT
#pragma once

#include "horn.hpp"

namespace GanakInt::project_greedy {
using namespace circuit;
using project_horn::Decline;
using project_horn::Solver;
using project_horn::Master;

struct Stats {
    uint64_t witnesses = 0;
};

// Given the visible inputs and a prefix of hidden bits, prefer a next
// variable whose value is already determined. If the remaining clauses
// involving that variable alone cannot all be satisfied by their prefix
// literals, at least one of them must force its value. This small search
// affects ordering only. An incomplete test never justifies a count.
inline bool forced(const Clauses &tails, unsigned depth, Budget &b) {
    b.charge(tails.size()+1);
    if (tails.empty()) return false;
    auto first = std::min_element(tails.begin(), tails.end(),
                                  [](auto &x, auto &y){ return x.size() < y.size(); });
    if (first->empty()) return true;
    if (!depth) return false;
    for (int l : {first->front(), -first->front()}) {
        Clauses rest;
        for (const auto &row : tails) {
            b.charge(row.size()+1);
            if (std::find(row.begin(), row.end(), l) != row.end()) continue;
            rest.push_back(row);
            std::erase(rest.back(), -l);
        }
        if (!forced(rest, depth-1, b)) return false;
    }
    return true;
}

inline Clause schedule(const Clauses &rows, Projection known, Budget &b) {
    Clauses uses(known.size()), pending(known.size());
    Clause unknown(rows.size()), order;
    int left = 0;
    for (int i = 0; i < int(rows.size()); ++i) {
        b.charge(rows[i].size());
        for (int l : rows[i]) {
            int v = var_of(l);
            if (known[v]) continue;
            if (uses[v].empty()) ++left;
            uses[v].push_back(i);
            ++unknown[i];
        }
    }
    Clause changed;
    auto notify = [&](int i) {
        if (unknown[i] != 1) return;
        b.charge(rows[i].size());
        for (int l : rows[i]) if (!known[var_of(l)]) {
            pending[var_of(l)].push_back(i);
            changed.push_back(var_of(l));
        }
    };
    for (int i = 0; i < int(rows.size()); ++i) notify(i);
    while (left) {
        Clause ready;
        std::sort(changed.begin(), changed.end());
        changed.erase(std::unique(changed.begin(), changed.end()), changed.end());
        for (int v : changed) {
            if (known[v]) continue;
            Clauses tails;
            for (int i : pending[v]) {
                b.charge(rows[i].size());
                tails.emplace_back();
                for (int l : rows[i]) if (var_of(l) != v) tails.back().push_back(l);
            }
            if (forced(tails, 7, b)) ready.push_back(v);
        }
        changed.clear();
        // Otherwise choose a high fan-out pivot. Each incident row with
        // two unknowns becomes available for the next round.
        if (ready.empty()) {
            if (order.empty()) throw Decline{};
            int best = 0;
            std::pair<int,size_t> score{};
            b.charge(known.size());
            for (int v = 1; v < int(known.size()); ++v) {
                if (known[v] || uses[v].empty()) continue;
                b.charge(uses[v].size());
                int pairs = 0;
                for (int i : uses[v]) pairs += unknown[i] == 2;
                std::pair<int,size_t> value{pairs, uses[v].size()};
                if (value > score) {
                    score = value;
                    best = v;
                }
            }
            if (!best) throw Decline{};
            ready.push_back(best);
        }
        for (int v : ready) {
            known[v] = 1;
            order.push_back(v);
            --left;
            for (int i : uses[v]) {
                --unknown[i];
                notify(i);
            }
        }
    }
    return order;
}

// Partition the rows by the last variable assigned. For either sign of
// the pivot, all its earlier literals are Boolean functions of the visible
// inputs. If a tail is false, this row demands that sign. When both signs
// are demanded, record failure. Otherwise use the demanded value, breaking
// ties by one fixed preference vector obtained from a satisfying assignment.
inline void exclude(const Clause &order, const std::vector<Clauses> &buckets,
                    Solver &original, Master &master, Clause &value) {
    Clause passed;
    for (int v : order) {
        Clause tails[2];
        for (const Clause &row : buckets[v]) {
            Clause falsified;
            for (size_t j = 1; j < row.size(); ++j) {
                int l = row[j], x = value[var_of(l)];
                if (!x) throw Decline{};
                falsified.push_back(l > 0 ? -x : x);
            }
            tails[row.front() > 0].push_back(-master.conjunction(std::move(falsified)));
        }
        int can_be_true = master.conjunction(std::move(tails[0]));
        int can_be_false = master.conjunction(std::move(tails[1]));
        value[v] = original.val(v) > 0 ? can_be_true : -can_be_false;
        passed.push_back(-master.conjunction({-can_be_true, -can_be_false}));
    }
    // Require failure of this entire strategy in the next SAT query.
    master.solver.add(-master.conjunction(std::move(passed)));
    master.solver.add(0);
}

inline std::optional<mpz_class> count(unsigned n, const Clauses &rows,
                                     const Projection &visible, Budget &budget,
                                     Stats &stats, Clauses *certificate = nullptr,
                                     WitnessRecord *record = nullptr) try {
    if (!within_limits(n, rows) || visible.size() != n+1) return {};
    // Require both polarities of some hidden bit to have a row with
    // otherwise visible literals. Reject non-normalized clauses.
    Clause seen(n+1), signs(n+1);
    bool seed = false;
    for (auto &row : rows) {
        budget.charge(row.size()+1);
        int hidden = 0, pivot = 0;
        for (int l : row) {
            int v = var_of(l);
            if (seen[v]) return {};
            seen[v] = 1;
            if (!visible[v]) {
                ++hidden;
                pivot = l;
            }
        }
        if (!hidden) return {};
        for (int l : row) seen[var_of(l)] = 0;
        if (hidden == 1 && row.size() > 1) {
            int &other = signs[var_of(pivot)];
            if (other == -pivot) seed = true;
            other = pivot;
        }
    }
    if (!seed) return {};
    auto sorted = budget.limited(1U << 24, [&](Budget &b) {
        return project_horn::RuleOrder{int(n), rows, visible, b}.run();
    });
    auto order = budget.limited(1U << 24, [&](Budget &b) {
        return schedule(sorted.rows, sorted.visible, b);
    });
    if (order.empty()) return {};
    Clause rank(n+1);
    for (int i = 0; i < int(order.size()); ++i) rank[order[i]] = i+1;
    Solver original;
    original.set("quiet", 1);
    std::vector<Clauses> buckets(n+1);
    for (Clause &row : sorted.rows) {
        budget.charge(row.size()+1);
        for (int l : row) original.add(l);
        original.add(0);
        auto pivot = std::max_element(row.begin(), row.end(), [&](int a, int b) {
            return rank[var_of(a)] < rank[var_of(b)];
        });
        if (!rank[var_of(*pivot)]) return {};
        std::iter_swap(row.begin(), pivot);
        buckets[var_of(row.front())].push_back(std::move(row));
    }
    Master master(n, budget);
    master.keep(record, sorted.original, sorted.visible);
    Clause shown, value(n+1);
    for (int v = 1; v <= int(n); ++v) {
        if (sorted.visible[v]) {
            shown.push_back(v);
            master.solver.freeze(v+1);
            value[v] = v+1;
        }
        if (sorted.visible[v] || rank[v]) original.freeze(v);
    }
    // At the queried visible point, replay of the satisfying assignment's
    // preferences recovers that assignment inductively. Elsewhere the same
    // preferences can adapt to changed demands. Only UNSAT of the combined
    // failure conditions certifies that every point extends.
    while (project_horn::check(master.solver, budget) == 10) {
        // Even shared gate definitions can leave many cheap SAT queries.
        // Bound the entire strategy bank to 2^19 signed preferences, as
        // many slots as the master allows for distinct gate definitions.
        if (stats.witnesses >= (1U << 19) / order.size()) return {};
        budget.charge(n);
        for (int v : shown) original.assume(master.solver.val(v+1) > 0 ? v : -v);
        if (project_horn::check(original, budget) != 10) return {};
        if (certificate) {
            certificate->emplace_back();
            for (int v : order) {
                int l = sorted.original[v];
                certificate->back().push_back(original.val(v) > 0 ? l : -l);
            }
        }
        exclude(order, buckets, original, master, value);
        master.keep(sorted.original, value);
        ++stats.witnesses;
    }
    return mpz_class(1) << shown.size();
} catch (const Decline &) {
    return {};
} catch (const OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::project_greedy
