// SPDX-License-Identifier: MIT
#include "count.hpp"

#include "../circuit/simplify.hpp"
#include "../circuit/forward.hpp"
#include "../circuit/inline.hpp"
#include "../coverage/count.hpp"
#include "../finite_domain/count.hpp"
#include "../relations/count.hpp"
#include "../control/count.hpp"
#include "../elimination/count.hpp"
#include "../labels/count.hpp"

#include <algorithm>

namespace GanakInt::composition {
namespace {
using namespace circuit;
using Result = std::optional<mpz_class>;

// Iterative low-link search on the bipartite incidence graph of a
// connected block. Rank by size of largest remaining variable component.
// Use clause indices only for ties. Never recurse on the input depth.
std::vector<unsigned> cuts(const Formula &f, Budget &budget) {
    const unsigned n = f.n, total = n + f.clauses.size();
    budget.charge(10ULL * total);
    std::vector<std::vector<unsigned>> graph(total);
    for (unsigned i = 0; i < f.clauses.size(); ++i) {
        budget.charge(5 * f.clauses[i].size());
        for (int lit : f.clauses[i]) {
            const unsigned v = var_of(lit) - 1;
            graph[v].push_back(n + i);
            graph[n + i].push_back(v);
        }
    }
    struct Node {
        unsigned enter = 0, low = 0, next = 0, size = 0, removed = 0, largest = 0;
    };
    std::vector<Node> data(total);
    std::vector<unsigned> stack{0};
    unsigned order = 0;
    std::vector<std::pair<unsigned, unsigned>> best;
    while (!stack.empty()) {
        const unsigned v = stack.back();
        auto &a = data[v];
        if (!a.enter) {
            a.enter = a.low = ++order;
            a.size = v < n;
        }
        if (a.next < graph[v].size()) {
            unsigned u = graph[v][a.next++];
            if (!data[u].enter)
                stack.push_back(u);
            else
                a.low = std::min(a.low, data[u].enter);
            continue;
        }
        if (v >= n && a.removed) {
            const unsigned largest = std::max(a.largest, n - a.removed);
            if (n - largest >= 2) {
                best.emplace_back(largest, v - n);
                std::sort(best.begin(), best.end());
                if (best.size() > 4) best.pop_back();
            }
        }
        stack.pop_back();
        if (stack.empty()) break;
        auto &parent = data[stack.back()];
        parent.size += a.size;
        parent.low = std::min(parent.low, a.low);
        if (a.low >= parent.enter) {
            parent.removed += a.size;
            parent.largest = std::max(parent.largest, a.size);
        }
    }
    std::vector<unsigned> result;
    for (const auto &candidate : best) result.push_back(candidate.second);
    return result;
}

// The root and each connected component use the same methods and
// allowances. A block additionally draws from the composition budget, with
// a local ceiling to leave room for other methods on a poor fit.
Result methods(unsigned n, const Clauses &rows, Limits &left, Budget *parent, const Report &report) {
    constexpr uint64_t local_limit = 25'000'000;
    std::string detail;
    auto run = [&](const char *name, uint64_t &quota, auto method) -> Result {
        if (!quota || (parent && !parent->remaining())) return {};
        Budget root(quota);
        Budget &work = parent ? *parent : root;
        const auto start = work.used();
        Result answer;
        detail.clear();
        try {
            answer = work.limited(parent ? std::min(quota, local_limit) : quota, method);
        } catch (const OutOfBudget &) {
            detail = "work limit";
        } catch (const std::bad_alloc &) {
            // Keep the existing root/component fallback, but identify the
            // method before its stack frame is unwound.
            if (report) report(name, false, "out of memory", work.used() - start);
            throw;
        }
        const auto used = work.used() - start;
        quota -= used;
        if (report) report(name, bool(answer), detail, used);
        return answer;
    };

    auto label_relations = [&]() -> Result {
        if (!relations::within_limits(n, rows.size())) return {};
        return run("relations", left.relations, [&](Budget &work) -> Result {
            if (auto z = relations::count(n, rows, work, detail)) return z;
            auto view = inline_disjunction_tree(n, rows, work);
            if (!view) return {};
            auto z = relations::count(view->n, view->clauses, work, detail);
            if (z) detail = "inlined ORs, " + detail;
            return z;
        });
    };
    // Whole label systems can be expensive for the generic table solver.
    // Small local and pinned subproblems usually benefit from tables first.
    if (!parent)
        if (auto z = label_relations()) return z;
    if (auto z = run("labels", left.labels,
                     [&](Budget &work) { return labels::count(n, rows, work, detail); }))
        return z;
    if (left.finite && finite_domain::within_limits(n, rows))
        if (auto z = run("finite-domain", left.finite,
                         [&](Budget &work) { return finite_domain::count_cnf(n, rows, work, detail); }))
            return z;
    if (auto z = run("circuit", left.circuit,
                     [&](Budget &work) { return circuit::count_cnf(n, rows, work, detail); }))
        return z;
    if (parent)
        if (auto z = label_relations()) return z;
    if (n <= coverage::max_variables && rows.size() <= coverage::max_clauses)
        if (auto z = run("coverage", left.coverage,
                         [&](Budget &work) { return coverage::count(n, rows, work, detail); }))
            return z;
    if (auto z = run("control", left.control, [&](Budget &work) -> Result {
            // Reserve enough for enumeration when ordinary splitting would
            // visit many impossible combinations of the same guards.
            if (!parent && left.enumerate) {
                auto split = work.limited(work.remaining() / 6, [&](Budget &b) {
                    return control::count(n, rows, b, detail);
                });
                if (split) return split;
                return control::count_with_patterns(n, rows, work, detail, left.enumerate);
            }
            return control::count(n, rows, work, detail);
        }))
        return z;
    return run("elimination", left.elimination, [&](Budget &work) -> Result {
        // A cheap first pass handles narrow CNFs. Large circuits can have
        // narrow supports even when intermediate Boolean factors are wide.
        auto z = work.limited(parent ? work.remaining() : work.remaining() / 100,
                              [&](Budget &b) { return elimination::count(n, rows, b, detail); });
        if (z || parent || !work.remaining()) return z;
        return circuit::count_forward_join(n, rows, work, detail);
    });
}

class Dispatch {
    Limits &left;
    Budget &budget;

    Result local(const Formula &f) {
        if (f.clauses.empty()) return mpz_class(1) << f.n;
        return methods(f.n, f.clauses, left, &budget, nullptr);
    }

    Result bridge(const Formula &f, unsigned cut) {
        unsigned free = 0;
        auto parts = partition(f.n, f.clauses, free, budget, cut);
        if (parts.size() < 2 || free) return {};
        mpz_class all = 1, falsified = 1;
        for (auto &part : parts) {
            budget.charge(part.n + 1);
            auto count = local(part);
            if (!count) return {};
            if (*count == 0) return mpz_class(0);
            all *= *count;
            if (falsified == 0) continue;
            for (int pin : part.pins) part.clauses.push_back({pin});
            auto bad = local(part);
            if (!bad) return {};
            falsified *= *bad;
        }
        return all - falsified;
    }

    Result at_cut(const Formula &f) {
        if (f.n < 4) return {};
        for (auto cut : cuts(f, budget))
            if (auto z = bridge(f, cut)) return z;
        return {};
    }

  public:
    Dispatch(Limits &l, Budget &b) : left(l), budget(b) {}

    Result run(unsigned n, const Clauses &rows, Remainder *partial, std::string &detail) {
        unsigned free = 0;
        auto blocks = partition(n, rows, free, budget);
        Remainder rest;
        rest.multiplier <<= free;
        bool only_fixed_singletons = true;
        unsigned bridges = 0;
        for (auto &block : blocks) {
            Result answer;
            if (budget.remaining()) {
                try {
                    budget.charge(1 + block.n);
                    // The caller already tried the unchanged whole CNF.
                    if (blocks.size() > 1 || free) answer = local(block);
                    if (!answer && block.n >= 4) {
                        answer = at_cut(block);
                        if (!answer && budget.remaining()) {
                            // A split bridge may appear to connect more
                            // components than the underlying constraint.
                            if (auto view = inline_disjunction_tree(block.n, block.clauses, budget))
                                answer = at_cut(*view);
                        }
                        if (answer) ++bridges;
                    }
                } catch (const OutOfBudget &) {
                    // A proof for another, disconnected block remains valid.
                }
            }
            if (!budget.remaining() && !rest.completed && !answer) return {};
            if (answer) {
                if (*answer == 0) return mpz_class(0);
                only_fixed_singletons &= block.n == 1 && *answer == 1;
                ++rest.completed;
                rest.multiplier *= *answer;
            } else {
                if (!partial) return {};
                // Only copy entire uncounted blocks. The original signed
                // clause that was cut on a failed attempt is still present.
                for (auto &row : block.clauses) {
                    for (int &l : row) l += l < 0 ? -int(rest.formula.n) : int(rest.formula.n);
                    rest.formula.clauses.push_back(std::move(row));
                }
                rest.formula.n += block.n;
            }
        }
        detail = "components=" + std::to_string(blocks.size()) +
                 " counted=" + std::to_string(rest.completed) + " bridges=" + std::to_string(bridges) +
                 " free=" + std::to_string(free);
        if (rest.completed == blocks.size()) return rest.multiplier;
        // Ordinary preprocessing handles free variables and isolated pins.
        // Rebuilding a single remaining block would perturb its variable order.
        if (only_fixed_singletons && blocks.size() == rest.completed + 1) return {};
        if (partial && rest.completed) *partial = std::move(rest);
        return {};
    }
};

Result compose(unsigned n, const Clauses &rows, Limits &limits, Budget &budget, std::string &detail,
               Remainder *partial) {
    detail.clear();
    if (partial) *partial = {};
    if (!limits.enabled() || !circuit::within_limits(n, rows)) return {};
    try {
        bool empty = false;
        for (const auto &row : rows) {
            budget.charge(1 + row.size());
            empty |= row.empty();
            for (int l : row)
                if (!l || l < -int(n) || l > int(n)) return {};
        }
        if (empty) return mpz_class(0);
        return Dispatch(limits, budget).run(n, rows, partial, detail);
    } catch (const circuit::OutOfBudget &) {
        detail = "work limit";
    } catch (const std::bad_alloc &) {
        detail = "out of memory";
    }
    return {};
}
} // namespace

Result count(unsigned n, const Clauses &rows, Limits limits, Budget &budget, std::string &detail,
             Remainder *partial) {
    return compose(n, rows, limits, budget, detail, partial);
}

Result count_whole(unsigned n, const Clauses &rows, Limits limits, Budget &budget, Remainder &partial,
                   const Report &report) {
    partial = {};
    // Give components and clause cuts a chance before a full guarded search.
    // Charge their local trials to the same allowances as the final attempt.
    const auto control = limits.control, elimination = limits.elimination;
    limits.control = limits.elimination = 0;
    if (auto z = methods(n, rows, limits, nullptr, report)) return z;
    limits.control = control;
    limits.elimination = elimination;
    if (budget.remaining() && limits.enabled()) {
        std::string detail;
        auto answer = compose(n, rows, limits, budget, detail, &partial);
        if (report) report("composition", bool(answer), detail, budget.used());
        if (answer) return answer;
    }

    limits.finite = limits.circuit = limits.coverage = limits.relations = limits.labels = 0;
    if (!limits.enabled()) return {};
    if (!partial.completed) return methods(n, rows, limits, nullptr, report);
    const auto &f = partial.formula;
    auto answer = methods(f.n, f.clauses, limits, nullptr, report);
    if (answer) *answer *= partial.multiplier;
    return answer;
}

} // namespace GanakInt::composition
