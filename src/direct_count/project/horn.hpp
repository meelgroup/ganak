// SPDX-License-Identifier: MIT
#pragma once

#include "rule_order.hpp"
#include "sat_limit.hpp"
#include "proof/witness_record.hpp"
#include <map>

namespace GanakInt::project_horn {
using namespace circuit;
struct Decline {};

struct Rules {
    int denied = 0;
    Clause head, order, shown, hidden;
    std::vector<Clauses> bodies;
};

// Assign each non-unit clause exactly one signed hidden output. Neither
// polarity of a projection may be an output. A variable can be an output
// in only one polarity. In particular every other occurrence of a defined
// variable is a positive antecedent when the clause is read as a rule.
inline Rules orient(unsigned n, const Clauses &rows, const Projection &visible, Budget &b) {
    Rules r;
    for (const auto &row : rows) {
        b.charge();
        if (row.empty()) throw Decline{};
        if (row.size() == 1) {
            if (r.denied) throw Decline{};
            r.denied = -row[0];
        }
    }
    if (!r.denied) throw Decline{};
    b.charge(5 * n);
    Clause status(2 * n + 1);
    auto state = [&](int l) -> int & { return status[int(n) + l]; };
    bool changed = false;
    auto exclude = [&](int l) {
        if (state(l) > 0) throw Decline{};
        if (!state(l)) changed = true;
        state(l) = -1;
    };
    auto select = [&](int l) {
        exclude(-l);
        if (state(l) < 0) throw Decline{};
        if (!state(l)) changed = true;
        state(l) = 1;
    };
    for (int v = 1; v <= int(n); ++v)
        if (visible[v]) {
            r.shown.push_back(v);
            exclude(v);
            exclude(-v);
        }
    select(r.denied);
    do {
        changed = false;
        for (const auto &row : rows) {
            if (row.size() == 1) continue;
            b.charge(2 * row.size());
            unsigned possible = 0;
            int last = 0, fixed = 0;
            for (int l : row) {
                if (state(l) >= 0) {
                    ++possible;
                    last = l;
                }
                if (state(l) > 0) fixed = l;
            }
            if (!possible) throw Decline{};
            if (fixed) {
                for (int l : row) if (l != fixed) exclude(l);
            } else if (possible == 1) select(last);
        }
    } while (changed);

    r.head.resize(n + 1);
    r.bodies.resize(n + 1);
    for (int v = 1; v <= int(n); ++v) {
        if (state(v) > 0) r.head[v] = v;
        else if (state(-v) > 0) r.head[v] = -v;
        else if (!visible[v]) r.hidden.push_back(v);
    }
    if (r.hidden.empty()) throw Decline{};
    Clause pending(n + 1), marks(n + 1);
    Clauses uses(n + 1);
    for (const auto &row : rows) {
        if (row.size() == 1) continue;
        b.charge(4 * row.size());
        int out = 0;
        Clause body;
        for (int l : row) {
            int v = var_of(l);
            if (marks[v]) throw Decline{};
            marks[v] = 1;
            if (r.head[v] == l) {
                if (out) throw Decline{};
                out = v;
            } else body.push_back(-l);
        }
        if (!out) throw Decline{};
        for (int l : row) marks[var_of(l)] = 0;
        for (int l : body) {
            int v = var_of(l);
            if (!r.head[v]) continue;
            if (r.head[v] != l) throw Decline{};
            uses[v].push_back(out);
            ++pending[out];
        }
        r.bodies[out].push_back(std::move(body));
    }
    for (int v = 1; v <= int(n); ++v) {
        if (!r.head[v]) continue;
        if (r.bodies[v].empty()) throw Decline{};
        if (!pending[v]) r.order.push_back(v);
    }
    for (size_t i = 0; i < r.order.size(); ++i)
        for (int v : uses[r.order[i]])
            if (!--pending[v]) r.order.push_back(v);
    if (r.order.size() + r.hidden.size() + r.shown.size() != n) throw Decline{};
    return r;
}

using Solver = CaDiCaL::Solver;
inline int check(Solver &solver, Budget &b) {
    if (!project_sat::limits(solver, b, 1000000, 200000)) throw Decline{};
    auto before = solver.get_statistic_value("ticks");
    int status = solver.solve();
    auto after = solver.get_statistic_value("ticks");
    if (before < 0 || after < before) throw Decline{};
    b.charge(after - before + 1);
    if (status != 10 && status != 20) throw Decline{};
    return status;
}

// An AND with fan-in 0 is true. Literal 1 is reserved for true, and
// primary variable v is represented by v+1. Reuse shared subexpressions
// across fixed hidden assignments. A returned literal has both directions
// of its definition in the SAT instance.
struct Master {
    Solver solver;
    int last;
    uint64_t inputs = 0;
    Budget &budget;
    std::map<Clause, int> gates;
    WitnessRecord *record = nullptr; // for --unicert: every gate

    Master(unsigned n, Budget &b) : last(n+1), budget(b) {
        solver.set("quiet", 1);
        solver.add(1);
        solver.add(0);
    }

    int conjunction(Clause args) {
        budget.charge(args.size() + 1);
        if (std::find(args.begin(), args.end(), -1) != args.end()) return -1;
        std::sort(args.begin(), args.end(), [](int a, int b) { return var_of(a) < var_of(b); });
        args.erase(std::unique(args.begin(), args.end()), args.end());
        if (!args.empty() && args[0] == 1) args.erase(args.begin());
        if (args.empty()) return 1;
        if (args.size() == 1) return args[0];
        for (size_t i = 1; i < args.size(); ++i)
            if (args[i] == -args[i-1]) return -1;
        auto [it, fresh] = gates.emplace(std::move(args), 0);
        if (!fresh) return it->second;
        // Bound storage for definitions and their binary implications.
        if (gates.size() > (1U << 19) || (inputs += it->first.size()) > (1U << 22))
            throw Decline{};
        int v = it->second = ++last;
        if (record) record->gates.emplace_back(v, it->first);
        for (int l : it->first) {
            solver.add(-v);
            solver.add(l);
            solver.add(0);
        }
        solver.add(v);
        for (int l : it->first) solver.add(-l);
        solver.add(0);
        return v;
    }

    // The variables of `original` (signed, as RuleOrder gives them) are the inputs 2.. of the circuit
    void keep(WitnessRecord *to, const Clause &original, const Projection &shown) {
        record = to;
        if (!record) return;
        record->clear();
        record->inputs.assign(original.size() + 1, 0);
        for (size_t v = 1; v < original.size(); ++v)
            if (shown[v]) record->inputs[v + 1] = original[v];
    }
    // A witness. value[v]: what variable v is, as a literal of the circuit. With `head`: what the literal head[v] is
    void keep(const Clause &original, const Clause &value, const Clause *head = nullptr) {
        if (!record) return;
        auto &to = record->values.emplace_back(original.size(), 0);
        for (size_t v = 1; v < original.size(); ++v) {
            const int is = head && (*head)[v] < 0 ? -value[v] : value[v];
            to[var_of(original[v])] = original[v] > 0 ? is : -is;
        }
    }

    // For given primary values the least rule closure is contained in
    // every model and itself satisfies all implications. Thus the denied
    // literal holds in that closure iff this witness is impossible.
    void exclude(const Rules &r, Clause &value) {
        for (int v : r.order) {
            Clause denied;
            for (const Clause &body : r.bodies[v]) {
                Clause args;
                for (int l : body) {
                    int i = var_of(l);
                    args.push_back(r.head[i] || l > 0 ? value[i] : -value[i]);
                }
                denied.push_back(-conjunction(std::move(args)));
            }
            value[v] = -conjunction(std::move(denied));
        }
        solver.add(value[var_of(r.denied)]);
        solver.add(0);
    }
};

struct Stats {
    uint64_t witnesses = 0;
};

inline std::optional<mpz_class> count(unsigned n, const Clauses &rows,
                                     const Projection &visible, Budget &budget,
                                     Stats &stats, Clauses *certificate = nullptr,
                                     WitnessRecord *record = nullptr) try {
    if (!within_limits(n, rows) || visible.size() != n + 1) return {};
    // Bound repeated propagation on inputs with long chains.
    budget.limited(1U << 25, [&](Budget &work) {
        orient(n, rows, visible, work);
    });
    auto ordered = budget.limited(1U << 26, [&](Budget &work) {
        return RuleOrder{int(n), rows, visible, work}.run();
    });
    auto rules = budget.limited(1U << 25, [&](Budget &work) {
        return orient(n, ordered.rows, ordered.visible, work);
    });
    if (certificate) {
        certificate->emplace_back();
        for (int v : rules.order) {
            int l = ordered.original[v];
            certificate->back().push_back(rules.head[v] > 0 ? l : -l);
        }
    }
    Master master(n, budget);
    master.keep(record, ordered.original, ordered.visible);
    Solver original;
    original.set("quiet", 1);
    for (const auto &row : ordered.rows) {
        budget.charge(row.size()+1);
        for (int l : row) original.add(l);
        original.add(0);
    }
    Clause value(n + 1);
    for (int v : rules.shown) {
        original.freeze(v);
        master.solver.freeze(v + 1);
        value[v] = v + 1;
    }
    for (int v : rules.hidden) original.freeze(v);
    while (check(master.solver, budget) == 10) {
        budget.charge(n);
        for (int v : rules.shown)
            original.assume(master.solver.val(v + 1) > 0 ? v : -v);
        if (check(original, budget) != 10) return {};
        if (certificate) certificate->emplace_back();
        for (int v : rules.hidden) {
            value[v] = original.val(v) > 0 ? 1 : -1;
            if (certificate) certificate->back().push_back(ordered.original[v] * value[v]);
        }
        master.exclude(rules, value);
        master.keep(ordered.original, value, &rules.head);
        ++stats.witnesses;
    }
    return mpz_class(1) << rules.shown.size();
} catch (const Decline &) {
    return {};
} catch (const OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::project_horn
