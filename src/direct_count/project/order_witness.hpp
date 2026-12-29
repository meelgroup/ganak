// SPDX-License-Identifier: MIT
#pragma once

#include "depth.hpp"
#include "sat_limit.hpp"
#include <array>
#include <map>

namespace GanakInt::order_witness {
using namespace circuit;
using layer_bound::Decline;
using Solver = CaDiCaL::Solver;

inline void need(bool condition) {
    if (!condition) throw Decline{};
}

inline void add(Solver &solver, const Clause &c) {
    for (int l : c) solver.add(l);
    solver.add(0);
}

inline void expect(Solver &solver, bool sat, Budget &b) {
    need(project_sat::limits(solver, b, 1000000, 100000));
    auto before = solver.get_statistic_value("ticks");
    auto result = solver.solve();
    auto after = solver.get_statistic_value("ticks");
    need(before >= 0 && after >= before);
    b.charge(after - before + 1);
    need(result == (sat ? 10 : 20));
}

struct Exchange {
    int layer, from, to, guard;
    Clause copies;
};

struct Strategy {
    Clause off, fixed, inversions, sizes;
    Clauses invalid; // a selector followed by a conjunction of visible literals
    Clauses wires;   // signed bit positions, each layer in final output order
    std::vector<Exchange> edges;
};

// Simplifies only under hidden units. Every forced value is retained
// as part of the strategy, which is checked against the original rows.
inline Clauses propagate(Clauses rows, Clause &forced, const Projection &visible, Budget &b) {
    bool again = true;
    while (again) {
        again = false;
        size_t keep = 0;
        for (auto &row : rows) {
            b.charge(1 + row.size());
            bool sat = false;
            size_t k = 0;
            for (int l : row) {
                int v = forced[var_of(l)];
                if (l == v) { sat = true; break; }
                if (!v) row[k++] = l;
            }
            if (sat) continue;
            need(k != 0);
            if (k == 1) {
                int v = var_of(row[0]);
                need(!visible[v]);
                forced[v] = row[0];
                again = true;
            } else {
                row.resize(k);
                if (&rows[keep] != &row) rows[keep] = std::move(row);
                ++keep;
            }
        }
        rows.resize(keep);
    }
    return rows;
}

// Read a disjunction of guarded alternatives. When one of the visible
// conjunctions holds, select that alternative and use one fixed hidden
// assignment for the residual rows. Otherwise enable the hidden branch.
inline Clauses separate(unsigned n, const Clauses &source, const Projection &visible,
                        Strategy &s, Budget &b) {
    // Before copying the source, require at least enough work for
    // the variable array and a single visit to each row.
    need(uint64_t(n) + source.size() <= b.remaining());
    Clause forced(n+1);
    auto rows = propagate(source, forced, visible, b);
    need(!rows.empty());
    Clause occurrences(2*n+1);
    Projection wide(2*n+1);
    for (const auto &row : rows) {
        b.charge(row.size());
        for (int l : row) {
            ++occurrences[int(n)+l];
            if (row.size() > 2) wide[int(n)+l] = 1;
        }
    }
    auto root = rows.end();
    for (auto it = rows.begin(); it != rows.end(); ++it) {
        if (root != rows.end() && it->size() <= root->size()) continue;
        if (std::all_of(it->begin(), it->end(), [&](int l) {
                return !visible[var_of(l)] && occurrences[int(n)+l] == 1 &&
                       occurrences[int(n)-l] && !wide[int(n)-l];
            })) root = it;
    }
    need(root != rows.end());
    Clause selector(n+1);
    Clauses terms(n+1), residual;
    for (int l : *root) {
        need(!visible[var_of(l)] && !selector[var_of(l)]);
        selector[var_of(l)] = l;
    }
    for (const auto &row : rows) {
        if (&row == &*root) continue;
        int output = 0, other = 0;
        b.charge(row.size());
        for (int l : row) {
            if (selector[var_of(l)]) {
                need(!output && selector[var_of(l)] == -l && row.size() == 2);
                output = var_of(l);
            } else other = l;
        }
        if (output) terms[output].push_back(other);
        else residual.push_back(row);
    }
    Solver base;
    base.set("quiet", 1);
    for (unsigned v = 1; v <= n; ++v) base.freeze(int(v));
    auto initial = forced;
    int special = 0;
    for (int l : *root) {
        auto &term = terms[var_of(l)];
        need(!term.empty());
        if (std::all_of(term.begin(), term.end(), [&](int x) { return visible[var_of(x)]; })) {
            term.insert(term.begin(), l);
            s.invalid.push_back(term);
        } else {
            need(!special);
            special = l;
            for (int x : term) {
                need(!visible[var_of(x)]);
                forced[var_of(x)] = x;
            }
        }
    }
    need(special && !s.invalid.empty());
    for (const auto &row : residual) {
        b.charge(row.size());
        for (int l : row) if (!visible[var_of(l)]) base.add(l);
        base.add(0);
    }
    expect(base, true, b);
    s.off.resize(n+1);
    for (int v = 1; v <= int(n); ++v)
        s.off[v] = base.val(v) > 0 ? v : -v;
    for (int l : *root) {
        s.off[var_of(l)] = -l;
        forced[var_of(l)] = l == special ? l : -l;
    }
    // Copy only the unconditional hidden units to the off branch.
    for (unsigned v = 1; v <= n; ++v) if (initial[v]) s.off[v] = initial[v];
    auto active = propagate(std::move(residual), forced, visible, b);
    s.fixed = s.off;
    for (unsigned v = 1; v <= n; ++v) if (forced[v]) s.fixed[v] = forced[v];
    return active;
}

struct Signals {
    int guard;
    Clause in, out, copies;
};

struct Incidence {
    int n;
    Clauses occurrences;
    const Clauses &rows;
    Budget &budget;

    Incidence(unsigned vars, const Clauses &cs, Budget &b)
        : n(int(vars)), occurrences(2*vars+1), rows(cs), budget(b) {
        for (int i = 0; i < int(rows.size()); ++i) {
            b.charge(rows[i].size());
            for (int l : rows[i]) occurrences[n+l].push_back(i);
        }
    }
    const Clause &occ(int l) const { return occurrences[n+l]; }
    Clause consequences(int l) const {
        Clause result;
        for (int i : occ(-l)) {
            budget.charge();
            const auto &c = rows[i];
            if (c.size() != 2) return {};
            result.push_back(c[0] == -l ? c[1] : c[0]);
        }
        return result;
    }

    // Propose conditional exchanges from common antecedents. An auxiliary
    // can report activation directly or through a private copy.
    Signals signals(int v) const {
        int guard = occ(v).size() > occ(-v).size() ? -v : v;
        need(!occ(-guard).empty());
        Signals s{guard, {}, {}, {}};
        for (int l : rows[occ(-guard)[0]]) {
            if (l == -guard) continue;
            bool shared = true;
            for (int i : occ(-guard)) {
                budget.charge(rows[i].size());
                if (std::find(rows[i].begin(), rows[i].end(), l) == rows[i].end()) shared = false;
            }
            if (shared) s.in.push_back(-l);
        }
        need(s.in.size() == 2);
        for (int i : occ(-guard)) {
            for (int l : rows[i]) {
                if (l == -guard || l == -s.in[0] || l == -s.in[1]) continue;
                s.copies.push_back(l);
                auto out = consequences(l);
                if (out.size() == 1) {
                    s.copies.push_back(out[0]);
                    out = consequences(out[0]);
                }
                if (out.size() == 2) s.out = out;
            }
        }
        need(s.out.size() == 2);
        return s;
    }
};

// Two input wires are associated with two output wires. Intersect the
// candidate output pairs across incident switches to recover each wire.
inline void decode(unsigned n, const Clauses &active, const Projection &visible,
                   Strategy &s, Budget &b) {
    Incidence graph(n, active, b);
    std::vector<Signals> signals;
    Clauses candidates(n+1);
    Clause inputs(n+1), outputs(n+1), previous(n+1), link(n+1);
    for (int v = 1; v <= int(n); ++v) {
        if (!visible[v] || (graph.occ(v).empty() && graph.occ(-v).empty())) continue;
        auto event = graph.signals(v);
        for (int l : event.in) {
            int u = var_of(l);
            Clause pair{var_of(event.out[0]), var_of(event.out[1])};
            if (!inputs[u]) candidates[u] = pair;
            else std::erase_if(candidates[u], [&](int x) { return x != pair[0] && x != pair[1]; });
            inputs[u] = 1;
        }
        for (int l : event.out) outputs[var_of(l)] = 1;
        signals.push_back(std::move(event));
    }
    int width = 0;
    for (int v = 1; v <= int(n); ++v) {
        width += outputs[v] && !inputs[v];
        if (!inputs[v]) continue;
        need(candidates[v].size() == 1);
        int y = candidates[v][0];
        need(!previous[y]);
        previous[y] = v;
    }
    need(width >= 3 && width <= 64);
    for (const auto &event : signals) {
        for (int l : event.out) {
            int u = previous[var_of(l)];
            int old = var_of(event.in[0]) == u ? event.in[0] : event.in[1];
            need(u && var_of(old) == u);
            link[var_of(l)] = l > 0 ? -old : old;
        }
    }

    // Decode an OR of adjacent inversions. Either traversal of the
    // undirected path is usable if signs and all clauses verify.
    struct Step { int self, other, indicator; };
    std::vector<std::vector<Step>> path(n+1);
    for (const auto &row : active) {
        if (row.size() != size_t(width-1)) continue;
        std::vector<Clause> pairs;
        for (int l : row) {
            auto pair = graph.consequences(l);
            if (pair.size() != 2 || !std::all_of(pair.begin(), pair.end(), [&](int t) {
                    return outputs[var_of(t)] && !inputs[var_of(t)];
                })) break;
            pairs.push_back(std::move(pair));
        }
        if (pairs.size() != row.size()) continue;
        for (size_t i = 0; i < row.size(); ++i) {
            int x = pairs[i][0], y = pairs[i][1];
            path[var_of(x)].push_back({x,y,row[i]});
            path[var_of(y)].push_back({y,x,row[i]});
        }
        break;
    }
    int endpoint = 0;
    for (int v = 1; v <= int(n); ++v)
        if (path[v].size() == 1) { endpoint = v; break; }
    need(endpoint);
    Clause last{path[endpoint][0].self};
    int prior = 0;
    while (int(last.size()) < width) {
        bool found = false;
        int x = var_of(last.back());
        for (auto step : path[x]) {
            if (step.self != last.back() || var_of(step.other) == prior) continue;
            last.push_back(-step.other);
            prior = x;
            s.inversions.push_back(step.indicator);
            found = true;
            break;
        }
        need(found);
    }
    s.wires.push_back(last);
    while (previous[var_of(last[0])]) {
        b.charge(width);
        need(s.wires.size() * last.size() <= n);
        for (int &l : last) {
            need(link[var_of(l)]);
            l = l > 0 ? link[l] : -link[-l];
        }
        s.wires.push_back(last);
    }
    std::reverse(s.wires.begin(), s.wires.end());
    Clause stage(n+1, -1), position(n+1);
    for (int t = 0; t < int(s.wires.size()); ++t)
        for (int i = 0; i < width; ++i) {
            int v = var_of(s.wires[t][i]);
            need(stage[v] == -1 && !visible[v]);
            stage[v] = t;
            position[v] = i;
        }
    for (auto &event : signals) {
        int x = var_of(event.in[0]), y = var_of(event.in[1]), t = stage[x];
        need(t >= 0 && t+1 < int(s.wires.size()) && stage[y] == t && x != y);
        int a = position[x], d = position[y];
        if (s.wires[t][a] != event.in[0]) std::swap(a,d);
        s.edges.push_back({t,a,d,event.guard,std::move(event.copies)});
    }

    // An unused channel can carry through an arbitrary bit. Find fixed
    // values satisfying its constraints independently of the strategy.
    Projection known = visible;
    for (const auto &frame : s.wires)
        for (int l : frame) known[var_of(l)] = true;
    for (const auto &edge : s.edges)
        for (int l : edge.copies) known[var_of(l)] = true;
    for (int l : s.inversions) known[var_of(l)] = true;
    Solver extra;
    extra.set("quiet", 1);
    Clause variables;
    for (const auto &row : active) {
        b.charge(row.size());
        bool any = false;
        for (int l : row) if (!known[var_of(l)]) {
            extra.add(l);
            variables.push_back(var_of(l));
            any = true;
        }
        if (any) extra.add(0);
    }
    if (!variables.empty()) {
        expect(extra, true, b);
        for (int v : variables) s.fixed[v] = extra.val(v) > 0 ? v : -v;
    }
}

// A SAT query verifies a proposed Skolem strategy. Every hidden variable
// has one explicit definition or a fixed value. The definitions used for
// each layer are total for every matching, which is checked separately.
class Check {
    Solver solver;
    int fresh;
    const Projection &visible;
    Projection bound;
    Budget &budget;

    int conjunction(const Clause &xs) {
        budget.charge(1 + 3*xs.size());
        int out = ++fresh;
        Clause reverse{out};
        for (int x : xs) {
            add(solver, {-out,x});
            reverse.push_back(-x);
        }
        add(solver, reverse);
        return out;
    }
    void claim(int l) {
        int v = var_of(l);
        need(l && !visible[v] && !bound[v]);
        bound[v] = 1;
    }
    void bind(int l, int value) {
        claim(l);
        add(solver, {-l,value});
        add(solver, {l,-value});
    }
    void legal(const Strategy &s) {
        for (const auto &term : s.invalid) {
            budget.charge(term.size());
            for (size_t i = 1; i < term.size(); ++i) solver.add(-term[i]);
            solver.add(0);
        }
    }
    void verify(const Clauses &source, const Clause &defaults) {
        for (int v = 1; v < int(visible.size()); ++v) {
            if (visible[v] || bound[v]) continue;
            need(var_of(defaults[v]) == v);
            add(solver, {defaults[v]});
        }
        // Some original clause must be false in a counterexample.
        Clause bad;
        for (const auto &row : source) {
            Clause neg;
            for (int l : row) neg.push_back(-l);
            bad.push_back(conjunction(neg));
        }
        add(solver, bad);
        expect(solver, false, budget);
    }

public:
    Check(const Projection &p, Budget &b) : fresh(int(p.size())-1), visible(p), bound(p.size()), budget(b) {
        solver.set("quiet", 1);
        budget.charge(p.size());
    }

    void matching(const Strategy &s) {
        legal(s);
        Clauses incident(visible.size());
        for (const auto &e : s.edges) {
            incident[var_of(s.wires[e.layer][e.from])].push_back(e.guard);
            incident[var_of(s.wires[e.layer][e.to])].push_back(e.guard);
        }
        Clause collision;
        for (const auto &guards : incident)
            for (size_t i = 0; i < guards.size(); ++i)
                for (size_t j = 0; j < i; ++j) {
                    need(collision.size() < (1U << 20));
                    collision.push_back(conjunction({guards[i], guards[j]}));
                }
        add(solver, collision);
        expect(solver, false, budget);
    }

    void invalid(const Strategy &s, const Clauses &source) {
        Clause any;
        for (const auto &term : s.invalid) {
            bind(term.front(), conjunction(Clause(term.begin()+1,term.end())));
            any.push_back(term.front());
        }
        add(solver, any);
        verify(source, s.off);
    }

    void counterexample(const Strategy &s, const Clauses &source) {
        legal(s);
        for (int l : s.wires.front()) claim(l); // free binary input vector
        Clauses rises(visible.size()), falls(visible.size());
        for (const auto &e : s.edges) {
            const auto &old = s.wires[e.layer];
            const auto &next = s.wires[e.layer+1];
            int swap = conjunction({e.guard, old[e.from], -old[e.to]});
            for (int l : e.copies) bind(l, swap);
            add(solver, {-swap, -next[e.from]});
            add(solver, {-swap, next[e.to]});
            falls[var_of(old[e.from])].push_back(swap);
            rises[var_of(old[e.to])].push_back(swap);
        }
        for (size_t t = 1; t < s.wires.size(); ++t) {
            for (size_t i = 0; i < s.wires[t].size(); ++i) {
                int x = s.wires[t-1][i], y = s.wires[t][i];
                claim(y);
                auto &down = falls[var_of(x)], &up = rises[var_of(x)];
                down.push_back(-x);
                down.push_back(y);
                up.push_back(x);
                up.push_back(-y);
                add(solver, down);
                add(solver, up);
            }
        }
        const auto &last = s.wires.back();
        for (size_t i = 0; i < s.inversions.size(); ++i)
            bind(s.inversions[i], conjunction({last[i], -last[i+1]}));
        add(solver, s.inversions);
        verify(source, s.fixed);
    }
};

inline bool covers(unsigned n, const Clauses &source, const Projection &visible,
                   Budget &budget, Strategy &s) try {
    if (!within_limits(n, source) || visible.size() != n+1) return false;
    auto active = separate(n, source, visible, s, budget);
    decode(n, active, visible, s, budget);
    int width = int(s.wires[0].size()), depth = int(s.wires.size())-1;
    if (!layer_bound::Backward(width, budget).impossible(depth, s.sizes)) return false;
    Check(visible,budget).matching(s);
    Check(visible,budget).invalid(s, source);
    Check(visible,budget).counterexample(s, source);
    return true;
} catch (const Decline &) {
    return false;
} catch (const OutOfBudget &) {
    return false;
} catch (const std::bad_alloc &) {
    return false;
}

} // namespace GanakInt::order_witness
