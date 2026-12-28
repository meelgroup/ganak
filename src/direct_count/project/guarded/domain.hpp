// SPDX-License-Identifier: MIT
#pragma once

#include "common.hpp"

namespace GanakInt::guarded::detail {
// Signed union-find. Each equivalence class containing any sampled
// variable contributes one Boolean choice, unless fixed to a constant.
struct Aliases {
    Row link;
    explicit Aliases(int n) : link(n + 1) { std::iota(link.begin(), link.end(), 0); }
    int get(int x) {
        int v = abs(x), s = sign(x);
        while (link[v] != v) {
            link[v] = sign(link[v]) * link[abs(link[v])];
            s *= sign(link[v]);
            v = abs(link[v]);
        }
        return s * v;
    }
    void join(int x, int y) {
        x = get(x);
        y = get(y);
        require(x != -y, "inconsistent-alias");
        if (abs(x) > abs(y)) std::swap(x, y);
        link[abs(x)] = sign(x) * y;
    }
};

struct Formula {
    int n;
    std::set<Row> rows;
    std::vector<bool> shown;
    uint32_t free_shown = 0;
    Formula(const ArjunNS::SimplifiedCNF &f, Metrics &m) {
        // Root compaction has a size and density threshold. Make this
        // recognition independent of both thresholds and of variable IDs.
        // Sort the support so adding gaps preserves all downstream orders.
        std::vector<uint32_t> support;
        for (const auto &cl : f.get_clauses()) {
            m.charge(m.scan, 1 + cl.size());
            require(cl.size() <= 256, "clause-width");
            require(m.scan <= 2'000'000, "literal-limit");
            for (auto x : cl) support.push_back(x.var());
        }
        std::sort(support.begin(), support.end());
        support.erase(std::unique(support.begin(), support.end()), support.end());
        require(support.size() <= 65'536, "active-variable-limit");
        n = int(support.size());
        shown.resize(n + 1);
        auto id = [&](uint32_t v) {
            auto pos = std::lower_bound(support.begin(), support.end(), v);
            return pos == support.end() || *pos != v ? 0 : int(pos - support.begin()) + 1;
        };
        Row active;
        for (auto v : f.get_sampl_vars()) {
            m.charge(m.scan);
            int k = id(v);
            if (!k) ++free_shown;
            else active.push_back(k);
            require(m.count_all || active.size() <= 192, "active-projection-limit");
        }
        Clauses todo;
        todo.reserve(f.get_clauses().size());
        for (const auto &cl : f.get_clauses()) {
            todo.emplace_back();
            todo.back().reserve(cl.size());
            m.charge(m.scan, 1 + cl.size());
            for (auto x : cl) todo.back().push_back(x.sign() ? -id(x.var()) : id(x.var()));
        }
        Aliases a(n + 1);
        simplify(a, todo, m);
        // An entire sampled equivalence class can also disappear when
        // its last clause is simplified. Count a free class only once.
        std::vector<bool> live(n + 1);
        for (const auto &cl : rows)
            for (int x : cl) live[abs(x)] = true;
        for (int v : active) {
            int k = abs(a.get(v));
            if (k != n + 1) shown[k] = true;
        }
        for (int v = 1; v <= n; ++v) if (shown[v] && !live[v]) {
            ++free_shown;
            shown[v] = false;
        }
    }
    Formula(int vars, Clauses todo, Aliases &a, Metrics &m) : n(vars), shown(n + 1) {
        simplify(a, todo, m);
    }
    void simplify(Aliases &a, Clauses &todo, Metrics &m) {
        auto &work = m.simplify;
        const auto start = work;
        const int one = n + 1;
        for (;;) {
            bool again = false;
            for (auto &c : todo) {
                m.charge(work, 1 + c.size());
                require(work - start <= 16'000'000, "simplification-limit");
                for (int &x : c) x = a.get(x);
                std::sort(c.begin(), c.end());
                c.erase(std::unique(c.begin(), c.end()), c.end());
                if (std::any_of(c.begin(), c.end(), [&](int x) {
                        return x == one || std::binary_search(c.begin(), c.end(), -x);
                    })) continue;
                if (!c.empty() && c.front() == -one) c.erase(c.begin());
                require(!c.empty(), "empty-clause");
                if (c.size() == 1) {
                    a.join(c.front(), one);
                    again = true;
                } else if (c.size() == 2 && rows.contains({-c[1], -c[0]})) {
                    a.join(c[0], -c[1]);
                    again = true;
                } else rows.insert(c);
            }
            if (!again) break;
            todo.assign(rows.begin(), rows.end());
            rows.clear();
        }
    }
};

// A ternary parity constraint consists of all four clauses obtained
// by flipping an even number of signs. Detection and cut construction
// must use the same test.
inline bool parity_definition(const std::set<Row> &rows, const Row &cl, std::set<Row> *used = nullptr) {
    if (cl.size() != 3) return false;
    std::array<Row, 3> other;
    for (int i = 0; i < 3; ++i) {
        auto &alt = other[i];
        alt = cl;
        for (int j = 0; j < 3; ++j) if (j != i) alt[j] *= -1;
        std::sort(alt.begin(), alt.end());
        if (!rows.contains(alt)) return false;
    }
    if (used) {
        used->insert(cl);
        used->insert(other.begin(), other.end());
    }
    return true;
}

// A cut may pass through a *defined* wire. Remove only entire Boolean
// equivalences, then evaluate these wires wherever else they occur.
struct Cut {
    Formula &f;
    Clauses expr;
    Row orient;
    std::vector<bool> parity;
    bool known(int x) const { return f.shown[abs(x)] || orient[abs(x)]; }
    Cut(Formula &formula, Metrics &m) : f(formula), expr(f.n + 1), orient(f.n + 1), parity(f.n + 1) {
        std::set<Row> used;
        for (const auto &c : f.rows) {
            m.charge(m.cut, 1 + c.size());
            if (c.size() != 3) continue;
            int v = 0, missing = 0;
            Row args;
            for (int x : c) {
                if (f.shown[abs(x)]) args.push_back(abs(x));
                else { ++missing; v = abs(x); }
            }
            if (missing != 1 || known(v)) continue;
            if (!parity_definition(f.rows, c, &used)) continue;
            expr[v] = std::move(args);
            orient[v] = -sign(c[0]) * sign(c[1]) * sign(c[2]);
            parity[v] = true;
        }
        for (const auto &c : f.rows) {
            m.charge(m.cut, 1 + c.size());
            if (c.size() < 3) continue;
            int head = 0, missing = 0;
            Row args;
            for (int x : c) {
                if (f.shown[abs(x)] || parity[abs(x)]) args.push_back(x);
                else { ++missing; head = x; }
            }
            if (missing != 1 || known(head)) continue;
            Clauses def;
            for (int x : args) {
                Row bin{std::min(-head, -x), std::max(-head, -x)};
                if (f.rows.contains(bin)) def.push_back(bin);
            }
            if (def.size() != args.size()) continue;
            used.insert(c);
            used.insert(def.begin(), def.end());
            expr[abs(head)] = std::move(args);
            orient[abs(head)] = -sign(head);
        }
        for (const auto &c : used) f.rows.erase(c);
    }
    void dependencies(int x, std::set<int> &s) const {
        int v = abs(x);
        if (f.shown[v]) s.insert(v);
        else for (int y : expr[v]) dependencies(y, s);
    }
    int value(int x, const Row &val) const {
        int v = abs(x);
        if (!orient[v]) return sign(x) * val[v];
        bool yes = false;
        for (int y : expr[v]) {
            bool bit = value(y, val) > 0;
            yes = parity[v] ? yes != bit : yes || bit;
        }
        return sign(x) * orient[v] * (yes ? 1 : -1);
    }
};

struct Pair {
    std::vector<Domain> allow;
    std::vector<std::vector<Mask>> guards;
    bool constrained = false;
    bool guarded = false;
};

struct CSP {
    std::vector<Row> words;
    std::vector<Domain> domain;
    std::vector<std::vector<Mask>> unary;
    std::vector<std::vector<Pair>> pairs;
    Row assumptions;
    Clauses residual;
    int size(int i) const { return 1 << words[i].size(); }
    int n() const { return int(words.size()); }

    // Components share only evaluated wires. A small component is
    // tabulated only if propagation decides every entry conclusively.
    bool local(const Clauses &cs, const Cut &cut, Row &val, Metrics &m, bool reachable = true) {
        auto &work = m.table;
        Row trail;
        bool conflict = false, change = true, open = false;
        while (change && !conflict) {
            change = open = false;
            for (const auto &c : cs) {
                int unit = 0, free = 0;
                bool sat = false;
                for (int x : c) {
                    m.charge(work, 1 + cut.expr[abs(x)].size());
                    require(work < 20'000'000, "local-work-limit");
                    int v = cut.value(x, val);
                    if (v > 0) { sat = true; break; }
                    if (!v) { ++free; unit = x; }
                }
                if (sat) continue;
                if (!free) { conflict = true; break; }
                if (free == 1) {
                    require(!cut.known(unit));
                    val[abs(unit)] = sign(unit);
                    trail.push_back(abs(unit));
                    change = true;
                } else open = true;
            }
        }
        require(conflict || !open, "incomplete-propagation");
        // For ordinary counting the local hidden assignment itself
        // must be forced by the table entry.
        if (m.count_all && reachable && !conflict) {
            for (const auto &cl : cs) for (int x : cl) {
                m.charge(m.proof);
                require(cut.known(x) || val[abs(x)], "nonunique-local");
            }
        }
        for (int v : trail) val[v] = 0;
        return !conflict;
    }

    struct Link { Row tests; int bit; };
    std::vector<Link> extract(const Cut &cut, const Clauses &component,
                              std::vector<Row> *incidence = nullptr) {
        std::vector<Link> guards;
        for (const auto &c : component) {
            Row tests;
            int hidden = 0, hidden_count = 0;
            for (int x : c) {
                if (cut.known(x)) tests.push_back(x);
                else { hidden = x; ++hidden_count; }
            }
            if (tests.empty()) { residual.push_back(c); continue; }
            require(hidden_count == 1, "multi-literal-link");
            require(guards.size() < 1024, "guard-limit");
            std::set<int> deps;
            for (int t : tests) cut.dependencies(t, deps);
            if (incidence) for (int v : deps) (*incidence)[v].push_back(int(guards.size()));
            // Different guards can activate the same signed consequence.
            // Keep their incidence separate, but share the query bit.
            auto it = std::find(assumptions.begin(), assumptions.end(), hidden);
            guards.push_back({std::move(tests), int(it - assumptions.begin())});
            if (it == assumptions.end()) assumptions.push_back(hidden);
            require(assumptions.size() <= Mask{}.size(), "activation-limit");
        }
        require(!guards.empty(), "no-guards");

        return guards;
    }

    CSP() = default;
    CSP(const Cut &cut, Metrics &m, std::vector<CSP> &peers) {
        auto &work = m.table;
        // Split on the cut. In the large component every mixed clause
        // must be (visible expression OR one residual literal). Thus a
        // tuple has a witness iff the residual under its mask is SAT.
        const auto &f = cut.f;
        Aliases parts(f.n);
        for (const auto &c : f.rows) {
            m.charge(m.cut, 1 + c.size());
            int first = 0;
            for (int x : c) if (!cut.known(x)) {
                if (first) parts.join(first, abs(x));
                else first = abs(x);
            }
        }
        std::map<int, Clauses> groups;
        int next = 0, big = 0;
        size_t largest = 0;
        for (const auto &c : f.rows) {
            m.charge(m.cut, 1 + c.size());
            int id = 0;
            for (int x : c) if (!cut.known(x)) { id = parts.get(abs(x)); break; }
            auto &cs = groups[id ? id : --next];
            cs.push_back(c);
            if (id && cs.size() > largest) { largest = cs.size(); big = id; }
        }
        require(big != 0, "no-hidden-component");
        std::vector<Row> incidence(f.n + 1);
        auto guards = extract(cut, groups.at(big), &incidence);
        groups.erase(big);

        // Bits with identical incidence form a small domain. This is
        // a grouping heuristic only; no word semantics are assumed.
        std::map<Row, Row> rows;
        for (int v = 1; v <= f.n; ++v) if (f.shown[v]) {
            require(!incidence[v].empty(), "unlinked-projection");
            rows[incidence[v]].push_back(v);
        }
        // Simplification can drop one bit from a single guard. If
        // the first partition is too wide, propose a merge only when
        // there is a unique enclosing signature one guard larger.
        // Every table below is still derived from the exact formulas.
        if (rows.size() > max_words && rows.size() <= 2*max_words) {
            for (auto it = rows.begin(); it != rows.end(); ) {
                auto match = rows.end();
                const auto &sig = it->first;
                for (auto j = rows.begin(); j != rows.end(); ++j) {
                    const auto &other = j->first;
                    if (other.size() != sig.size()+1 || j->second.size()+it->second.size() > 5) continue;
                    if (!std::includes(other.begin(), other.end(), sig.begin(), sig.end())) continue;
                    if (match != rows.end()) { match = rows.end(); break; }
                    match = j;
                }
                if (match == rows.end()) { ++it; continue; }
                match->second.insert(match->second.end(),it->second.begin(),it->second.end());
                it = rows.erase(it);
            }
        }
        require(!rows.empty(), "no-active-projection");
        require(rows.size() <= max_words, "word-count-limit");
        Row word(f.n + 1, -1), val(f.n + 1);
        for (const auto &[sig, vars] : rows) {
            require(vars.size() <= 5, "word-width-limit");
            for (int v : vars) word[v] = n();
            words.push_back(vars);
        }
        pairs.resize(n());
        for (int i = 0; i < n(); ++i) {
            domain.push_back(~Domain(0) >> (32 - size(i)));
            unary.emplace_back(size(i));
            pairs[i].resize(n());
        }
        for (int i = 0; i < n(); ++i)
            for (int j = 0; j < n(); ++j) pairs[i][j].allow.assign(size(i), domain[j]);

        auto assign = [&](int i, int a) {
            for (int v : words[i]) { val[v] = (a & 1) ? 1 : -1; a >>= 1; }
        };
        std::vector<const Clauses *> other;
        auto tabulate = [&](CSP &target, const Clauses &cs, int g) {
            std::set<int> deps, scope;
            for (const auto &c : cs)
                for (int x : c) cut.dependencies(x, deps);
            for (int v : deps) scope.insert(word[v]);
            if (g < 0 && scope.size() > 2) {
                // A second wide component must be checked against the
                // same control words, never discarded as a local table.
                require(other.size() < 7, "component-count-limit");
                other.push_back(&cs);
                return;
            }
            require(scope.size() <= 2, "nonbinary-scope");
            if (scope.empty()) {
                require(g < 0 && local(cs, cut, val, m), "infeasible-local-component");
                return;
            }
            int i = *scope.begin(), j = *scope.rbegin();
            if (i != j && g >= 0) {
                for (auto [x, y] : {std::pair{i,j}, std::pair{j,i}}) {
                    auto &p = target.pairs[x][y];
                    if (!p.guarded) p.guards.assign(size(x), std::vector<Mask>(size(y)));
                    p.guarded = true;
                }
            }
            for (int a = 0; a < size(i); ++a) {
                assign(i, a);
                for (int b = 0; b < (i == j ? 1 : size(j)); ++b) {
                    if (i != j) assign(j, b);
                    if (g >= 0) {
                        if (std::any_of(cs.front().begin(), cs.front().end(), [&](int x) {
                                m.charge(work, 1 + cut.expr[abs(x)].size());
                                require(work < 40'000'000, "table-work-limit");
                                return cut.value(x,val) > 0;
                            })) continue;
                        if (i == j) target.unary[i][a].set(g);
                        else {
                            target.pairs[i][j].guards[a][b].set(g);
                            target.pairs[j][i].guards[b][a].set(g);
                        }
                    } else {
                        // An excluded entry cannot contribute a model.
                        // Still compute its hard relation for alignment.
                        bool reachable = ((domain[i] >> a) & 1) &&
                                         (i == j || ((domain[j] >> b) & 1));
                        if (local(cs, cut, val, m, reachable)) continue;
                        if (i == j) domain[i] &= ~(Domain(1) << a);
                        else {
                            pairs[i][j].constrained = pairs[j][i].constrained = true;
                            pairs[i][j].allow[a] &= ~(Domain(1) << b);
                            pairs[j][i].allow[b] &= ~(Domain(1) << a);
                        }
                    }
                }
            }
        };
        for (const auto &[id, cs] : groups) tabulate(*this, cs, -1);
        for (auto component : other) {
            CSP &peer = peers.emplace_back();
            peer.words = words;
            peer.domain = domain;
            peer.pairs = pairs;
            peer.unary = unary;
            for (const auto &g : peer.extract(cut, *component))
                tabulate(peer, {g.tests}, g.bit);
        }
        for (const auto &g : guards) tabulate(*this, {g.tests}, g.bit);
    }
};

// Activation variables A occur only negatively. For each distinct
// assumption h, add (!A or h) and leave A free unless queried. Existential
// resolution on any other variable preserves the set of feasible masks.
// Keeping at most one activation per clause lets us recover all activations
// supported by the same model by testing their clauses independently.
struct Residual {
    Clauses pool;
    std::vector<std::set<int>> occ;
    int n;
    Metrics &metrics;
    uint64_t &work;
    // Set after loading the pool, so the initial clauses do not use up
    // the elimination allowance.
    uint64_t limit = 0;
    auto &list(int x) { return occ[2 * abs(x) + (x < 0)]; }
    void add(const Row &cl) {
        metrics.charge(work, 1 + cl.size());
        for (int x : cl) list(x).insert(int(pool.size()));
        pool.push_back(cl);
    }
    // Two extensions of the same assignment differing on v would
    // have to satisfy every clause containing v even after deleting
    // both polarities of v. Refuting that conjunction proves uniqueness.
    // Ignore activated clauses to make the proof hold for every mask.
    // Own counter: metrics.proof is shared with control guessing and
    // local checks, which must not use up the uniqueness allowance.
    uint64_t uniqueness_work = 0;
    bool refute(const Clauses &cs, Row &val, int depth) {
        for (;;) {
            bool changed = false;
            int split = 0;
            for (const auto &cl : cs) {
                metrics.charge(metrics.proof, cl.size() + 1);
                uniqueness_work += cl.size() + 1;
                require(uniqueness_work <= 20'000'000, "uniqueness-limit");
                int unit = 0, free = 0;
                bool sat = false;
                for (int x : cl) {
                    if (val[abs(x)] == sign(x)) { sat = true; break; }
                    if (!val[abs(x)]) { unit = x; ++free; }
                }
                if (sat) continue;
                if (!free) return true;
                if (free == 1) { val[abs(unit)] = sign(unit); changed = true; }
                else split = unit;
            }
            if (changed) continue;
            if (!split || !depth) return false;
            auto other = val;
            val[abs(split)] = 1;
            other[abs(split)] = -1;
            return refute(cs,val,depth-1) && refute(cs,other,depth-1);
        }
    }
    bool unique_extension(int v) {
        Clauses cs;
        std::map<int,int> vars;
        for (int lit : {v,-v}) for (int id : list(lit)) {
            metrics.charge(metrics.proof, 1 + pool[id].size());
            if (pool[id].front() < -n) continue;
            cs.emplace_back();
            for (int x : pool[id]) if (abs(x) != v) {
                auto k = vars.emplace(abs(x), int(vars.size()+1)).first->second;
                cs.back().push_back(sign(x)*k);
            }
        }
        Row val(vars.size()+1);
        return refute(cs,val,5);
    }
    std::vector<bool> eliminated;
    void eliminate(int v, bool tautologies_only = false) {
        const auto &pos = list(v), &neg = list(-v);
        size_t count = pos.size() + neg.size();
        if (!count || count > 128 || pos.size() * neg.size() > 128) return;
        std::set<Row> resolvents;
        for (int a : pos) for (int b : neg) {
            const Row &p = pool[a], &q = pool[b];
            metrics.charge(work, 1 + p.size() + q.size());
            if (work > limit) return;
            Row r;
            std::set_union(p.begin(), p.end(), q.begin(), q.end(), std::back_inserter(r));
            r.erase(std::remove_if(r.begin(), r.end(), [v](int x) { return abs(x) == v; }), r.end());
            if (std::any_of(r.begin(), r.end(), [&](int x) {
                    return x < 0 && std::binary_search(r.begin(), r.end(), -x);
                })) continue;
            if (tautologies_only || r.empty() || r.size() > 5 || (r.size() > 1 && r[1] < -n)) return;
            resolvents.insert(std::move(r));
            if (resolvents.size() > count) return;
        }
        if (metrics.count_all) {
            // An unproved elimination is optional: keep v in the pool,
            // where the forced-wire checks still have to determine it.
            if (!unique_extension(v)) return;
            eliminated[v] = true;
        }
        // No non-tautological resolvent was skipped. In particular,
        // zero resolvents includes the pure-literal case.
        for (int x : {v, -v}) while (!list(x).empty()) {
            int id = *list(x).begin();
            for (int y : pool[id]) list(y).erase(id);
            pool[id].clear();
        }
        for (const auto &cl : resolvents) add(cl);
    }
    Residual(const CSP &c, int vars, Metrics &m, bool preserve_circuit = false)
        : occ(2*(vars + c.assumptions.size()+1)), n(vars), metrics(m),
          work(m.resolution) {
        if (metrics.count_all) eliminated.resize(n+1);
        for (const auto &cl : c.residual) add(cl);
        int a = vars;
        for (int h : c.assumptions) add({-++a, h});
        limit = work + 8'000'000;
        if (preserve_circuit) {
            // Expose simple equality checks while retaining definitions
            // that will be interpreted by the symbolic circuit checker.
            for (int h : c.assumptions) eliminate(abs(h));
            for (int pass = 0; pass < 3; ++pass) {
                for (int v = n; v && work < limit; --v) {
                    m.charge(m.cut);
                    const auto &p = list(v), &q = list(-v);
                    auto guarded = [&](int id) { return pool[id].front() < -n; };
                    bool touches = std::any_of(p.begin(), p.end(), guarded) ||
                                   std::any_of(q.begin(), q.end(), guarded);
                    if (!touches) eliminate(v, true);
                    else if (p.size() + q.size() <= 5) eliminate(v);
                }
            }
        } else {
            for (int pass = 0; pass < 2; ++pass)
                for (int i = n; i && work < limit; --i) {
                    m.charge(m.cut);
                    eliminate(i);
                }
        }
    }
};
} // namespace GanakInt::guarded::detail
