// SPDX-License-Identifier: MIT
#pragma once

#include "word_compact.hpp"
#include "concrete.hpp"
#include <unordered_map>
#include "../circuit/bdd.hpp"
#include <bit>
#include <memory>
#include <numeric>

namespace GanakInt::control::word_order {
using Ref = Bdd::Ref;
using Word = std::vector<Ref>;
struct Machine {
    Compiler &c;
    Budget &b;
    unsigned levels = 0;
    struct Gate {
        Clause inputs, outputs, vars;
        Clauses rows;
        ConcreteProgram program;
        std::unordered_map<uint64_t, int> memo;
    };
    std::vector<Gate> ops;
    Clause pin;
    Word val, pos, neg;
    std::unique_ptr<Bdd> dd;
    std::map<Word, int> index;
    std::vector<Word> words;
    // Only equality lookups and size checks. No decision depends on
    // iteration order or the number of hash buckets.
    struct StateHash {
        size_t operator()(const Clause &key) const noexcept {
            uint64_t h = 1;
            for (int x : key) h = h * 1000003 + unsigned(x);
            return h;
        }
    };
    std::unordered_map<Clause, mpz_class, StateHash> states;
    std::map<int, mpz_class> scores;
    std::map<Ref, mpz_class> counts;
    size_t calls = 0;

    unsigned prepare() {
        for (auto &r : c.circuit)
            if (r.size() == 1) pin[var_of(r[0])] = r[0];
        for (auto [x, y] : c.aliases)
            if (!pin[x] && !pin[y]) ++levels;
        require(levels <= 128);
        return levels;
    }
    Machine(Compiler &compiler)
        : c(compiler), b(c.b), pin(c.n + 1), val(c.n + 1, UINT32_MAX), pos(c.n + 1), neg(c.n + 1),
          dd(std::make_unique<Bdd>(prepare(), 3500000, b)) {}

    // Choose nearby source bits consecutively in the BDD. Derive a
    // peripheral starting point and distances from the data clauses.
    // This is only an ordering heuristic. All values remain distinct.
    void order_sources() {
        if (levels < 3) return;
        std::vector<std::pair<int, int>> open;
        for (auto [x, y] : c.aliases)
            if (!pin[x] && !pin[y]) open.emplace_back(x, y);
        Clauses use(c.n + 1);
        for (unsigned i = 0; i < c.circuit.size(); ++i)
            for (int l : c.circuit[i]) use[var_of(l)].push_back(i);
        uint64_t best = 0;
        Clause order(c.n + 1);
        for (auto [x, y] : open) {
            b.charge(c.n + c.circuit.size());
            Clause dist(c.n + 1, -1), todo{x, y};
            std::vector<uint8_t> visited(c.circuit.size());
            dist[x] = dist[y] = 0;
            for (size_t j = 0; j < todo.size(); ++j) {
                int v = todo[j];
                b.charge(1 + use[v].size());
                for (int i : use[v]) {
                    if (visited[i]) continue;
                    visited[i] = 1;
                    b.charge(c.circuit[i].size());
                    for (int l : c.circuit[i]) {
                        int w = var_of(l);
                        if (dist[w] >= 0) continue;
                        dist[w] = dist[v] + 1;
                        todo.push_back(w);
                    }
                }
            }
            uint64_t score = 0;
            for (auto [a, d] : open) {
                if (dist[a] < 0 || (dist[d] >= 0 && dist[d] < dist[a])) dist[a] = dist[d];
                if (dist[a] >= 0) score += dist[a];
            }
            if (score > best) {
                best = score;
                order = std::move(dist);
            }
        }
        std::stable_sort(c.aliases.begin(), c.aliases.end(),
                         [&](auto a, auto d) { return order[a.first] < order[d.first]; });
    }

    void split() {
        order_sources();
        ops.resize(c.drivers.size() + 1);
        DisjointSets parts(c.n + 1);
        for (auto &r : c.circuit)
            for (int x : r) parts.join(var_of(x), var_of(r[0]));
        auto attach = [&](Gate &g, int label) {
            g.outputs = c.ports[label];
            for (int x : c.inputs)
                if (c.owner[x] == label) g.inputs.push_back(x);
            require(g.inputs.size() <= 2);
            for (int x : g.outputs) parts.join(x, g.outputs.front());
            for (int i : g.inputs)
                for (int x : c.ports[i]) parts.join(x, g.outputs.front());
        };
        for (unsigned i = 0; i < c.drivers.size(); ++i) attach(ops[i], c.drivers[i]);
        attach(ops.back(), c.result);
        Clause who(c.n + 1, -1);
        for (unsigned i = 0; i < ops.size(); ++i) {
            int &v = who[parts.find(ops[i].outputs.front())];
            require(v < 0);
            v = i;
        }
        // Terminal units, including isolated constants, may also
        // live in components without an attached word.
        for (auto &r : c.circuit) {
            int j = who[parts.find(var_of(r.front()))];
            if (j < 0) j = ops.size() - 1;
            ops[j].rows.push_back(r);
            for (int l : r) ops[j].vars.push_back(var_of(l));
        }
        unsigned next = 0;
        for (auto it = c.aliases.rbegin(); it != c.aliases.rend(); ++it) {
            auto [x, y] = *it;
            int fixed = pin[x] ? pin[x] : pin[y];
            val[x] = val[y] = fixed ? unsigned(fixed > 0) : dd->variable(next++);
        }
        for (auto &op : ops) {
            auto &v = op.vars;
            std::sort(v.begin(), v.end());
            v.erase(std::unique(v.begin(), v.end()), v.end());
            std::erase_if(v, [&](int x) { return val[x] != UINT32_MAX; });
            for (int x : op.outputs) require(std::binary_search(v.begin(), v.end(), x));
        }
        // Verify ownership even for equal-operand choices that the
        // feasibility filter will discard without evaluating the operator.
        if (!c.assertions.empty())
            for (unsigned i = 0; i < c.drivers.size(); ++i) {
                const auto &vars = ops[i].vars;
                for (int x : c.assertions[c.drivers[i]])
                    require(std::binary_search(vars.begin(), vars.end(), var_of(x)));
            }
    }

    // Retain canonical word roots and discard intermediate operations.
    // IDs in the dynamic program name words, never internal BDD nodes.
    void collect() {
        b.charge(dd->size());
        auto fresh = std::make_unique<Bdd>(levels, 3500000, b);
        Word remap(dd->size(), UINT32_MAX);
        auto copy = [&](auto &self, Ref f) -> Ref {
            if (f <= 1) return f;
            Ref &z = remap[f];
            if (z == UINT32_MAX) {
                Ref l = self(self, dd->low(f)), h = self(self, dd->high(f));
                z = fresh->ite(fresh->variable(dd->level(f)), h, l);
            }
            return z;
        };
        index.clear();
        counts.clear();
        for (auto [x, y] : c.aliases) val[x] = val[y] = copy(copy, val[x]);
        for (unsigned i = 0; i < words.size(); ++i) {
            for (auto &x : words[i]) x = copy(copy, x);
            index.emplace(words[i], i);
        }
        require(!fresh->over() && fresh->size() < 2200000);
        dd.swap(fresh);
    }

    // Propagate pointwise when a bit has different proofs on different
    // input regions. A clause forces a literal on the intersection of
    // the regions where each of its other literals is known false.
    void partial_forces(const Gate &op) {
        for (int i = 0; i < 256; ++i) {
            bool changed = false;
            for (const auto &row : op.rows) {
                b.charge(1 + row.size() * row.size());
                for (int l : row) {
                    int v = var_of(l);
                    if (val[v] != UINT32_MAX) continue;
                    Ref force = 1;
                    for (int x : row)
                        if (x != l) {
                            int w = var_of(x);
                            Ref bad = val[w] == UINT32_MAX ? (x < 0 ? pos[w] : neg[w])
                                                           : (x < 0 ? val[w] : dd->lnot(val[w]));
                            force = dd->land(force, bad);
                            if (!force) break;
                        }
                    Ref &dest = l > 0 ? pos[v] : neg[v];
                    Ref old = dest;
                    dest = dd->lor(dest, force);
                    if (dest != old) {
                        changed = true;
                        require(dd->land(pos[v], neg[v]) == 0);
                        if (dd->lor(pos[v], neg[v]) == 1) val[v] = pos[v];
                    }
                }
            }
            require(!dd->over());
            if (!changed) break;
        }
        for (int v : op.vars) require(val[v] != UINT32_MAX);
        for (const auto &row : op.rows) {
            Ref sat = 0;
            b.charge(row.size() + 1);
            for (int x : row) sat = dd->lor(sat, x < 0 ? dd->lnot(val[-x]) : val[x]);
            require(sat == 1 && !dd->over());
        }
    }

    // A bit is defined only when the conditions forcing its values
    // are complementary. Check all remaining clauses for existence.
    void propagate(const Gate &op) {
        Clause todo(op.rows.size());
        std::iota(todo.begin(), todo.end(), 0);
        while (!todo.empty()) {
            b.charge(1 + todo.size());
            bool changed = false;
            size_t kept = 0;
            for (int i : todo) {
                const auto &r = op.rows[i];
                b.charge(r.size());
                int x = 0;
                for (int l : r)
                    if (val[var_of(l)] == UINT32_MAX) {
                        if (x) {
                            x = INT32_MAX;
                            break;
                        }
                        x = l;
                    }
                if (x == INT32_MAX) {
                    todo[kept++] = i;
                    continue;
                }
                Ref force = 1;
                for (int l : r)
                    if (l != x) {
                        Ref v = val[var_of(l)];
                        force = dd->land(force, l < 0 ? v : dd->lnot(v));
                    }
                if (!x) {
                    require(!force);
                    continue;
                }
                int v = var_of(x);
                auto &e = x > 0 ? pos[v] : neg[v];
                e = dd->lor(e, force);
                if (dd->lor(pos[v], neg[v]) == 1) {
                    require(!dd->land(pos[v], neg[v]));
                    val[v] = pos[v];
                    changed = true;
                }
            }
            require(!dd->over());
            if (!changed && kept) {
                partial_forces(op);
                break;
            }
            todo.resize(kept);
        }
        for (int x : op.vars) require(val[x] != UINT32_MAX);
    }

    int run(unsigned id, int a = -1, int d = -1) {
        auto &op = ops[id];
        uint64_t key = (uint64_t(uint32_t(a)) << 32) | uint32_t(d);
        auto it = op.memo.find(key);
        if (it != op.memo.end()) return it->second;
        if (dd->size() > 2600000) collect();
        ++calls;
        require(calls <= 2200000);
        if (!op.program.complete)
            for (int x : op.vars) {
                val[x] = UINT32_MAX;
                pos[x] = neg[x] = 0;
            }
        for (unsigned i = 0; i < op.inputs.size(); ++i) {
            auto &g = c.ports[op.inputs[i]];
            const auto &word = words[i ? d : a];
            for (unsigned k = 0; k < g.size(); ++k) val[g[k]] = word[k];
        }
        if (op.program.complete)
            op.program.evaluate(val, b);
        else
            propagate(op);
        if (!c.assertions.empty() && id < c.drivers.size() && a == d)
            for (int x : c.assertions[c.drivers[id]]) {
                require(val[var_of(x)] == unsigned(x > 0));
            }
        Word out;
        for (int x : op.outputs) out.push_back(val[x]);
        auto [p, fresh] = index.emplace(out, int(words.size()));
        if (fresh) words.push_back(std::move(out));
        require(words.size() * (128 + 8 * c.ports[c.result].size()) < 48000000);
        op.memo.emplace(key, p->second);
        return p->second;
    }

    mpz_class solutions(Ref root) {
        if (root < 2) return mpz_class(root);
        auto p = counts.find(root);
        if (p != counts.end()) return p->second;
        b.charge();
        require(counts.size() < 250000);
        mpz_class z = 0;
        for (Ref child : {dd->low(root), dd->high(root)})
            z += solutions(child) << (dd->level(child) - dd->level(root) - 1);
        counts.emplace(root, z);
        return z;
    }
    int target = -1;
    const mpz_class &score(int id) {
        auto it = scores.find(id);
        if (it != scores.end()) return it->second;
        Ref root = 1;
        for (unsigned i = 0; i < words[id].size(); ++i) {
            Ref x = words[id][i], y = words[target][i];
            root = dd->land(root, dd->ite(x, y, dd->lnot(y)));
            if (!root) break;
        }
        require(!dd->over());
        mpz_class z = solutions(root) << dd->level(root);
        return scores.emplace(id, std::move(z)).first->second;
    }

    // Keep an independent concrete projection. If no completion
    // satisfies its target, the full branch contributes zero.
    Clause lanes, projected;
    std::unique_ptr<Compiler> concrete;
    std::unique_ptr<Machine> filter;
    std::unordered_map<Clause, bool, StateHash> viable;
    void prepare_filter() {
        if (c.allowed.empty()) return;
        DisjointSets parts(c.n + 1);
        for (auto &r : c.circuit)
            for (int x : r) parts.join(var_of(x), var_of(r[0]));
        auto &out = c.ports[c.result];
        for (auto &p : c.ports)
            if (!p.empty()) {
                require(p.size() == out.size());
                for (size_t j = 0; j < p.size(); ++j) parts.join(out[j], p[j]);
            }
        Clause fixed(c.n + 1);
        for (int x : out) fixed[parts.find(x)] = 1;
        for (auto [x, y] : c.aliases) fixed[parts.find(x)] = fixed[parts.find(y)] = 0;
        for (unsigned j = 0; j < out.size(); ++j)
            if (fixed[parts.find(out[j])]) lanes.push_back(j);
        if (lanes.empty()) return;
        concrete = std::make_unique<Compiler>(c.f, Clause{}, b);
        auto &p = *concrete;
        p.n = c.n;
        p.drivers = c.drivers;
        p.owner = c.owner;
        p.inputs = c.inputs;
        p.allowed = c.allowed;
        p.result = c.result;
        p.ports.resize(c.ports.size());
        for (unsigned i = 0; i < c.ports.size(); ++i)
            if (!c.ports[i].empty())
                for (int h : lanes) p.ports[i].push_back(c.ports[i][h]);
        for (auto &r : c.circuit)
            if (fixed[parts.find(var_of(r.front()))]) p.circuit.push_back(r);
        filter = std::make_unique<Machine>(p);
        filter->split();
        for (auto &op : filter->ops) {
            Clause known(p.n + 1);
            for (int i : op.inputs)
                for (int v : p.ports[i]) known[v] = 1;
            op.program.compile(op.rows, op.vars, std::move(known), b);
        }
        filter->target = filter->run(p.drivers.size());
    }
    int project(int id) {
        if (id < 0) return -1;
        if (projected.size() <= unsigned(id)) projected.resize(id + 1, -1);
        int &v = projected[id];
        if (v < 0) {
            Word w;
            for (int i : lanes) {
                auto x = words[id][i];
                require(x <= 1);
                w.push_back(x);
            }
            auto [p, fresh] = filter->index.emplace(w, int(filter->words.size()));
            if (fresh) filter->words.push_back(std::move(w));
            v = p->second;
        }
        return v;
    }
    bool matches(unsigned i, int a, int d) { return run(i, a, d) == target; }

    // With two operators left, test pairs of older ranks only
    // once. Each penultimate result adds only pairs containing it.
    bool finishes(unsigned i, const Clause &seen, int extra = -1) {
        unsigned k = ops[i].inputs.size();
        if (extra >= 0) {
            b.charge(2 + 2 * seen.size());
            if (!k) return false;
            if (k == 1) return matches(i, extra, -1);
            if (matches(i, extra, extra)) return true;
            for (int x : seen)
                if (matches(i, x, extra) || matches(i, extra, x)) return true;
            return false;
        }
        unsigned na = k ? seen.size() : 1, nd = k > 1 ? seen.size() : 1;
        b.charge(1 + na * nd);
        for (unsigned x = 0; x < na; ++x)
            for (unsigned y = 0; y < nd; ++y)
                if (matches(i, k ? seen[x] : -1, k > 1 ? seen[y] : -1)) return true;
        return false;
    }
    bool possible(unsigned mask, const Clause &seen) {
        if (std::has_single_bit(mask)) {
            unsigned i = std::countr_zero(mask);
            return c.allowed[c.drivers[i]] && finishes(i, seen);
        }
        Clause key = seen;
        key.push_back(mask);
        auto it = viable.find(key);
        if (it != viable.end()) return it->second;
        b.charge(seen.size() + 1);
        bool ok = false;
        for (unsigned left = mask; left && !ok; left &= left - 1) {
            unsigned i = std::countr_zero(left), next = mask ^ (1u << i);
            bool single = std::has_single_bit(next);
            unsigned last = std::countr_zero(next);
            if (single && !c.allowed[c.drivers[last]]) continue;
            if (single && finishes(last, seen)) {
                ok = true;
                break;
            }
            Clause generated;
            unsigned k = ops[i].inputs.size();
            unsigned na = k ? seen.size() : 1, nd = k > 1 ? seen.size() : 1;
            b.charge(1 + na * nd);
            for (unsigned x = 0; x < na && !ok; ++x)
                for (unsigned y = 0; y < nd && !ok; ++y) {
                    int z = run(i, k ? seen[x] : -1, k > 1 ? seen[y] : -1);
                    b.charge(generated.size());
                    if (std::find(generated.begin(), generated.end(), z) != generated.end()) continue;
                    generated.push_back(z);
                    if (single)
                        ok = finishes(last, seen, z);
                    else {
                        Clause more = seen;
                        auto at = std::lower_bound(more.begin(), more.end(), z);
                        if (at == more.end() || *at != z) more.insert(at, z);
                        ok = possible(next, more);
                    }
                }
        }
        if (viable.size() < 1'000'000) viable.emplace(std::move(key), ok);
        return ok;
    }
    // Aggregate operand ranks with identical values. Their choices are
    // still independent, even when both refer to the same earlier rank.
    // Prefixes yielding the same new word have identical descendants.
    mpz_class visit(unsigned mask, const Clause &seen, int previous = -1, unsigned at = 0) {
        Clause key = seen;
        key.push_back(mask);
        if (!std::has_single_bit(mask)) {
            auto it = states.find(key);
            if (it != states.end()) return it->second;
        }
        b.charge(1 + seen.size());
        mpz_class sum = 0;
        Clause projected_seen;
        bool subset = filter && std::popcount(mask) <= 4 && !std::has_single_bit(mask);
        if (subset) {
            for (int x : seen) projected_seen.push_back(project(x));
            std::sort(projected_seen.begin(), projected_seen.end());
            projected_seen.erase(std::unique(projected_seen.begin(), projected_seen.end()),
                                 projected_seen.end());
        }
        for (unsigned left = mask; left; left &= left - 1) {
            unsigned i = std::countr_zero(left), next = mask ^ (1u << i);
            if (!next && !c.allowed.empty() && !c.allowed[c.drivers[i]]) continue;
            const auto &g = ops[i].inputs;
            unsigned k = g.size();
            unsigned na = k ? seen.size() : 1, nd = k > 1 ? seen.size() : 1;
            b.charge(1 + na * nd * (8 + seen.size()));
            std::vector<std::pair<int, int>> choices;
            std::vector<std::pair<int, bool>> eligibility;
            bool block = !next && previous >= 0 && !c.blocked_last.empty();
            for (unsigned x = 0, endx; x < na; x = endx) {
                int a = k ? seen[x] : -1;
                for (endx = x + 1; endx < na && seen[endx] == a; ++endx) {
                }
                unsigned mx = endx - x;
                if (block && k && x <= at && at < endx && c.blocked_last[g[0]][previous]) --mx;
                if (!mx) continue;
                for (unsigned y = 0, endy; y < nd; y = endy) {
                    int d = k > 1 ? seen[y] : -1;
                    for (endy = y + 1; endy < nd && seen[endy] == d; ++endy) {
                    }
                    unsigned my = endy - y;
                    if (block && k > 1 && y <= at && at < endy && c.blocked_last[g[1]][previous]) --my;
                    if (!my) continue;
                    if (subset) {
                        int z = filter->run(i, project(a), project(d));
                        auto p = std::find_if(eligibility.begin(), eligibility.end(),
                                              [&](const auto &v) { return v.first == z; });
                        if (p == eligibility.end()) {
                            Clause more = projected_seen;
                            auto h = std::lower_bound(more.begin(), more.end(), z);
                            if (h == more.end() || *h != z) more.insert(h, z);
                            bool ok = filter->possible(next, more);
                            eligibility.emplace_back(z, ok);
                            if (!ok) continue;
                        } else if (!p->second)
                            continue;
                    }
                    int weight = mx * my;
                    if (!next) {
                        if (filter && !filter->matches(i, project(a), project(d))) continue;
                        const auto &n = score(run(i, a, d));
                        mpz_addmul_ui(sum.get_mpz_t(), n.get_mpz_t(), weight);
                    } else {
                        int z = run(i, a, d);
                        auto p = std::find_if(choices.begin(), choices.end(),
                                              [&](const auto &v) { return v.first == z; });
                        if (p == choices.end())
                            choices.emplace_back(z, weight);
                        else
                            p->second += weight;
                    }
                }
            }
            for (auto [z, weight] : choices) {
                Clause more = seen;
                auto it = more.insert(std::lower_bound(more.begin(), more.end(), z), z);
                auto n = visit(next, more, c.drivers[i], it - more.begin());
                mpz_addmul_ui(sum.get_mpz_t(), n.get_mpz_t(), weight);
            }
        }
        // Only the last step can depend on the identity and position
        // of the previous driver. Never cache that step by multiset.
        if (!std::has_single_bit(mask) && states.size() < 850000) states.emplace(std::move(key), sum);
        return sum;
    }

    mpz_class solve() {
        split();
        target = run(ops.size() - 1);
        prepare_filter();
        return visit((1u << c.drivers.size()) - 1, {}) << c.free;
    }
};

// Expanded CNF only. Every position, input operand and unused variable
// remains counted. A missed pattern or exhausted limit discards the sum.
inline std::optional<mpz_class> count(const Formula &f, const Clause &guards, unsigned holes, Budget &budget,
                                      std::string &detail) {
    if (!within_limits(f.n, f.clauses) || f.n > 60000 || guards.empty() || guards.size() > 512 ||
        f.clauses.size() > 200000)
        return {};
    budget.charge(f.n + guards.size() + f.clauses.size());
    try {
        Clause seen(f.n + 1);
        for (int x : guards) {
            require(x > 0 && x <= int(f.n) && !seen[x]);
            seen[x] = 1;
        }
        for (const auto &row : f.clauses) {
            int last = 0;
            budget.charge(row.size() + 1);
            for (int x : row) {
                require(x && x >= -int(f.n) && x <= int(f.n) && var_of(x) > last);
                last = var_of(x);
            }
        }
        Compiler c(f, guards, budget);
        try {
            auto rows = c.separate(holes);
            c.tables(rows);
            c.topology();
            c.wiring();
        } catch (const Unsupported &) {
            Formula restored;
            Clause coords;
            auto layout = [&](const Formula &cnf, const Clause &cuts, bool recover) {
                Compact candidate(cnf, cuts, budget);
                auto ids = candidate.separate(holes, recover);
                for (int t : cuts) require(!candidate.tails[t].empty());
                candidate.tables(ids, recover);
                candidate.compact_topology();
                candidate.compact_wiring();
                return candidate;
            };
            auto alternative = [&]() {
                try {
                    return layout(f, guards, false);
                } catch (const Unsupported &) {
                    Compact probe(f, guards, budget);
                    probe.separate(holes, true);
                    require(probe.restore(restored, coords));
                    return layout(restored, coords, true);
                }
            }();
            Machine compact(alternative);
            auto z = compact.solve();
            detail = "compact drivers=" + std::to_string(alternative.drivers.size()) +
                     " states=" + std::to_string(compact.states.size()) +
                     " words=" + std::to_string(compact.words.size());
            return z;
        }
        Machine m(c);
        auto z = m.solve();
        detail = "order drivers=" + std::to_string(c.drivers.size()) +
                 " states=" + std::to_string(m.states.size()) + " words=" + std::to_string(m.words.size());
        return z;
    } catch (const Unsupported &) {
        detail = "unsupported word ordering";
        return {};
    }
}
} // namespace GanakInt::control::word_order
