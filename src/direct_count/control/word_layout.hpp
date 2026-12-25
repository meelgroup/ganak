// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/disjoint_sets.hpp"
#include "../circuit/formula.hpp"
#include <map>
#include <numeric>
#include <set>

namespace GanakInt::control::word_order {
using namespace circuit;
struct Unsupported {};
inline void require(bool test) {
    if (!test) throw Unsupported{};
}

struct Relation {
    Clause labels, nodes, rows, indicators;
    // -1 is an impossible point, zero means all guards disabled, and
    // a positive entry denotes the unique active (false) indicator.
    // In a recovered unary table -2 means undetermined. Every such
    // entry must be proved unreachable by the order constraints.
    Clause table;
};

struct Compiler {
    const Formula &f;
    Budget &b;
    unsigned n;
    Clause guards, fixed, belong, control, active;
    Clauses uses, bits, tails, ports;
    std::map<Clause, Relation> relations;
    Clause drivers, inputs, owner;
    int external = -1;
    unsigned free = 0;
    Compiler(const Formula &formula, const Clause &coords, Budget &budget)
        : f(formula), b(budget), n(f.n), guards(coords), fixed(n + 1), belong(n + 1, -1), control(n + 1),
          active(n + 1), uses(n + 1), tails(n + 1) {}

    bool propagate(const Clause &ids) {
        size_t changed;
        do {
            changed = 0;
            for (int i : ids) {
                const auto &r = f.clauses[i];
                b.charge(r.size() + 1);
                int open = 0;
                bool skip = false;
                for (int l : r) {
                    int x = fixed[var_of(l)];
                    if (x == -l) continue;
                    if (x || open) {
                        skip = true;
                        break;
                    }
                    open = l;
                }
                if (!skip) {
                    if (!open) return false;
                    fixed[var_of(open)] = open;
                    ++changed;
                }
            }
        } while (changed);
        return true;
    }

    // Extract the control side of the cut and guess label bits from
    // shared comparison scopes. This only proposes a decomposition.
    Clause separate(unsigned holes, bool recover = false) {
        Clause is_guard(n + 1), cut(f.clauses.size()), root(n + 1);
        for (int t : guards) is_guard[t] = 1;
        DisjointSets sets(n + 1);
        for (unsigned i = 0; i < f.clauses.size(); ++i) {
            const auto &r = f.clauses[i];
            require(!r.empty());
            b.charge(1 + 4 * r.size());
            if (r.size() == 2 && r.back() > 0 && is_guard[r.back()])
                cut[i] = r.back();
            else
                for (int x : r) sets.join(var_of(x), var_of(r[0]));
            for (int x : r) uses[var_of(x)].push_back(i);
        }
        for (int t : guards) root[sets.find(t)] = 1;
        for (unsigned v = 1; v <= n; ++v) {
            control[v] = root[sets.find(v)];
            if (uses[v].empty()) ++free;
        }
        require(free >= holes);
        free -= holes;
        Clause rows;
        for (unsigned i = 0; i < f.clauses.size(); ++i) {
            int v = var_of(f.clauses[i][0]);
            if (control[v])
                rows.push_back(i);
            else if (cut[i])
                tails[cut[i]].push_back(-f.clauses[i][0]);
        }
        require(propagate(rows));
        Clauses support(n + 1), direct;
        for (int t : guards) {
            require(recover || !tails[t].empty());
            Clause base;
            for (int i : uses[t]) {
                const auto &r = f.clauses[i];
                if (r.back() == -t) base = r;
            }
            require(!base.empty());
            int skip = t;
            if (base.size() == 2) {
                int v = var_of(base.front());
                b.charge(1 + uses[v].size());
                for (int i : uses[v])
                    if (f.clauses[i].size() > base.size()) base = f.clauses[i];
                skip = v;
            }
            std::set<int> scope;
            b.charge(1 + base.size());
            for (int l : base)
                if (var_of(l) != skip) {
                    int v = var_of(l);
                    b.charge(1 + uses[v].size());
                    int found = 0;
                    std::set<int> local;
                    for (int i : uses[v]) {
                        const auto &r = f.clauses[i];
                        if (r.size() != 3) continue;
                        for (int x : r)
                            if (var_of(x) != v && !fixed[var_of(x)]) local.insert(var_of(x));
                        ++found;
                    }
                    if (found == 4)
                        scope.insert(local.begin(), local.end());
                    else if (!fixed[v])
                        scope.insert(v);
                }
            if (scope.size() >= 6)
                for (int x : scope) support[x].push_back(t);
            else if (scope.size() >= 3)
                direct.emplace_back(scope.begin(), scope.end());
            // A direct comparison with a constant may have other uses
            // of its input bits in short gates.
            Clause raw;
            for (int l : base)
                if (var_of(l) != skip && !fixed[var_of(l)]) raw.push_back(var_of(l));
            if (raw.size() >= 3) direct.push_back(raw);
        }
        std::map<Clause, Clause> classes;
        for (unsigned v = 1; v <= n; ++v)
            if (support[v].size() >= 3) classes[support[v]].push_back(v);
        for (auto &[k, g] : classes)
            if (g.size() >= 3 && g.size() <= 5) bits.push_back(g);
        std::sort(bits.begin(), bits.end());
        for (unsigned i = 0; i < bits.size(); ++i)
            for (int x : bits[i]) belong[x] = i;
        for (auto g : direct) {
            if (g.size() < 3 || g.size() > 5) continue;
            bool extra = true;
            for (int x : g)
                if (belong[x] >= 0 || uses[x].size() < 12) extra = false;
            if (extra) {
                for (int x : g) belong[x] = bits.size();
                bits.push_back(g);
            }
        }
        require(bits.size() >= 5 && bits.size() <= 32);
        for (auto &g : bits) require(g.size() >= 3 && g.size() <= 5);
        // An omitted high bit can still be recovered from a full
        // domain exclusion. This is a proposal, checked by tables().
        if (recover)
            for (int i = 0; i < int(bits.size()); ++i) {
                auto &g = bits[i];
                if (g.size() >= 5) continue;
                std::set<int> extra;
                b.charge(1 + 6 * uses[g.front()].size());
                for (int row : uses[g.front()]) {
                    const auto &r = f.clauses[row];
                    if (r.size() != g.size() + 1) continue;
                    int found = 0, v = 0;
                    for (int x : r) {
                        if (belong[var_of(x)] == i)
                            ++found;
                        else
                            v = var_of(x);
                    }
                    if (found == int(g.size()) && belong[v] < 0 && !fixed[v] && !is_guard[v]) extra.insert(v);
                }
                if (extra.size() == 1) {
                    g.push_back(*extra.begin());
                    belong[g.back()] = i;
                }
            }
        return rows;
    }

    // A folded equality against a constant word can leave only one
    // implication. Guess its target from the other short guards' XOR
    // inputs. Restore the entire equality only if this one literal
    // forces all other guessed target coordinates by unit propagation.
    bool restore(Formula &out, Clause &coords) {
        b.charge(n + f.clauses.size());
        Clause hits(n + 1);
        for (int t : guards) {
            b.charge(1 + 2 * uses[t].size());
            bool short_base = false;
            for (int i : uses[t]) {
                const auto &r = f.clauses[i];
                short_base |= r.back() == -t && r.size() <= 3;
            }
            if (!short_base) continue;
            for (int i : uses[t]) {
                const auto &r = f.clauses[i];
                if (r.size() != 2 || r.back() != t) continue;
                int v = var_of(r.front());
                if (belong[v] >= 0) continue;
                b.charge(1 + uses[v].size());
                int row = -1, count = 0;
                for (int j : uses[v])
                    if (f.clauses[j].size() == 3) {
                        row = j;
                        ++count;
                    }
                if (count == 4)
                    for (int x : f.clauses[row])
                        if (var_of(x) != v) ++hits[var_of(x)];
            }
        }
        Clause target;
        for (unsigned v = 1; v <= n; ++v)
            if (hits[v] >= 3 && belong[v] < 0) target.push_back(v);
        if (target.size() < 2 || target.size() > 192) return false;
        for (unsigned i = 0; i < f.clauses.size(); ++i) {
            const auto &r = f.clauses[i];
            if (r.size() != 3) continue;
            Clause base;
            int force = 0;
            for (int l : r) {
                if (belong[var_of(l)] >= 0)
                    base.push_back(l);
                else if (hits[var_of(l)] >= 3)
                    force = l;
            }
            if (base.size() != 2 || !force || belong[var_of(base[0])] != belong[var_of(base[1])]) continue;
            Clause rows(f.clauses.size());
            std::iota(rows.begin(), rows.end(), 0);
            std::fill(fixed.begin(), fixed.end(), 0);
            fixed[var_of(force)] = force;
            require(propagate(rows));
            for (int x : target) require(fixed[x]);
            // force itself belongs to target. Its guarded clause is
            // preserved and all added guarded literals are consequences.
            // The new indicator is the OR of base, so it is unique.
            out = f;
            coords = guards;
            int t = ++out.n;
            coords.push_back(t);
            for (int x : base) out.clauses.push_back({-x, t});
            base.push_back(-t);
            out.clauses[i] = std::move(base);
            for (int x : target) out.clauses.push_back({fixed[x], t});
            return true;
        }
        return false;
    }

    // Delete label bits from the control incidence graph. Check every
    // local truth table, proving that each allowed point determines all
    // remaining auxiliaries, including the actual signed switch values.
    void tables(const Clause &rows, bool recover = false) {
        DisjointSets sets(n + 1);
        auto aux = [&](int v) { return !fixed[v] && belong[v] < 0; };
        for (int i : rows) {
            int first = 0;
            for (int l : f.clauses[i])
                if (aux(var_of(l))) {
                    if (first) sets.join(first, var_of(l));
                    first = var_of(l);
                }
        }
        std::map<int, std::set<int>> scope;
        for (int i : rows) {
            int root = 0;
            for (int l : f.clauses[i])
                if (aux(var_of(l))) root = sets.find(var_of(l));
            if (root)
                for (int l : f.clauses[i])
                    if (belong[var_of(l)] >= 0) scope[root].insert(belong[var_of(l)]);
        }
        for (int i : rows) {
            std::set<int> s;
            for (int l : f.clauses[i]) {
                int v = var_of(l);
                if (aux(v)) {
                    s = scope[sets.find(v)];
                    break;
                }
                if (belong[v] >= 0) s.insert(belong[v]);
            }
            require(s.size() <= 2);
            Clause labels(s.begin(), s.end());
            auto &rel = relations[labels];
            rel.labels = labels;
            rel.rows.push_back(i);
        }
        for (unsigned x = 1; x <= n; ++x)
            if (control[x] && aux(x)) {
                auto &s = scope[sets.find(x)];
                relations[Clause(s.begin(), s.end())].nodes.push_back(x);
            }
        for (int t : guards) {
            require(belong[t] < 0);
            if (fixed[t]) {
                require(fixed[t] == t);
                continue;
            }
            auto &s = scope[sets.find(t)];
            relations[Clause(s.begin(), s.end())].indicators.push_back(t);
        }
        for (size_t sz = 0; sz <= 2; ++sz)
            for (auto &[labels, r] : relations) {
                if (labels.size() != sz) continue;
                unsigned size = 1;
                for (int k : labels) size <<= bits[k].size();
                r.table.assign(size, -1);
                for (unsigned point = 0; point < size; ++point) {
                    // Unary exclusions also prove every extension of the pair impossible.
                    if (sz == 2) {
                        require(relations.contains({labels[0]}) && relations.contains({labels[1]}));
                        unsigned width = 1u << bits[labels[0]].size();
                        if (relations.at({labels[0]}).table[point % width] == -1 ||
                            relations.at({labels[1]}).table[point / width] == -1)
                            continue;
                    }
                    unsigned bit = 0;
                    for (int k : labels)
                        for (int x : bits[k]) fixed[x] = (point >> bit++ & 1) ? x : -x;
                    if (propagate(r.rows)) {
                        bool complete = true;
                        for (int x : r.nodes) complete &= fixed[x] != 0;
                        require(complete || (recover && sz == 1));
                        int t = 0;
                        for (int v : r.indicators)
                            if (fixed[v] < 0) {
                                require(!t);
                                t = v;
                            }
                        r.table[point] = complete ? t : -2;
                    }
                    for (int x : r.nodes) fixed[x] = 0;
                    for (int k : labels)
                        for (int x : bits[k]) fixed[x] = 0;
                }
            }
    }

    // A word in the exact quotient is identified by its incident guard
    // set. The permutation and operand ranks are proposals, checked at
    // every unary and binary domain point before any count is attempted.
    int result = -1, source = -1, special = 0;
    Clauses incident;
    // Only the compact encoding can exclude drivers at the last
    // position or attach a constraint to equal operand selections.
    Clause allowed;
    Clauses blocked_last;
    Clauses assertions;

    void topology() {
        int count = int(bits.size());
        result = count;
        source = count + 1;
        incident.resize(count + 2);
        owner.assign(count, -1);
        auto unary = [&](int i, int v) {
            auto it = relations.find({i});
            return it == relations.end() ? 0 : it->second.table[v];
        };
        auto pair = [&](int i, int j, int x, int y) {
            if (i > j) {
                std::swap(i, j);
                std::swap(x, y);
            }
            auto it = relations.find({i, j});
            return it == relations.end() ? 0 : it->second.table[x + (y << bits[i].size())];
        };
        auto add = [&](int i, int j, int t) {
            require(t > 0 && !active[t]);
            active[t] = 1;
            incident[i].push_back(t);
            incident[j].push_back(t);
        };
        b.charge(1 + count * count * 1024ULL);
        // Derive the numbering from the pair relations, independently of
        // signs and bit order. Verify all pairs below before using it.
        Clauses legal(count);
        int k = -1;
        for (int i = 0; i < count; ++i) {
            require(relations.contains({i}));
            int selected = 0;
            for (int x = 0; x < (1 << bits[i].size()); ++x) {
                int t = unary(i, x);
                if (t >= 0) legal[i].push_back(x);
                selected += t > 0;
            }
            require(selected <= 1);
            if (selected)
                ++k;
            else
                inputs.push_back(i);
        }
        // Exactly one marked label has an extra point, reserved for the
        // source. The other marked labels can be the final driver.
        require(k >= 3 && k <= 12 && !inputs.empty());
        for (int i = 0; i < count; ++i) {
            bool operand = std::find(inputs.begin(), inputs.end(), i) != inputs.end();
            if (int(legal[i].size()) == k + 1) {
                require(!operand && external < 0);
                external = i;
            } else {
                require(int(legal[i].size()) == k);
                if (!operand) drivers.push_back(i);
            }
        }
        require(external >= 0 && int(drivers.size()) == k);
        Clauses code(count, Clause(k + 1, -1));
        auto assign = [&](int i, int rank, int x) {
            require(rank >= 1 && rank <= k && code[i][rank] < 0);
            code[i][rank] = x;
        };
        for (int i : inputs) {
            for (int j : drivers) {
                int blocked = 0;
                for (int x : legal[i])
                    for (int y : legal[j]) blocked += pair(i, j, x, y) < 0;
                if (!blocked) continue;
                require(owner[i] < 0);
                owner[i] = j;
                for (int x : legal[i]) {
                    int rank = 0;
                    for (int y : legal[j]) rank += pair(i, j, x, y) < 0;
                    assign(i, rank, x);
                }
            }
            require(owner[i] >= 0);
        }
        int a = inputs.front();
        for (int j : drivers) {
            for (int y : legal[j]) {
                int rank = int(j == owner[a]);
                for (int x = 1; x <= k; ++x) {
                    int t = pair(a, j, code[a][x], y);
                    rank += j == owner[a] ? int(t >= 0) : (t > 0 ? x : 0);
                }
                assign(j, rank, y);
            }
            for (int x = 1; x < k; ++x) require(!unary(j, code[j][x]));
            add(j, result, unary(j, code[j][k]));
        }
        for (int i : drivers)
            for (int j : drivers)
                if (i < j)
                    for (int x = 1; x <= k; ++x)
                        for (int y = 1; y <= k; ++y)
                            require(pair(i, j, code[i][x], code[j][y]) == (x == y ? -1 : 0));

        // Every rank is occupied. A non-source point must conflict with
        // every possible occupant of at least one rank.
        int zero = -1;
        for (int y : legal[external]) {
            if (int t = unary(external, y)) {
                special = t;
                add(external, source, t);
                zero = y;
                for (int j : drivers)
                    for (int x = 1; x <= k; ++x) require(pair(j, external, code[j][x], zero) == 0);
            } else {
                bool excluded = false;
                for (int x = 1; x <= k; ++x) {
                    bool conflict = true;
                    for (int j : drivers) conflict &= pair(j, external, code[j][x], y) < 0;
                    excluded |= conflict;
                }
                require(excluded);
            }
        }
        require(zero >= 0);
        for (int i : inputs) {
            for (int x : legal[i]) require(pair(i, external, x, zero) == 0);
            for (int j : drivers) {
                bool before = owner[i] == j;
                int t = pair(i, j, code[i][1], code[j][1]);
                if (!before) add(i, j, t);
                for (int x = 1; x <= k; ++x)
                    for (int y = 1; y <= k; ++y) {
                        int expected = before ? (x < y ? 0 : -1) : (x == y ? t : 0);
                        require(pair(i, j, code[i][x], code[j][y]) == expected);
                    }
            }
            for (int j : inputs)
                if (i < j) {
                    int t = pair(i, j, code[i][1], code[j][1]);
                    add(i, j, t);
                    for (int x = 1; x <= k; ++x)
                        for (int y = 1; y <= k; ++y)
                            require(pair(i, j, code[i][x], code[j][y]) == (x == y ? t : 0));
                }
        }
        for (auto &r : incident) std::sort(r.begin(), r.end());
    }

    // Prove all active guarded equality edges bit for bit. Private XOR
    // results disappear. A result used by the data circuit retains the
    // original four-clause definition there as well.
    Clauses circuit;
    std::vector<std::pair<int, int>> aliases;
    void wiring() {
        Clauses signature(n + 1);
        Clause removed(f.clauses.size()), output(n + 1), boundary(n + 1, -1);
        std::map<int, std::vector<std::pair<int, int>>> links;
        for (int t : guards)
            for (int v : tails[t]) output[var_of(v)] = 1;
        for (int t : guards)
            for (int lit : tails[t]) {
                int v = var_of(lit);
                b.charge(1 + uses[v].size());
                // The same XOR bit can also be the output of a data
                // operation. Prefer endpoints used in many comparisons.
                // Verify their complete incidence after making the choice.
                std::map<std::pair<int, int>, unsigned> masks;
                Clause proof;
                bool shared = false;
                for (int i : uses[v]) {
                    const auto &r = f.clauses[i];
                    if (r.size() == 2 && r[0] == -lit && r[1] == t) {
                        removed[i] = 1;
                        continue;
                    }
                    if (r.size() != 3) {
                        shared = true;
                        continue;
                    }
                    int x = 0, y = 0, p = 0;
                    for (int l : r) {
                        if (var_of(l) != v) (x ? y : x) = var_of(l);
                        p = 2 * p + (l < 0);
                    }
                    if (output[x] || output[y]) {
                        shared = true;
                        continue;
                    }
                    masks[{x, y}] |= 1u << p;
                    proof.push_back(i);
                }
                int a = 0, d = 0;
                unsigned mask = 0;
                size_t best = 0;
                for (auto [pair, parity] : masks) {
                    if (parity != 0x96 && parity != 0x69) continue;
                    auto [x, y] = pair;
                    size_t score = std::min(uses[x].size(), uses[y].size());
                    if (score > best) {
                        a = x;
                        d = y;
                        mask = parity;
                        best = score;
                    }
                }
                require(mask);
                if (!shared && masks.size() == 1) {
                    for (int i : proof) removed[i] = 1;
                    output[v] = 2;
                }
                if (active[t]) {
                    bool flip = (lit < 0) != (mask == 0x69);
                    links[t].emplace_back(a, flip ? -d : d);
                    signature[a].push_back(t);
                    signature[d].push_back(t);
                }
            }
        std::map<Clause, int> by_scope;
        ports.resize(incident.size());
        for (int i = 0; i < int(incident.size()); ++i)
            if (i != source && i != external) {
                require(!incident[i].empty() && !by_scope.contains(incident[i]));
                by_scope[incident[i]] = i;
            }
        for (unsigned x = 1; x <= n; ++x)
            if (!signature[x].empty()) {
                auto &s = signature[x];
                std::sort(s.begin(), s.end());
                if (s == incident[external]) continue;
                require(by_scope.contains(s));
                int i = by_scope.at(s);
                boundary[x] = i;
                ports[i].push_back(x);
            }
        size_t width = ports[result].size();
        require(width && width <= 256);
        for (int i = 0; i < int(ports.size()); ++i)
            if (i != source && i != external) require(ports[i].size() == width);
        // Follow equality edges from the result to assign bit positions.
        // Each component must hit every participating port exactly once.
        // A signed edge permits an inverted encoding of either endpoint.
        Clauses edges(n + 1);
        Clause lane(n + 1), sign(n + 1);
        for (auto &[t, pairs] : links) {
            require(pairs.size() == width);
            for (auto [x, y] : pairs) {
                int d = var_of(y);
                if (t == special) {
                    require(signature[x] == incident[external] && signature[d] == incident[external]);
                    aliases.emplace_back(x, d);
                    sign[x] = 1;
                    sign[d] = y > 0 ? 1 : -1;
                } else {
                    require(boundary[x] >= 0 && boundary[d] >= 0 && boundary[x] != boundary[d]);
                    edges[x].push_back(y);
                    edges[d].push_back(y > 0 ? x : -x);
                }
            }
        }
        require(aliases.size() == width);
        for (size_t h = 0; h < width; ++h) {
            int root = ports[result][h];
            require(!lane[root]);
            lane[root] = int(h) + 1;
            sign[root] = 1;
            Clause stack{root};
            while (!stack.empty()) {
                int x = stack.back();
                stack.pop_back();
                b.charge(1 + edges[x].size());
                for (int l : edges[x]) {
                    int d = var_of(l), parity = l > 0 ? sign[x] : -sign[x];
                    if (lane[d]) {
                        require(lane[d] == lane[root] && sign[d] == parity);
                    } else {
                        sign[d] = parity;
                        lane[d] = lane[root];
                        stack.push_back(d);
                    }
                }
            }
        }
        for (auto &port : ports) {
            std::sort(port.begin(), port.end(), [&](int a, int d) { return lane[a] < lane[d]; });
            for (unsigned i = 0; i < port.size(); ++i) require(lane[port[i]] == int(i) + 1);
        }
        for (unsigned i = 0; i < f.clauses.size(); ++i) {
            if (removed[i] || control[var_of(f.clauses[i][0])]) continue;
            auto &row = circuit.emplace_back(f.clauses[i]);
            for (int &l : row)
                if (sign[var_of(l)] < 0) l = -l;
        }
        Clause covered(n + 1);
        for (auto &r : circuit)
            for (int l : r) covered[var_of(l)] = 1;
        for (unsigned i = 1; i <= n; ++i)
            if (!control[i] && !uses[i].empty() && !covered[i] && signature[i].empty())
                require(output[i] == 2);
    }
};

} // namespace GanakInt::control::word_order
