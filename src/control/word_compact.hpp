// SPDX-License-Identifier: MIT
#pragma once

#include "word_layout.hpp"
#include "../circuit/truth_table.hpp"

namespace GanakInt::control::word_order {

// The compact representation can merge coordinates of different words
// and replace a switched equality by a signed constant. Reconstruct
// distinct ports only after every switch has been verified.
struct Compact : Compiler {
    using Compiler::Compiler;
    std::map<int, std::pair<int, int>> pair_of;
    void compact_topology() {
        int count = int(bits.size());
        require(count >= 4 && count < 29);
        result = count;
        incident.resize(count + 1);
        owner.assign(count, -1);
        allowed.assign(count, 0);
        auto unary = [&](int i, int v) { return relations.at({i}).table[v]; };
        auto pair = [&](int i, int j, int x, int y) {
            if (i > j) {
                std::swap(i, j);
                std::swap(x, y);
            }
            return relations.at({i, j}).table[x + (y << bits[i].size())];
        };
        auto add = [&](int i, int j, int t) {
            require(t > 0 && !active[t]);
            active[t] = 1;
            incident[i].push_back(t);
            incident[j].push_back(t);
            pair_of[t] = {i, j};
        };
        // Driver pairs exclude equal positions. Each operand has just
        // one forbidden-pair neighbor, the operation that reads it.
        // Reconstruct point codes using those relations, then check every
        // pair. An unassigned point is accepted only with a proof that
        // some required relation forbids all of its extensions.
        require(!relations.contains({}) || relations.at({}).table[0] == 0);
        Clauses legal(count), forbidden(count);
        b.charge(1 + count * count * 2048ULL);
        for (int i = 0; i < count; ++i) {
            require(relations.contains({i}));
            for (int x = 0; x < (1 << bits[i].size()); ++x)
                if (unary(i, x) != -1) legal[i].push_back(x);
            for (int j = 0; j < i; ++j) {
                require(relations.contains({j, i}));
                bool blocked = false, switched = false;
                for (int x : legal[i])
                    for (int y : legal[j]) {
                        blocked |= pair(i, j, x, y) < 0;
                        switched |= pair(i, j, x, y) > 0;
                    }
                if (blocked && !switched) {
                    forbidden[i].push_back(j);
                    forbidden[j].push_back(i);
                }
            }
        }
        for (int i = 0; i < count; ++i) {
            if (forbidden[i].size() == 1) {
                inputs.push_back(i);
                owner[i] = forbidden[i].front();
            } else
                drivers.push_back(i);
        }
        int k = int(drivers.size()), source_label = -1;
        require(k >= 3 && k <= 12 && !inputs.empty());
        for (int i : inputs) require(owner[owner[i]] < 0);
        blocked_last.resize(count, Clause(count));
        for (int i : inputs) {
            int j = owner[i];
            std::erase_if(legal[i], [&](int x) {
                for (int y : legal[j])
                    if (pair(i, j, x, y) >= 0) return false;
                return true;
            });
        }
        Clauses code(count, Clause(k + 1, -1));
        for (int i : drivers) {
            for (int x : legal[i])
                if (int t = unary(i, x); t > 0) {
                    require(!allowed[i]);
                    add(i, result, t);
                    code[i][k] = x;
                    allowed[i] = 1;
                }
            if (std::find(owner.begin(), owner.end(), i) == owner.end() && (source_label < 0 || !allowed[i]))
                source_label = i;
        }
        require(source_label >= 0);
        int a = source_label, r = 0;
        for (int x : legal[a])
            if (x != code[a][k]) {
                require(++r < k);
                code[a][r] = x;
            }
        require(r == k - 1);
        for (int i = 0; i < count; ++i)
            if (i != a) {
                std::set<int> seen;
                for (int pos = 1; pos < k; ++pos) {
                    for (int x : legal[i]) {
                        int t = pair(a, i, code[a][pos], x);
                        if (owner[i] < 0 ? t < 0 : t > 0) {
                            require(code[i][pos] < 0 && x != code[i][k] && seen.insert(x).second);
                            code[i][pos] = x;
                        }
                    }
                    require(code[i][pos] >= 0);
                }
                for (int x : legal[i])
                    if (!seen.contains(x) && x != code[i][k]) {
                        bool excluded = false;
                        for (int j : forbidden[i]) {
                            bool possible = false;
                            for (int y : legal[j]) possible |= pair(i, j, x, y) >= 0;
                            excluded |= !possible;
                        }
                        require(excluded);
                    }
            }
        // An operand can use the first p-1 ranks of a driver at p.
        int operand = inputs.front(), dest = owner[operand];
        Clause rank(k);
        for (int p = 1; p < k; ++p) {
            int earlier = 0;
            for (int q = 1; q < k; ++q) earlier += pair(dest, operand, code[dest][p], code[operand][q]) >= 0;
            require(earlier + 1 < k && !rank[earlier + 1]);
            rank[earlier + 1] = p;
        }
        for (auto &row : code) {
            auto original = row;
            for (int p = 1; p < k; ++p) row[p] = original[rank[p]];
        }
        for (int i = 0; i < count; ++i) {
            for (int x = 1; x < k; ++x) {
                int v = unary(i, code[i][x]);
                // A driver with operands can never be first.
                require(v == 0 ||
                        (v == -2 && x == 1 && std::find(owner.begin(), owner.end(), i) != owner.end()));
            }
            for (int j = 0; j < i; ++j) {
                bool distinct = owner[i] < 0 && owner[j] < 0;
                bool before = owner[i] == j || owner[j] == i;
                int t = pair(i, j, code[i][1], code[j][1]);
                if (!distinct && !before) add(i, j, t);
                for (int x = 1; x < k + allowed[i]; ++x)
                    for (int y = 1; y < k + allowed[j]; ++y) {
                        int expected = 0;
                        if (before)
                            expected = (owner[i] == j ? x < y : x > y) ? 0 : -1;
                        else if (x == y)
                            expected = distinct ? -1 : t;
                        int actual = pair(i, j, code[i][x], code[j][y]);
                        if (actual == expected) continue;
                        require(actual == -1 && !before && (owner[i] < 0) != (owner[j] < 0));
                        int arg = owner[i] >= 0 ? i : j;
                        int drv = arg == i ? j : i;
                        int pos = arg == i ? x : y, other = arg == i ? y : x;
                        require(pos == k - 1 && other >= k - 1);
                        // Only the last driver can use rank k-1. Thus
                        // another driver cannot be at k in this case.
                        if (other == k - 1) blocked_last[arg][drv] = 1;
                    }
            }
        }
        require(pair_of.size() == guards.size());
    }

    struct Equality {
        int a, b, tag;
    };
    void compact_wiring() {
        Clause removed(f.clauses.size()), output(n + 1), boundary(n + 1, -1);
        std::map<int, std::vector<Equality>> links;
        for (int t : guards)
            for (int v : tails[t]) output[var_of(v)] = 1;
        for (int t : guards)
            for (int l : tails[t]) {
                int v = var_of(l);
                Clause proof;
                int a = 0, d = 0, mask = 0;
                bool private_gate = true;
                b.charge(uses[v].size());
                for (int i : uses[v]) {
                    const auto &r = f.clauses[i];
                    if (r.size() == 2 && r[0] == -l && r[1] == t) {
                        removed[i] = 1;
                        continue;
                    }
                    if (r.size() == 2 && r[1] > 0 && active[r[1]] && var_of(r[0]) == v) continue;
                    if (r.size() != 3) {
                        private_gate = false;
                        continue;
                    }
                    int x = 0, y = 0, p = 0;
                    for (int z : r) {
                        if (var_of(z) != v) (x ? y : x) = var_of(z);
                        p = 2 * p + (z < 0);
                    }
                    if (a && (x != a || y != d)) private_gate = false;
                    a = x;
                    d = y;
                    mask |= 1 << p;
                    proof.push_back(i);
                }
                if (private_gate && (mask == 0x96 || mask == 0x69)) {
                    output[v] = 2;
                    for (int i : proof) removed[i] = 1;
                    links[t].push_back({a, d, (l < 0) ^ (mask == 0x69)});
                } else
                    links[t].push_back({v, 0, l < 0});
            }
        for (auto &[t, rows] : links)
            for (auto [a, d, s] : rows) require(output[a] != 2 && output[d] != 2);
        // Each actual data coordinate belongs to one or two word ports.
        // Its parity incidence is the symmetric difference of their
        // guard sets. Membership is only a guess, validated below.
        Clause role(n + 1), tags(n + 1), used;
        std::vector<std::set<int>> signature(n + 1);
        auto isInput = [&](int i) { return i != result && owner[i] >= 0; };
        auto redundant = [&](int t) {
            auto [i, j] = pair_of.at(t);
            return isInput(i) && isInput(j);
        };
        for (auto &[t, rows] : links)
            if (!redundant(t)) {
                for (auto [a, d, s] : rows)
                    for (int x : {a, d})
                        if (x) {
                            if (!signature[x].erase(t)) signature[x].insert(t);
                        }
            }
        std::map<Clause, int> masks;
        int nport = result + 1;
        for (int i = 0; i < nport; ++i)
            for (int j = i; j < nport; ++j) {
                int m = (1 << i) | (1 << j);
                Clause s;
                for (auto [t, e] : pair_of)
                    if (!redundant(t) && (((m >> e.first) ^ (m >> e.second)) & 1)) s.push_back(t);
                masks[s] = m;
            }
        for (unsigned x = 1; x <= n; ++x)
            if (!signature[x].empty()) {
                auto &sg = signature[x];
                role[x] = masks[Clause(sg.begin(), sg.end())];
                require(role[x]);
                used.push_back(x);
            }
        // Separate occurrences of a shared variable can have opposite
        // signs. Track each port's copy independently when aligning lanes.
        std::map<std::pair<int, int>, int> slot;
        for (int x : used)
            for (int i = 0; i < nport; ++i)
                if (role[x] >> i & 1) slot[{i, x}] = slot.size() + 1;
        DisjointSets sets(2 * slot.size() + 2);
        for (auto &[t, rows] : links)
            if (!redundant(t))
                for (auto [a, d, s] : rows)
                    if (d) {
                        auto [i, j] = pair_of[t];
                        if (!(role[a] >> i & 1)) std::swap(i, j);
                        require((role[a] >> i & 1) && (role[d] >> j & 1));
                        int x = slot.at({i, a}), y = slot.at({j, d});
                        sets.join(2 * x, 2 * y + s);
                        sets.join(2 * x + 1, 2 * y + 1 - s);
                    }
        std::map<int, int> index;
        Clauses names(nport, Clause(193));
        for (auto [key, v] : slot) {
            auto [i, x] = key;
            int a = sets.find(2 * v), d = sets.find(2 * v + 1);
            require(a != d);
            int k = std::min(a, d);
            if (!index.count(k)) index[k] = index.size() + 1;
            int bit = index[k];
            require(bit <= 192 && (!tags[x] || tags[x] == bit) && !names[i][bit]);
            names[i][bit] = (a < d) ? x : -x;
            tags[x] = bit;
        }
        unsigned width = index.size();
        require(width && width <= 192);
        for (auto &g : names) g.resize(width + 1);
        // Every selected equality must join corresponding port bits.
        // Direct literals certify a constant at the opposite endpoint.
        const int unit = n + 1;

        std::vector<std::array<int, 3>> missing;
        for (auto &[t, rows] : links)
            if (!redundant(t)) {
                auto [i, j] = pair_of[t];
                Clause seen(width + 1);
                for (auto [a, d, s] : rows) {
                    int bit = var_of(tags[a]);
                    require(bit > 0 && !seen[bit]++);
                    int x = names[i][bit], y = names[j][bit];
                    if (var_of(x) != a) {
                        std::swap(i, j);
                        std::swap(x, y);
                    }
                    require(var_of(x) == a);
                    if (d)
                        require(var_of(y) == d && ((x < 0) ^ (y < 0)) == s);
                    else {
                        int hold = ((x < 0) ^ s) ? unit : -unit;
                        require(!y || y == hold);
                        names[j][bit] = hold;
                    }
                }
                for (int bit = 1; bit <= int(width); ++bit)
                    if (!seen[bit]) missing.push_back({i, j, bit});
            }
        for (auto [i, j, bit] : missing) require(names[i][bit] == names[j][bit]);
        // Matching operands already receive the same driver. An optimized
        // comparison can also use its arithmetic output directly. In this
        // case check its truth for all equal-word operator invocations.
        assertions.resize(nport);
        for (auto &[t, rows] : links)
            if (redundant(t)) {
                auto [i, j] = pair_of[t];
                for (auto [a, d, s] : rows) {
                    int bit = var_of(tags[a]);
                    if (bit > 0 && d && tags[d] == bit && ((names[i][bit] < 0) ^ (names[j][bit] < 0)) == s &&
                        ((var_of(names[i][bit]) == a && var_of(names[j][bit]) == d) ||
                         (var_of(names[i][bit]) == d && var_of(names[j][bit]) == a)))
                        continue;
                    require(!d && owner[i] == owner[j]);
                    assertions[owner[i]].push_back(s ? a : -a);
                }
            }
        // Remove dangling definitions only with proofs of totality and
        // uniqueness. Keep observed coordinates and comparison assertions.
        Clause protect(n + 1), count(n + 1);
        for (int x : used) protect[x] = 1;
        for (auto &g : assertions)
            for (int x : g) protect[var_of(x)] = 1;
        for (unsigned i = 0; i < f.clauses.size(); ++i) {
            auto &r = f.clauses[i];
            if (control[var_of(r.front())]) {
                removed[i] = 1;
                continue;
            }
            if (removed[i]) continue;
            for (int x : r) ++count[var_of(x)];
        }
        for (unsigned x = 1; x <= n; ++x)
            if (!control[x] && !uses[x].empty() && !protect[x] && !count[x]) require(output[x] == 2);
        Clause todo;
        for (unsigned x = 1; x <= n; ++x)
            if (!protect[x] && count[x]) todo.push_back(x);
        while (!todo.empty()) {
            int v = todo.back();
            todo.pop_back();
            if (!count[v] || count[v] > 64 || protect[v]) continue;
            b.charge(1 + uses[v].size());
            std::vector<uint32_t> ids;
            bool bounded = true;
            for (int i : uses[v])
                if (!removed[i]) {
                    b.charge(f.clauses[i].size());
                    if (f.clauses[i].size() > max_table_inputs + 1) {
                        bounded = false;
                        break;
                    }
                    ids.push_back(i);
                }
            if (!bounded) continue;
            if (!table_definition(f.clauses, v, ids, b)) continue;
            for (int i : ids) {
                removed[i] = 1;
                for (int l : f.clauses[i]) {
                    int u = var_of(l);
                    if (--count[u])
                        todo.push_back(u);
                    else if (u != v && !protect[u])
                        ++free;
                }
            }
        }
        for (unsigned i = 0; i < f.clauses.size(); ++i)
            if (!removed[i]) circuit.push_back(f.clauses[i]);
        // Restore a distinct data variable for every wire endpoint.
        // Each new copy or constant has exactly one extension.
        ports.resize(nport);
        for (int i = 0; i < nport; ++i) {
            bool src = i != result && !isInput(i) && std::find(owner.begin(), owner.end(), i) == owner.end();
            for (unsigned bit = 1; bit <= width; ++bit) {
                int x = names[i][bit];
                require(x);
                int y = ++n;
                ports[i].push_back(y);
                if (var_of(x) == unit)
                    circuit.push_back({x > 0 ? y : -y});
                else {
                    if (src) {
                        aliases.emplace_back(var_of(x), ++n);
                        x = x > 0 ? int(n) : -int(n);
                    }
                    circuit.push_back({x, -y});
                    circuit.push_back({-x, y});
                }
            }
        }
        std::sort(aliases.begin(), aliases.end());
        for (size_t h = 1; h < aliases.size(); ++h) require(aliases[h - 1].first != aliases[h].first);
    }
};
} // namespace GanakInt::control::word_order
