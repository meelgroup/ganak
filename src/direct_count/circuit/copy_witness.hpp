// SPDX-License-Identifier: MIT
#pragma once

#include "bdd.hpp"
#include "disjoint_sets.hpp"
#include "forward_circuit.hpp"

#include <tuple>

namespace GanakInt::circuit::completion {

// A total Boolean definition makes x true iff setting it false would
// falsify at least one of its positive clauses.
inline Bdd::Ref gate_value(const forward::Circuit &c, int x, unsigned j, Bdd &d,
                           const std::vector<Bdd::Ref> &value) {
    auto result = Bdd::False;
    for (auto i : c.gates[j].help) {
        const auto &row = c.p.rows[i];
        c.budget.charge(1 + 2 * row.size());
        if (std::find(row.begin(), row.end(), x) == row.end()) continue;
        auto force = Bdd::True;
        for (int l : row)
            if (l != x) force = d.land(force, l > 0 ? d.lnot(value[l]) : value[-l]);
        result = d.lor(result, force);
    }
    return result;
}

namespace copies {

inline int rename(int l, const Clause &image) { return l > 0 ? image[l] : -image[-l]; }

struct Proposal {
    Clause tests;
    std::vector<std::pair<int, int>> matches;

    Clause aliases(size_t size) const {
        if (matches.empty()) return {};
        Clause image(size);
        std::iota(image.begin(), image.end(), 0);
        for (auto [x, y] : matches) {
            if (image[y] != y && image[y] != x) return {};
            image[y] = x;
        }
        return image;
    }
};

// Look for repeated comparisons with a common tuple of visible bits.
// Recognize two layers of conjunctions over parity tests. The resulting
// signed aliases only propose a restriction of the hidden leaves.
inline Proposal suggest(const forward::Circuit &c, const Projection &visible) {
    using Match = std::pair<int, int>;
    auto &b = c.budget;
    const int n = int(c.size) - 1;
    b.charge(4 * c.size + 3 * c.gates.size());
    std::vector<Match> matches(c.size);
    for (const auto &g : c.gates) {
        if (g.out || g.args.size() != 3) continue;
        int x = 0, y = 0, z = 0;
        for (int v : g.args) {
            if (visible[v]) x = v;
            else if (!y) y = v;
            else z = v;
        }
        if (!x || !y || !z) continue;
        matches[y] = {g.rhs ? x : -x, z};
        matches[z] = {g.rhs ? x : -x, y};
    }
    std::vector<std::vector<Match>> words(2 * c.size);
    for (const auto &g : c.gates) {
        if (!g.out || g.args.size() < 2 || !g.cubes.empty()) continue;
        b.charge(g.args.size());
        std::vector<Match> word;
        for (int l : g.args) {
            auto [x, y] = matches[var_of(l)];
            if (!x) break;
            word.emplace_back(l > 0 ? x : -x, y);
        }
        if (word.size() == g.args.size()) words[n + g.out] = std::move(word);
    }
    std::map<Clause, Proposal> groups;
    size_t entries = 0;
    for (const auto &g : c.gates) {
        if (!g.out || g.args.size() < 2 || !g.cubes.empty()) continue;
        Clause key;
        for (int l : g.args) {
            const auto &part = words[n + l];
            if (part.empty()) {
                key.clear();
                break;
            }
            b.charge(1 + part.size());
            for (auto [x, y] : part) key.push_back(var_of(x));
        }
        if (key.empty()) continue;
        if ((entries += key.size()) > 65536) return {};
        b.charge(24 * key.size());
        std::sort(key.begin(), key.end());
        auto &group = groups[key];
        group.tests.push_back(g.out);
        for (int l : g.args) {
            const auto &part = words[n + l];
            group.matches.insert(group.matches.end(), part.begin(), part.end());
        }
    }
    Proposal best;
    size_t width = 0;
    for (auto &[key, group] : groups)
        if (key.size() > width && group.tests.size() > 1) {
            width = key.size();
            best = std::move(group);
        }
    return best;
}

// Re-prove one component of pinned gate definitions, independently of
// the gate order that suggested the decomposition. Put visible bits first,
// so a suffix projection is exactly existential quantification.
inline bool total(const Clauses &rows, unsigned n, unsigned shown, Budget &b) {
    if (!n || shown > n || shown > 64 || n > 1024 || rows.size() > 4096) return false;
    Projection visible(n + 1);
    for (unsigned v = 1; v <= shown; ++v) visible[v] = 1;
    count_proof::Problem p;
    p.rows = rows;
    p.vars.resize(n);
    std::iota(p.vars.begin(), p.vars.end(), 1);
    forward::Circuit c(p, b, &visible, n);
    c.recover();
    c.orient(true);
    if (c.leaves.size() > 64) return false;
    Clause degree(n + 1);
    for (const auto &row : rows)
        for (int l : row) ++degree[var_of(l)];
    std::sort(c.leaves.begin(), c.leaves.end(), [&](int x, int y) {
        if (visible[x] != visible[y]) return visible[x] > visible[y];
        return degree[x] == degree[y] ? x < y : degree[x] > degree[y];
    });
    b.charge(2 * (1 << 16) + n);
    Bdd d(unsigned(c.leaves.size()), 3'000'000, b, 1 << 20);
    std::vector<Bdd::Ref> value(n + 1);
    for (unsigned i = 0; i < c.leaves.size(); ++i) value[c.leaves[i]] = d.variable(i);
    for (auto [x, j] : c.order) value[x] = gate_value(c, x, j, d, value);
    auto valid = Bdd::True;
    for (unsigned i : c.tests) {
        auto row = Bdd::False;
        for (int l : rows[i]) row = d.lor(row, l > 0 ? value[l] : d.lnot(value[-l]));
        valid = d.land(valid, row);
    }
    if (d.over()) return false;
    Bdd output(shown, 262144, b);
    return output.project_prefix(d, valid) == Bdd::True && !output.over();
}

// Signed incidence colours propose an ordering. Hash collisions may
// change this order, but certificates compare every renamed clause.
inline uint64_t mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct Components {
    const Projection &visible;
    Budget &b;
    Clause index;
    std::vector<uint64_t> color, next;
    // For each verified component remember a signed renaming for each
    // tuple of original visible literals.
    std::map<std::pair<unsigned, Clauses>, std::map<Clause, Clause>> verified;

    Components(const Projection &v, Budget &budget)
        : visible(v), b(budget), index(v.size()), color(2 * v.size()), next(2 * v.size()) {}

    // For projected-relation comparisons, distinguish the original
    // endpoints when refining colours and compare their exact signed names.
    std::optional<Clause> canonical(Clauses &rows, bool distinguish) {
        const int n = int(visible.size()) - 1;
        Clause order;
        for (const auto &row : rows)
            for (int l : row) {
                const int x = var_of(l);
                if (index[x]) continue;
                index[x] = 1;
                order.push_back(x);
                color[n + x] = color[n - x] = visible[x];
                if (distinguish && visible[x]) {
                    color[n + x] = 2 * x;
                    color[n - x] = 2 * x + 1;
                }
            }
        if (order.size() > 1024 || rows.size() > 4096) return {};
        const unsigned passes = distinguish ? 12 : 6;
        for (unsigned pass = 0; pass < passes; ++pass) {
            b.charge(6 * order.size());
            for (int x : order)
                for (int l : {x, -x}) next[n + l] = color[n + l];
            for (const auto &row : rows) {
                b.charge(1 + 2 * row.size());
                uint64_t key = 0;
                for (int l : row) key += mix(color[n + l]);
                key = mix(key);
                for (int l : row) next[n + l] += key;
            }
            for (int x : order)
                for (int l : {x, -x}) color[n + l] = mix(next[n + l]) ^ next[n - l];
        }
        for (int &x : order)
            if (color[n + x] > color[n - x]) x = -x;
        b.charge(10 * order.size());
        std::sort(order.begin(), order.end(), [&](int x, int y) {
            if (visible[var_of(x)] != visible[var_of(y)]) return visible[var_of(x)] > visible[var_of(y)];
            return std::tie(color[n + x], color[n - x], x) < std::tie(color[n + y], color[n - y], y);
        });
        int size = 0;
        for (int l : order) {
            ++size;
            index[var_of(l)] = l > 0 ? size : -size;
        }
        for (auto &row : rows) {
            b.charge(1 + 24 * row.size());
            for (int &l : row) l = rename(l, index);
            std::sort(row.begin(), row.end());
        }
        for (int l : order) index[var_of(l)] = 0;
        std::sort(rows.begin(), rows.end());
        return order;
    }

    bool prove(Clauses &rows, Clause &image) {
        auto result = canonical(rows, false);
        if (!result) return false;
        const auto &order = *result;
        unsigned shown = 0;
        for (int l : order) shown += visible[var_of(l)] != 0;
        auto &seen = verified[{shown, rows}];
        if (seen.empty() && !total(rows, unsigned(order.size()), shown, b)) return false;
        Clause pins(order.begin(), order.begin() + shown);
        auto [it, added] = seen.emplace(pins, order);
        if (!added)
            for (unsigned i = shown; i < order.size(); ++i)
                image[var_of(order[i])] = order[i] > 0 ? it->second[i] : -it->second[i];
        return true;
    }
};

// Share equal-looking gates outside the components to simplify the
// final SAT check. The restriction is rechecked even for these guesses.
inline void share(const forward::Circuit &c, const Projection &fixed, Clause &image) {
    std::map<std::pair<bool, Clause>, int> seen;
    for (auto [x, j] : c.order) {
        const auto &g = c.gates[j];
        if (fixed[x] || !g.cubes.empty()) continue;
        c.budget.charge(1 + 16 * g.args.size());
        Clause key;
        int out = g.out;
        if (out) {
            for (int l : g.args) key.push_back(rename(l, image));
        } else {
            out = g.rhs ? -x : x;
            for (int v : g.args)
                if (v != x) {
                    const int l = image[v];
                    key.push_back(var_of(l));
                    if (l < 0) out = -out;
                }
        }
        std::sort(key.begin(), key.end());
        auto [it, added] = seen.emplace(std::make_pair(g.out != 0, key), out);
        if (!added) image[x] = out > 0 ? it->second : -it->second;
    }
}

struct Extension {
    Projection fixed;
    Clauses rows;
    Clause test;
    size_t parts = 0, distinct = 0;
};

// One test links many pinned circuits. Partition the definitions feeding
// the pins by hidden variables after imposing the visible aliases. Each
// component has to extend every visible input. Components sharing visible
// bits can reuse hidden witnesses only after matching those exact bits.
inline std::optional<Extension> prepare(const forward::Circuit &c, const Projection &visible, Clause image) {
    auto &b = c.budget;
    const auto &rows = c.p.rows;
    b.charge(12 * c.size + 3 * rows.size());
    if (image.size() != c.size) return {};
    for (int x : c.p.vars)
        if (image[x] != x && (visible[x] || image[x] <= -int(c.size) || image[x] >= int(c.size) ||
                             !visible[var_of(image[x])])) return {};
    std::vector<bool> kept(rows.size());
    Projection live(c.size);
    size_t test = rows.size();
    for (unsigned i : c.tests) {
        if (rows[i].size() == 1) {
            kept[i] = true;
            live[var_of(rows[i].front())] = 1;
        } else {
            if (test != rows.size()) return {};
            test = i;
        }
    }
    if (test == rows.size()) return {};
    for (size_t i = c.order.size(); i--;) {
        const auto [x, j] = c.order[i];
        if (!live[x]) continue;
        const auto &g = c.gates[j];
        b.charge(g.args.size() + g.help.size());
        for (int l : g.args) live[var_of(l)] = 1;
        for (unsigned id : g.help) kept[id] = true;
    }

    Clause marks(c.size);
    Extension ext;
    ext.fixed = visible;
    DisjointSets sets(c.size);
    std::vector<std::pair<int, Clause>> core;
    auto rewrite = [&](unsigned i, Clause &row) {
        b.charge(1 + 10 * rows[i].size());
        for (int l : rows[i]) row.push_back(rename(l, image));
        return normalize_clause(row, marks);
    };
    for (unsigned i = 0; i < rows.size(); ++i) {
        if (!kept[i]) continue;
        // Later guesses on the extension must never change this restriction.
        for (int l : rows[i]) ext.fixed[var_of(l)] = 1;
        Clause row;
        if (!rewrite(i, row)) continue;
        int first = 0;
        for (int l : row) {
            const int v = var_of(l);
            if (visible[v]) continue;
            if (!first) first = v;
            else sets.join(first, v);
        }
        if (!first) return {};
        core.emplace_back(first, std::move(row));
    }
    std::map<unsigned, Clauses> parts;
    for (auto &[x, row] : core) parts[sets.find(x)].push_back(std::move(row));
    if (parts.size() < 2) return {};
    Components components(visible, b);
    for (auto &[id, part] : parts)
        if (!components.prove(part, image)) return {};
    ext.parts = parts.size();
    ext.distinct = components.verified.size();

    // All substitutions here affect only hidden variables outside the
    // components. The caller must now prove both that these rows extend
    // every assignment on fixed bits and that they imply the final test.
    share(c, ext.fixed, image);
    for (unsigned i = 0; i < rows.size(); ++i) {
        if (kept[i] || i == test) continue;
        Clause row;
        if (rewrite(i, row)) ext.rows.push_back(std::move(row));
    }
    for (int l : rows[test]) ext.test.push_back(rename(l, image));
    return ext;
}

} // namespace copies
} // namespace GanakInt::circuit::completion
