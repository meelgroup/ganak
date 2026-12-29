// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <map>
#include <optional>
#include <vector>

namespace GanakInt::transversal {
using Mask = uint64_t;

// Each edge needs at least one selected vertex. For each incidence i in E,
// y(E,i) means "none selected in E minus i". In a cover this implies i,
// so the explicit AND with i in that definition is also permitted.
// The remaining clauses demand a private edge for every selected vertex.
// All auxiliaries are functional. Restrict recognition to edges of size
// >= 3 and vertices in >= 2 edges so binary clauses are gate implications.
struct Variable {
    Mask bit = 0, owner = 0;
    Mask gate[2]{}, binary[2]{};
    int sign = -1;
    bool fixed = false;
};

struct Budget {
    uint64_t used = 0;
    bool pay(uint64_t n) {
        if (n > 20'000'000'000ULL - used) return false;
        used += n;
        return true;
    }
};

template<class Rows>
bool decode(unsigned n, const Rows &rows, std::vector<Mask> &complements, Mask &all, Budget &budget) {
    // At least two binary implications and one definition per witness.
    // Isolated units are permitted. With no unmentioned variables, m >= n.
    if (rows.size() < n || n > (128ULL << 20) / sizeof(Variable)) return false;
    if (!budget.pay(n)) return false;
    std::vector<uint8_t> degree(n);
    unsigned vertices = 0;
    for (const auto &c : rows) {
        if (c.empty() || !budget.pay(1 + c.size())) return false;
        if (c.size() >= 3)
            for (auto l : c) {
                auto &d = degree[l.var()];
                if (d < 3 && ++d == 3 && ++vertices > 64) return false;
            }
    }
    if (!vertices || !budget.pay(4ULL * n)) return false;
    for (auto d : degree) if (d == 1) return false;
    std::vector<Variable> vars(n);
    unsigned count = 0;
    for (unsigned i = 0; i < n; ++i) {
        if (degree[i] == 3) {
            vars[i].bit = Mask(1) << count++;
            all |= vars[i].bit;
        }
    }
    // Infer orientations from all-vertex clauses and positive witness uses.
    for (const auto &c : rows) {
        if (!budget.pay(1 + 2 * c.size())) return false;
        if (c.size() == 2) continue;
        if (c.size() == 1) {
            unsigned i = c.front().var();
            if (degree[i]) return false;
            vars[i].fixed = true;
        }
        bool edge = true;
        for (auto l : c) {
            auto &v = vars[l.var()];
            if (v.bit) continue;
            edge = false;
            if (v.sign >= 0 && v.sign != l.sign()) return false;
            v.sign = l.sign();
        }
        if (edge) for (auto l : c) {
            auto &v = vars[l.var()];
            if (v.sign >= 0 && v.sign != l.sign()) return false;
            v.sign = l.sign();
        }
    }
    for (auto &v : vars) if (v.sign < 0) return false;

    std::map<Mask, Mask> missing;
    Mask owners = 0;
    for (const auto &c : rows) {
        if (!budget.pay(1 + 2 * c.size())) return false;
        if (c.size() == 1) continue;
        if (c.size() == 2) {
            auto a = c[0], b = c[1];
            if (vars[a.var()].bit) std::swap(a, b);
            auto &y = vars[a.var()];
            auto &x = vars[b.var()];
            if (y.bit || y.fixed || !x.bit || y.sign == a.sign()) return false;
            y.binary[x.sign == b.sign()] |= x.bit;
            continue;
        }
        Mask pos = 0, neg = 0;
        unsigned aux = 0, last = 0;
        for (auto l : c) {
            auto &v = vars[l.var()];
            if (v.bit) (v.sign == l.sign() ? pos : neg) |= v.bit;
            else { ++aux; last = l.var(); }
        }
        if (!aux) {
            if (neg || std::popcount(pos) < 3) return false;
            if (!budget.pay(1 + 2 * std::bit_width(missing.size()))) return false;
            missing[pos] = pos;
            // Each distinct edge must have at least three witnesses.
            if (missing.size() > n / 3) return false;
        } else if (aux == 1) {
            auto &y = vars[last];
            if (y.gate[0] || !pos) return false;
            y.gate[0] = pos;
            y.gate[1] = neg;
        } else {
            if (pos || !std::has_single_bit(neg) || (owners & neg)) return false;
            owners |= neg;
            for (auto l : c) {
                auto &y = vars[l.var()];
                if (y.bit) continue;
                if (y.owner) return false;
                y.owner = neg;
            }
        }
    }
    if (owners != all) return false;
    for (auto &y : vars) if (!y.bit && !y.fixed) {
        if (!y.owner || !y.gate[0] || (y.gate[0] & y.owner) ||
            y.gate[0] != y.binary[0] || y.gate[1] != y.binary[1] ||
            (y.gate[1] && y.gate[1] != y.owner)) return false;
        if (!budget.pay(1 + 2 * std::bit_width(missing.size()))) return false;
        auto it = missing.find(y.owner | y.gate[0]);
        if (it == missing.end()) return false;
        it->second &= ~y.owner;
    }
    for (auto [edge, need] : missing) {
        if (need) return false;
        complements.push_back(all ^ edge);
    }
    return !complements.empty();
}

// Visit sets S missing an edge in increasing numeric order. Their extension
// mask A(S) is the union of edge complements containing S. For x below the
// least bit of S, S+x is a minimal cover iff x is outside A(S) but inside
// every A(S-i). All those predecessors are already in the sorted table.
// This counts every minimal cover exactly once (remove its least bit).
struct Search {
    struct Entry { Mask set, extend; };
    std::vector<Entry> table;
    uint64_t models = 0;
    Budget &budget;

    bool visit(Mask s, Mask lower, const std::vector<Mask> &live) {
        if (table.size() == (128ULL << 20) / sizeof(Entry) ||
            !budget.pay(1 + live.size())) return false;
        Mask extend = 0;
        for (auto m : live) extend |= m;
        Mask hits = lower & ~extend;
        for (Mask t = s; t && hits; t &= t - 1) {
            if (!budget.pay(std::bit_width(table.size()))) return false;
            auto prev = s ^ (t & -t);
            auto it = std::lower_bound(table.begin(), table.end(), prev,
                [](Entry e, Mask key) { return e.set < key; });
            hits &= it->extend;
        }
        models += std::popcount(hits);
        table.push_back({s, extend});
        std::vector<Mask> next;
        for (Mask t = lower & extend; t; t &= t - 1) {
            auto bit = t & -t;
            if (!budget.pay(live.size())) return false;
            next.clear();
            for (auto m : live) if (m & bit) next.push_back(m);
            if (!visit(s | bit, bit - 1, next)) return false;
        }
        return true;
    }
};

template<class Rows>
std::optional<uint64_t> count(unsigned n, const Rows &rows, Budget &budget) try {
    std::vector<Mask> complements;
    Mask all = 0;
    if (!decode(n, rows, complements, all, budget)) return {};
    Search search{{}, 0, budget};
    if (!search.visit(0, all, complements)) return {};
    return search.models;
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::transversal
