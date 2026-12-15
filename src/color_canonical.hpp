// SPDX-License-Identifier: MIT
// Whole-formula decoding with no assumptions about numbering or clause order.
#pragma once
#include "color_pressure.hpp"
#include <algorithm>
#include <array>
#include <map>
#include <optional>
#include <vector>

namespace GanakInt::color::pressure {
using PairTable = std::array<unsigned, 8>;
struct Blocks {
    std::vector<unsigned> palette, allowed;
    std::map<std::pair<unsigned, unsigned>, PairTable> pairs;
    void exclude(unsigned u, unsigned a, unsigned v, unsigned b) {
        if (u > v) {
            std::swap(u, v);
            std::swap(a, b);
        }
        pairs[{u, v}][a] |= 1u << b;
    }

    // Every nontrivial edge must exclude the graph of a bijection between
    // its two local palettes. Transport color labels along a spanning tree,
    // then check every remaining edge. A frustrated cycle must decline.
    std::optional<Graph> align() const {
        Graph g;
        g.n = static_cast<unsigned>(palette.size());
        if (!g.n || g.n > 256)
            return {};
        g.colors = 1;
        struct Arc {
            unsigned to;
            PairTable code;
        };
        std::vector<std::vector<Arc>> arcs(g.n);
        for (const auto &[ends, rows] : pairs) {
            auto [u, v] = ends;
            unsigned used = 0, matched = 0;
            PairTable f{}, r{};
            for (unsigned a = 0; a < 8; ++a)
                if ((palette[u] >> a) & 1) {
                    unsigned row = rows[a] & palette[v];
                    if (!row)
                        continue;
                    if (!std::has_single_bit(row) || (row & used))
                        return {};
                    unsigned b = std::countr_zero(row);
                    used |= row;
                    matched |= 1u << a;
                    f[a] = b;
                    r[b] = a;
                }
            if (!used)
                continue; // all constraints on this pair are vacuous
            if (matched != palette[u] || used != palette[v])
                return {};
            arcs[u].push_back({v, f});
            arcs[v].push_back({u, r});
            g.neighbor[u] = g.neighbor[u] | Mask::bit(v);
            g.neighbor[v] = g.neighbor[v] | Mask::bit(u);
        }
        std::vector<PairTable> label(g.n);
        std::vector<bool> seen(g.n, false);
        std::vector<unsigned> queue;
        for (unsigned root = 0; root < g.n; ++root)
            if (!seen[root]) {
                queue.clear();
                seen[root] = true;
                queue.push_back(root);
                unsigned colors = 0;
                for (unsigned a = 0; a < 8; ++a)
                    if ((palette[root] >> a) & 1)
                        label[root][a] = 1u << colors++;
                g.colors = std::max(g.colors, colors);
                for (unsigned j = 0; j < queue.size(); ++j) {
                    unsigned u = queue[j];
                    for (const auto &edge : arcs[u]) {
                        unsigned v = edge.to;
                        for (unsigned a = 0; a < 8; ++a)
                            if ((palette[u] >> a) & 1) {
                                unsigned b = edge.code[a];
                                if (seen[v] && label[v][b] != label[u][a])
                                    return {};
                                label[v][b] = label[u][a];
                            }
                        if (!seen[v]) {
                            seen[v] = true;
                            queue.push_back(v);
                        }
                    }
                }
            }
        for (unsigned v = 0; v < g.n; ++v)
            for (unsigned a = 0; a < 8; ++a)
                if ((allowed[v] >> a) & 1)
                    g.domain[v] |= label[v][a];
        return g;
    }
};

template <class Clauses> std::optional<Graph> onehot(unsigned n, const Clauses &clauses) {
    std::vector<int> vertex(n, -1);
    std::vector<unsigned> value(n);
    Blocks b;
    std::vector<PairTable> inside;
    std::vector<std::vector<unsigned>> positive;
    // Long clauses give the polarity of each indicator, even if the CNF
    // has been subjected to an arbitrary signed variable permutation.
    std::vector<int> orientation(n, -1);
    for (const auto &cl : clauses)
        if (cl.size() > 2)
            for (auto lit : cl) {
                auto &sign = orientation[lit.var()];
                if (sign != -1 && sign != int(lit.sign()))
                    return {};
                sign = int(lit.sign());
            }
    const auto negative = [&](auto lit) { return lit.sign() != (orientation[lit.var()] == 1); };
    for (const auto &cl : clauses) {
        if (cl.size() == 1 || (cl.size() == 2 && negative(cl[0]) && negative(cl[1])))
            continue;
        std::vector<unsigned> terms;
        for (auto lit : cl) {
            if (negative(lit))
                return {};
            terms.push_back(lit.var());
        }
        std::sort(terms.begin(), terms.end());
        positive.push_back(terms);
    }
    std::sort(positive.begin(), positive.end());
    positive.erase(std::unique(positive.begin(), positive.end()), positive.end());
    if (positive.empty() || positive.size() > 256)
        return {};
    for (const auto &terms : positive) {
        for (unsigned j = 0; j < terms.size(); ++j) {
            unsigned x = terms[j];
            if (vertex[x] != -1)
                return {};
            vertex[x] = static_cast<int>(b.palette.size());
            value[x] = j;
        }
        b.palette.push_back((1u << terms.size()) - 1u);
        inside.push_back({});
    }
    if (std::find(vertex.begin(), vertex.end(), -1) != vertex.end())
        return {};
    b.allowed = b.palette;
    for (const auto &cl : clauses) {
        unsigned x = cl[0].var(), u = vertex[x], a = value[x];
        if (cl.size() == 1) {
            b.allowed[u] &= negative(cl[0]) ? ~(1u << a) : (1u << a);
        } else if (negative(cl[0])) {
            unsigned y = cl[1].var(), v = vertex[y], c = value[y];
            if (u != v)
                b.exclude(u, a, v, c);
            else if (a == c)
                b.allowed[u] &= ~(1u << a);
            else {
                inside[u][a] |= 1u << c;
                inside[u][c] |= 1u << a;
            }
        }
    }
    for (unsigned v = 0; v < b.palette.size(); ++v)
        for (unsigned a = 0; a < 8; ++a)
            if ((b.palette[v] >> a) & 1)
                if (inside[v][a] != (b.palette[v] ^ (1u << a)))
                    return {};
    return b.align();
}

template <class Clauses> std::optional<Graph> bits(unsigned n, const Clauses &clauses, unsigned width) {
    if (n % width || n / width > 256)
        return {};
    std::vector<std::vector<unsigned>> incidence(n);
    unsigned id = 0;
    for (const auto &cl : clauses)
        if (cl.size() != 1) {
            if (cl.size() != width && cl.size() != 2 * width)
                return {};
            for (auto lit : cl)
                incidence[lit.var()].push_back(id);
            ++id;
        }
    // Bits of the same encoded value always have the same nonunit incidence.
    // Ambiguous groups (e.g. isolated identical scopes) safely decline.
    std::map<std::vector<unsigned>, std::vector<unsigned>> groups;
    for (unsigned x = 0; x < n; ++x)
        groups[incidence[x]].push_back(x);
    std::vector<unsigned> vertex(n), position(n);
    Blocks b;
    unsigned size = 1u << width;
    std::vector<std::vector<unsigned>> blocks;
    for (const auto &entry : groups)
        blocks.push_back(entry.second);
    std::sort(blocks.begin(), blocks.end());
    for (const auto &vars : blocks) {
        if (vars.size() != width)
            return {};
        for (unsigned j = 0; j < width; ++j) {
            vertex[vars[j]] = static_cast<unsigned>(b.palette.size());
            position[vars[j]] = 1u << j;
        }
        b.palette.push_back((1u << size) - 1u);
    }
    b.allowed = b.palette;
    for (const auto &cl : clauses) {
        unsigned u = vertex[cl[0].var()];
        if (cl.size() == 1) {
            for (unsigned a = 0; a < size; ++a)
                if (bool(a & position[cl[0].var()]) == cl[0].sign())
                    b.allowed[u] &= ~(1u << a);
            continue;
        }
        unsigned v = n, seen[2]{}, code[2]{};
        for (auto lit : cl) {
            unsigned x = lit.var(), w = vertex[x], bit = position[x];
            if (w != u && v == n)
                v = w;
            if (w != u && w != v)
                return {};
            unsigned side = (w != u);
            if (seen[side] & bit)
                return {};
            seen[side] |= bit;
            if (lit.sign())
                code[side] |= bit;
        }
        if (seen[0] != size - 1)
            return {};
        if (v == n)
            b.palette[u] &= ~(1u << code[0]);
        else if (seen[1] == size - 1)
            b.exclude(u, code[0], v, code[1]);
        else
            return {};
    }
    if (auto restricted = b.align())
        return restricted;
    // Some encoders retain all edge rows, even when unary clauses delete
    // different local colors at each vertex. Retry alignment on the full
    // alphabet, retaining the deleted codes in each local availability mask.
    for (unsigned v = 0; v < b.palette.size(); ++v) {
        b.allowed[v] &= b.palette[v];
        b.palette[v] = (1u << size) - 1u;
    }
    return b.align();
}

template <class Clauses> std::optional<Graph> infer(unsigned n, const Clauses &clauses, bool precolored) {
    if (!n || n > 2048 || clauses.empty() || clauses.size() > 64000)
        return {};
    for (const auto &cl : clauses) {
        if (cl.empty() || cl.size() > 8 || (!precolored && cl.size() == 1))
            return {};
        for (auto lit : cl)
            if (lit.var() >= n)
                return {};
    }
    if (auto g = onehot(n, clauses))
        return g;
    if (auto g = bits(n, clauses, 2))
        return g;
    return bits(n, clauses, 3);
}
} // namespace GanakInt::color::pressure
