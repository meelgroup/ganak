// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"

#include <bit>
#include <numeric>
#include <random>

namespace GanakInt::project_enum {

namespace coloring {
using Graph = std::vector<std::vector<bool>>;

// A bounded tabu search is only a witness generator. Check the final
// coloring directly, independently of incremental conflict counts.
inline bool has_witness(const Graph &adjacent, unsigned colors, circuit::Budget &work) {
    unsigned vertices = adjacent.size(), n = colors * vertices;
    std::mt19937 rng(1);
    std::vector<unsigned> color(vertices), ban(n);
    std::vector<int> count(n);
    int clashes = 0;
    for (unsigned i = 0; i < vertices; ++i) {
        color[i] = rng() % colors;
        clashes += count[i * colors + color[i]];
        for (unsigned j = 0; j < vertices; ++j)
            if (adjacent[i][j]) ++count[j * colors + color[i]];
    }
    int best = clashes;
    for (unsigned step = 1; clashes; ++step) {
        work.charge(n + 2 * vertices);
        int delta = int(vertices) + 1;
        unsigned pick = 0, next = 0, ties = 0;
        for (unsigned i = 0; i < vertices; ++i) {
            const int current = count[i * colors + color[i]];
            if (!current) continue;
            for (unsigned c = 0; c < colors; ++c) {
                int gap = count[i * colors + c] - current;
                if (c == color[i] || gap > delta) continue;
                if (ban[i * colors + c] >= step && clashes + gap >= best) continue;
                if (gap < delta) ties = 0;
                if (rng() % ++ties == 0) {
                    pick = i;
                    next = c;
                    delta = gap;
                }
            }
        }
        if (!ties) return false;
        ban[pick * colors + color[pick]] = step + 1 + 6 * clashes / 10 + rng() % 10;
        for (unsigned j = 0; j < vertices; ++j)
            if (adjacent[pick][j]) {
                --count[j * colors + color[pick]];
                ++count[j * colors + next];
            }
        color[pick] = next;
        clashes += delta;
        best = std::min(best, clashes);
    }
    for (unsigned i = 0; i < vertices; ++i)
        for (unsigned j = 0; j < i; ++j)
            if (adjacent[i][j] && color[i] == color[j]) return false;

    return true;
}
} // namespace coloring

// The nonbinary clauses ("rows") must partition the used variables. Choosing
// one literal per row by a proper coloring suffices, even if some models
// choose several. A row literal can have either sign: complementing a
// variable just permutes its visible assignments or hidden extensions.
inline std::optional<mpz_class> color_witness(unsigned n, const circuit::Clauses &rows,
                                              const circuit::Projection &visible,
                                              circuit::Budget &work) {
    if (!n || n > 16384 || rows.size() > 500000) return {};
    work.charge(n + rows.size());
    std::vector<unsigned> vertex(n + 1), parent(n + 1);
    std::vector<int> literal(n + 1);
    std::vector<uint64_t> position(n + 1), shown;
    std::iota(parent.begin(), parent.end(), 0);
    unsigned colors = 0;
    for (const auto &row : rows) {
        if (row.size() == 2) continue;
        if (row.size() < 3 || row.size() > 64 || (colors && row.size() != colors)) return {};
        colors = row.size();
        if (shown.size() >= 512) return {};
        uint64_t mask = 0;
        for (unsigned j = 0; j < colors; ++j) {
            unsigned v = circuit::var_of(row[j]);
            if (literal[v]) return {};
            vertex[v] = shown.size();
            literal[v] = row[j];
            position[v] = uint64_t(1) << j;
            if (visible[v]) mask |= position[v];
        }
        shown.push_back(mask);
    }
    const unsigned vertices = shown.size();
    if (!colors) return {};
    unsigned free_shown = 0;
    for (unsigned v = 1; v <= n; ++v)
        if (!literal[v] && visible[v]) ++free_shown;

    auto root = [&](unsigned v) {
        while (v != parent[v]) v = parent[v] = parent[parent[v]];
        return v;
    };
    work.charge(rows.size() + 3 * vertices * vertices);
    coloring::Graph adjacent(vertices, std::vector<bool>(vertices));
    std::vector<uint64_t> excluded(n + 1);
    for (const auto &row : rows) {
        if (row.size() != 2) continue;
        unsigned a = circuit::var_of(row[0]), b = circuit::var_of(row[1]);
        if (a == b || row[0] != -literal[a] || row[1] != -literal[b]) return {};
        unsigned i = vertex[a], j = vertex[b];
        if (i == j) {
            excluded[a] |= position[b];
            excluded[b] |= position[a];
        } else {
            // A cross-row exclusion identifies matching labels.
            adjacent[i][j] = adjacent[j][i] = true;
            parent[root(a)] = root(b);
        }
    }

    // Each label class occurs at most once per row. Shown classes
    // must be distinct across rows. The pair exclusions enforce at
    // most one true shown literal in each row of every model.
    std::vector<unsigned> previous(n + 1, vertices);
    std::vector<bool> used(n + 1);
    unsigned classes = 0;
    for (const auto &row : rows) {
        if (row.size() == 2) continue;
        for (int l : row) {
            unsigned v = circuit::var_of(l), c = root(v), i = vertex[v];
            classes += previous[c] == vertices;
            if (previous[c] == i) return {};
            previous[c] = i;
            if (!visible[v]) continue;
            if (used[c] || (shown[i] & ~(position[v] | excluded[v]))) return {};
            used[c] = true;
        }
    }

    // Each connected component has its own palette. Within a component
    // require distinct colors for all t rows with visible literals.
    unsigned components = 0;
    mpz_class assignments = 1;
    std::vector<bool> visited(vertices);
    for (unsigned first = 0; first < vertices; ++first) {
        if (visited[first]) continue;
        ++components;
        std::vector<unsigned> queue{first}, active;
        visited[first] = true;
        for (unsigned pos = 0; pos < queue.size(); ++pos) {
            unsigned i = queue[pos];
            if (shown[i]) active.push_back(i);
            for (unsigned j = 0; j < vertices; ++j)
                if (adjacent[i][j] && !visited[j]) {
                    visited[j] = true;
                    queue.push_back(j);
                }
        }
        for (unsigned i : active) {
            for (unsigned j : active)
                if (i != j) adjacent[i][j] = true;
            // A row may request one of its s shown labels, or none
            // unless every label is shown. Map requested labels first.
            // Each "none" then has at least t labels to choose from,
            // of which at most t-1 are taken. This injection extends
            // to a palette permutation preserving the coloring.
            unsigned s = std::popcount(shown[i]);
            if (s < colors && colors - s < active.size()) return {};
            assignments *= s + unsigned(s < colors);
        }
    }
    // Classes never cross components. Each component already has at
    // least 'colors' distinct classes, so equality proves a bijection
    // with the palette in every row of every component.
    if (classes != components * colors || !coloring::has_witness(adjacent, colors, work)) return {};
    return assignments << free_shown;
}

} // namespace GanakInt::project_enum
