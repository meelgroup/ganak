// SPDX-License-Identifier: MIT
#pragma once
#include "count.hpp"

#if defined(__SIZEOF_INT128__)
#include "orbits/join.hpp"
namespace GanakInt::labels::orbits {

// Require exactly two complete, transverse partitions among all q-cliques.
// The row and column permutations together with every off-axis conflict
// are then a faithful encoding of the original set-valued problem. Each
// q-clique exhausts q labels, so every cell is necessarily a singleton.
inline Layout axes(const Problem &p, circuit::Budget &budget) {
    namespace r = relations::detail;
    const unsigned q = p.q, n = q * q;
    r::Work w{budget, 10000000};
    w.pay(n * n);
    r::Problem graph(n, q, false);
    require(p.eligible.size() == n && p.tight.size() == n);
    for (unsigned i = 0; i < n; ++i) {
        require(p.eligible[i] == std::vector<uint8_t>(q, 1) && p.tight[i] <= 1);
        require(p.neighbors[i].size() < n);
        for (auto v : p.neighbors[i]) {
            require(i != v && v < n && !graph.edges[i][v]);
            graph.edges[i][v] = 1;
        }
    }
    for (unsigned i = 0; i < n; ++i)
        for (auto v : p.neighbors[i]) require(graph.edges[v][i]);
    Lists lines;
    r::List prefix, candidates(n);
    std::iota(candidates.begin(), candidates.end(), 0u);
    r::visit_cliques(graph.edges, q, prefix, candidates, w, [&](const r::List &clique) {
        require(lines.size() < 2 * q);
        lines.emplace_back(clique.begin(), clique.end());
        return false;
    });
    require(lines.size() == 2 * q);
    Lists rows, cols;
    V row(n), col(n);
    for (const auto &line : lines) {
        bool vertical = false;
        if (&line != &lines.front())
            for (auto v : line)
                if (std::find(lines[0].begin(), lines[0].end(), v) != lines[0].end()) vertical = true;
        auto &seen = vertical ? col : row;
        for (auto v : line) require(!seen[v]++);
        (vertical ? cols : rows).push_back(line);
    }
    require(rows.size() == q && cols.size() == q);
    for (auto &h : rows)
        for (auto &v : cols) {
            unsigned common = 0;
            for (auto x : h) common += std::find(v.begin(), v.end(), x) != v.end();
            require(common == 1);
        }
    return analyze(graph, rows, cols);
}

inline std::optional<mpz_class> run(const Problem &p, circuit::Budget &budget, std::string &detail) {
    if (p.q < 3 || p.q > max_order || p.neighbors.size() != p.q * p.q) return {};
    try {
        Guard guard{budget};
        return contract(axes(p, budget), guard, detail);
    } catch (const relations::detail::Miss &) {
        return {};
    }
}
} // namespace GanakInt::labels::orbits
#else
namespace GanakInt::labels::orbits {
inline std::optional<mpz_class> run(const Problem &, circuit::Budget &, std::string &) {
    return {};
}
} // namespace GanakInt::labels::orbits
#endif
