// SPDX-License-Identifier: MIT
// Pair two regular factors, allowing a single additional matching.
#pragma once
// Adapted from the Ganak PR 158 partition counter (MIT).
#include "factors.hpp"

namespace GanakInt::labels::orbits {
// Average over the *joint* orbit of the column restrictions. Relabeling
// a regular graph changes every pattern by the same permutation. Counting
// all alignments before division retains the graph stabilizer correctly.
inline mpz_class contract(const Layout &l, Guard &clock, std::string &info) {
    Engine e(l.n, clock);
    auto groups = split(l);
    int a = degree(groups[0]), b = degree(groups[1]), c = degree(groups[2]);
    require(a >= b && b >= c && a + b + c == e.n && a <= 4);
    require(c <= 1);
    Orbit orbit(e, l);
    auto tables = catalogue(e, a);
    auto lhs = weights(e, tables[a], groups[0], orbit);
    Wide result = 0;
    {
        const bool same = groups[0] == groups[1];
        Weights aux;
        if (!same) aux = weights(e, tables[b], groups[1], orbit);
        const auto &rhs = same ? lhs : aux;
        std::vector<unsigned> marked(e.factorial[e.n]);
        for (size_t i = 0; i < lhs.size(); ++i) {
            auto &rec = tables[a].classes[i];
            auto &g = rec.row;
            std::vector<std::pair<G, G>> actions;
            if (c && a >= 2) {
                Isomorphism iso(e, rec, rec);
                iso.actions = &actions;
                iso.run<false>();
            }
            auto consume = [&](const G &border) {
                // Automorphisms of the first factor transport matchings of its
                // complement. They also permute the summed alignment set. The
                // total over that set is identical for every transported matching.
                Word multiplicity = 1;
                if (!actions.empty()) {
                    G matching = {}, moved = {};
                    for (int t = 0; t < e.n; ++t) matching[t] = first(border[t] ^ g[t]);
                    int id = e.permutation_id(matching, e.n);
                    if (marked[id] == i + 1) return;
                    marked[id] = unsigned(i + 1);
                    for (auto &[cols, values] : actions) {
                        for (int t = 0; t < e.n; ++t) moved[cols[t]] = values[matching[t]];
                        int other = e.permutation_id(moved, e.n);
                        if (marked[other] != i + 1) {
                            marked[other] = unsigned(i + 1);
                            ++multiplicity;
                        }
                    }
                }
                G perm = {};
                int j = tables[b].lookup(e.inverse(border), perm);
                // Interchanging two identical bundles maps labelled triples
                // bijectively to those with the two graph classes reversed.
                if (same && size_t(j) < i) return;
                auto map = orbit.transform(perm);
                clock.tick((orbit.patterns.size() + 31) / 32);
                Word sum = 0;
                for (size_t k = 0; k < orbit.patterns.size(); ++k) sum += Word(lhs[i][k]) * rhs[j][map[k]];
                result += Wide(sum) * tables[a].labelled[i] * multiplicity * (same && size_t(j) > i ? 2 : 1);
            };
            if (c)
                e.extend(g, consume);
            else
                consume(g);
        }
    }
    // At most n! times the number of unrestricted Latin squares. The
    // product of the regular permanent bounds keeps this below 2^120
    // at order <=9. Each inner product uses <=1536 terms below 2^52.
    require(result % orbit.patterns.size() == 0);
    result /= orbit.patterns.size();
    info = "orbit factors order=" + std::to_string(e.n) + " graphs=" + std::to_string(l.patterns.size()) +
           " alignments=" + std::to_string(orbit.patterns.size()) + " classes=" + std::to_string(lhs.size());
    mpz_class z;
    mpz_import(z.get_mpz_t(), 1, 1, sizeof(result), 0, 0, &result);
    return z;
}
} // namespace GanakInt::labels::orbits
