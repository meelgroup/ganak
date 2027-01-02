// SPDX-License-Identifier: MIT
#pragma once

// A binary link can rule out a large cube or many related tuples.
// Certify its exact effect by two inclusions, without enumerating them.
#include "complement.hpp"
#include "simplify.hpp"

#include <bit>
#include <cadical.hpp>

namespace GanakInt::circuit::completion::link {

using Incidence = std::vector<std::vector<unsigned>>;

// Seek binary rows whose variables never occur together elsewhere.
// A reverse implication in an AND definition would have another row
// containing the pair. Uniqueness is only a recognition heuristic.
inline std::vector<unsigned> link_rows(int n, const Clauses &rows, const Incidence &occ, Budget &b) {
    std::vector<unsigned> links;
    for (unsigned i = 0; i < rows.size(); ++i) {
        if (rows[i].size() != 2) continue;
        int x = var_of(rows[i][0]), y = var_of(rows[i][1]);
        auto size = [&](int v) { return occ[n + v].size() + occ[n - v].size(); };
        if (size(x) > size(y)) std::swap(x, y);
        bool paired = false;
        for (int l : {x, -x}) {
            for (unsigned j : occ[n + l]) {
                if (i == j) continue;
                b.charge(1 + std::bit_width(rows[j].size()));
                if (std::binary_search(rows[j].begin(), rows[j].end(), y,
                        [](int a, int d) { return var_of(a) < var_of(d); })) {
                    paired = true;
                    break;
                }
            }
            if (paired) break;
        }
        if (!paired) {
            if (links.size() == max_rounds) return {};
            links.push_back(i);
        }
    }
    return links;
}

// If all cross-resolvents on a hidden variable are tautologies, its
// incident clauses can all be dropped. No assignment to the remaining
// variables can require both polarities. Restore in reverse. Remember
// a pair preventing a deletion until one of its rows disappears.
inline bool total_without(int n, const Clauses &rows, const Projection &visible, const Incidence &occ,
                          const std::vector<unsigned> &links, unsigned max_degree, Budget &b) {
    b.charge(10 * n + 2 * rows.size());
    std::vector<bool> live(rows.size(), true), queued(n + 1);
    size_t left = rows.size() - links.size();
    std::vector<unsigned> degree(2 * n + 1);
    std::vector<uint64_t> mark(2 * n + 1);
    for (int l = -n; l <= n; ++l) degree[n + l] = unsigned(occ[n + l].size());
    for (unsigned i : links) {
        live[i] = false;
        for (int l : rows[i]) --degree[n + l];
    }
    std::vector<std::pair<unsigned, unsigned>> clash(n + 1, {links.front(), links.front()});
    Clause pending;
    auto schedule = [&](int x) {
        if (visible[x] || queued[x]) return;
        auto [i, j] = clash[x];
        if (live[i] && live[j]) return;
        if (std::min(degree[n + x], degree[n - x]) > max_degree) return;
        queued[x] = true;
        pending.push_back(x);
    };
    for (int v = 1; v <= n; ++v) schedule(v);
    uint64_t stamp = 0;
    for (size_t head = 0; head < pending.size(); ++head) {
        const int v = pending[head];
        const int x = degree[n + v] < degree[n - v] ? v : -v;
        auto blocked = [&] {
            for (unsigned i : occ[n + x]) {
                b.charge();
                if (!live[i]) continue;
                b.charge(rows[i].size());
                ++stamp;
                for (int l : rows[i])
                    if (l != x) mark[n - l] = stamp;
                for (unsigned j : occ[n - x]) {
                    b.charge();
                    if (!live[j]) continue;
                    b.charge(rows[j].size());
                    if (std::none_of(rows[j].begin(), rows[j].end(), [&](int l) { return mark[n + l] == stamp; })) {
                        clash[v] = {i, j};
                        return false;
                    }
                }
            }
            return true;
        };
        if (blocked())
            for (int l : {v, -v}) {
                b.charge(occ[n + l].size());
                for (unsigned i : occ[n + l])
                    if (live[i]) {
                        live[i] = false;
                        --left;
                        b.charge(rows[i].size());
                        for (int y : rows[i]) {
                            --degree[n + y];
                            schedule(var_of(y));
                        }
                    }
            }
        queued[v] = false;
    }
    return left == 0;
}

// Linear propagation before simplification, including long chains.
// Only necessary conditions on rejected projections are needed.
inline std::optional<Clause> propagate_link(int n, const Clauses &rows, const Incidence &occ,
                                          const std::vector<bool> &removed, Clause pending, Budget &b) {
    b.charge(n + 2 * rows.size());
    // After crossing off false literals, the XOR of all remaining
    // literals gives the last one when the count reaches one. True
    // literals need not be crossed off, so they can be queued again.
    Clause values(n + 1), size(rows.size()), sum(rows.size());
    for (unsigned i = 0; i < rows.size(); ++i) {
        if (removed[i]) continue;
        size[i] = int(rows[i].size());
        b.charge(rows[i].size());
        for (int l : rows[i]) sum[i] ^= l;
        if (size[i] == 1) pending.push_back(sum[i]);
    }
    while (!pending.empty()) {
        const int l = pending.back();
        pending.pop_back();
        int &v = values[var_of(l)];
        if (v == -l) return {};
        if (v) continue;
        v = l;
        b.charge(1 + occ[n - l].size());
        for (unsigned i : occ[n - l]) {
            if (removed[i]) continue;
            sum[i] ^= -l;
            if (--size[i] == 0) return {};
            if (size[i] == 1) pending.push_back(sum[i]);
        }
    }
    return values;
}

// A relaxed witness falsifying this link must obey the propagated pins
// and every visible consequence of the residual. With multiple links
// both endpoints matter, so propagate their joint failure. Keep the
// cheaper one-sided consequences for single links with complex residuals.
inline std::optional<Clauses> conditions(int n, const Clauses &rows, const Projection &visible,
                                         const Incidence &occ, const std::vector<bool> &removed,
                                         const Clause &link, bool single, Budget &b) {
    Clause best;
    unsigned fixed = 0;
    const unsigned shown = std::count_if(visible.begin(), visible.end(), [](auto v) { return v != 0; });
    for (unsigned j = 0; j < (single ? 2u : 1u); ++j) {
        Clause pins{-link[j]};
        if (!single) pins.push_back(-link[1]);
        auto pin = propagate_link(n, rows, occ, removed, std::move(pins), b);
        if (!pin) return {};
        b.charge(n);
        unsigned score = 0;
        for (int x = 1; x <= n; ++x) score += visible[x] && (*pin)[x];
        if (best.empty() || score > fixed) {
            fixed = score;
            best = std::move(*pin);
        }
    }
    Clauses necessary;
    for (int x = 1; x <= n; ++x)
        if (visible[x] && best[x]) necessary.push_back({best[x]});
    if (fixed < shown) {
        Clauses residual;
        for (unsigned i = 0; i < rows.size(); ++i) {
            if (removed[i]) continue;
            b.charge(1 + 2 * rows[i].size());
            Clause row;
            bool satisfied = false;
            for (int l : rows[i]) {
                satisfied |= best[var_of(l)] == l;
                if (!best[var_of(l)]) row.push_back(l);
            }
            if (!satisfied) residual.push_back(std::move(row));
        }
        auto f = simplify_preserving_projection(n, std::move(residual), visible, b);
        if (f.unsatisfiable) return {};
        for (auto &row : f.formula.clauses) {
            b.charge(1 + row.size());
            if (std::all_of(row.begin(), row.end(), [&](int l) { return visible[var_of(l)]; }))
                necessary.push_back(std::move(row));
        }
    }
    return necessary;
}

// Each set is a CNF on the same densely numbered visible coordinates.
// Keep aliases and signs until AFTER intersection: two equally sized
// sets need not pin the same bits or the same parity.
struct Exclusions {
    Formula intersection;
    std::vector<Clauses> sets;
    Budget &b;

    size_t size() const { return intersection.clauses.size(); }
    void restore(size_t before) { intersection.clauses.resize(before); }

    std::optional<mpz_class> intersect(size_t i) {
        b.charge(intersection.n + 1);
        for (const auto &row : sets[i]) {
            b.charge(1 + row.size());
            intersection.clauses.push_back(row);
        }
        auto g = simplify(intersection, b);
        if (g.unsatisfiable) return mpz_class(0);
        if (!g.formula.clauses.empty()) return {};
        return mpz_class(1) << g.free;
    }
};

// Removing every link gives at least one witness for every projection.
// A rejected tuple must falsify SOME link in that witness, hence lie in
// the union. Conversely, refute each set against the complete original
// formula. This also handles incompatible choices of hidden witnesses.
template <class Solve>
inline std::optional<mpz_class> count(int n, const Clauses &rows, const Projection &visible, Budget &b,
                                      std::string &detail, Solve solve, const Limits &limits = {}) {
    b.charge(2 * n + rows.size());
    Incidence occ(2 * n + 1);
    for (unsigned i = 0; i < rows.size(); ++i) {
        b.charge(1 + rows[i].size());
        for (int l : rows[i]) occ[n + l].push_back(i);
    }
    auto links = link_rows(n, rows, occ, b);
    detail = "no bounded set of binary links";
    if (links.empty()) return {};
    detail = "unproved coverage without links";
    if (!total_without(n, rows, visible, occ, links, limits.degree, b)) return {};
    b.charge(n + rows.size());
    std::vector<bool> removed(rows.size());
    for (auto i : links) removed[i] = true;
    Clause name(n + 1);
    unsigned shown = 0;
    for (int x = 1; x <= n; ++x)
        if (visible[x]) name[x] = ++shown;
    Exclusions rejected{{shown, {}}, {}, b};
    detail = "uncertified link exclusion";
    for (auto i : links) {
        auto necessary = conditions(n, rows, visible, occ, removed, rows[i], links.size() == 1, b);
        if (!necessary) continue;
        CaDiCaL::Solver sat;
        sat.set("quiet", 1);
        auto add = [&](const Clauses &part) {
            for (const auto &row : part) {
                b.charge(1 + row.size());
                for (int l : row) sat.add(l);
                sat.add(0);
            }
        };
        add(rows);
        add(*necessary);
        if (solve(sat) != 20) return {};
        for (auto &row : *necessary)
            for (int &l : row) l = l > 0 ? name[l] : -name[-l];
        rejected.sets.push_back(std::move(*necessary));
    }
    auto result = complement(shown, rejected.sets.size(), b, rejected);
    if (result) detail = "binary links " + std::to_string(links.size());
    return result;
}

} // namespace GanakInt::circuit::completion::link
