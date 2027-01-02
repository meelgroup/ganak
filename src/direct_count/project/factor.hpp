// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <bit>
#include <tuple>

namespace GanakInt::project_factor {

// Recover a shared disjunction after resolution. For projected counting
// (D | x) & (D | y) = exists t. (D | t) & (-t | x) & (-t | y).
// t is fresh, hidden and unpriced. In general it is NOT unique. Never
// introduce such a variable for ordinary model counting.
inline unsigned factor(circuit::Formula &f, circuit::Budget &work) {
    // At k literals per row, adding a variable and a row costs k+4
    // literals instead of 2k. Require a strict saving even with a
    // two-word row overhead. Bound index storage to 2^20 entries.
    constexpr size_t min_size = 7, capacity = 1U << 20;
    struct Deletion {
        uint64_t key;
        uint32_t row, position;
    };
    auto &rows = f.clauses;
    work.charge(rows.size());
    size_t entries = 0;
    for (const auto &row : rows)
        if (row.size() >= min_size && (entries += row.size()) > capacity) return 0;
    if (!entries) return 0;
    work.charge(entries * (6 + std::bit_width(entries)));
    std::vector<Deletion> index;
    index.reserve(entries);
    auto tag = [](int x) {
        uint64_t t = uint32_t(x) * 0x9e3779b97f4a7c15ULL;
        return (t ^ (t >> 31)) * 0xbf58476d1ce4e5b9ULL;
    };
    for (uint32_t i = 0; i < rows.size(); ++i) {
        const auto &c = rows[i];
        if (c.size() < min_size) continue;
        uint64_t all = 0;
        for (int x : c) all += tag(x);
        for (uint32_t j = 0; j < c.size(); ++j)
            index.push_back({all - tag(c[j]), i, j});
    }
    std::sort(index.begin(), index.end(), [](Deletion a, Deletion b) {
        return std::tie(a.key, a.row, a.position) < std::tie(b.key, b.row, b.position);
    });
    // The fingerprint is only a lookup key. Skip ambiguous matches and
    // compare full literal multisets before changing either clause.
    const auto initial = f.n;
    std::vector<uint8_t> taken(rows.size());
    for (size_t i = 0, end; i < index.size(); i = end) {
        for (end = i+1; end < index.size() && index[end].key == index[i].key; ++end) {}
        if (end != i+2) continue;
        auto a = index[i], b = index[i+1];
        if (a.row == b.row || taken[a.row] || taken[b.row]) continue;
        auto &u = rows[a.row], &v = rows[b.row];
        if (u.size() != v.size()) continue;
        int x = u[a.position], y = v[b.position];
        if (x == y) continue;
        work.charge(2 * u.size() * (2 + std::bit_width(u.size())));
        auto core = [](circuit::Clause c, unsigned j) {
            c.erase(c.begin() + j);
            std::sort(c.begin(), c.end());
            return c;
        };
        if (core(u, a.position) != core(v, b.position)) continue;
        taken[a.row] = taken[b.row] = 1;
        int t = int(++f.n);
        u[a.position] = t;
        v = {-t, x};
        rows.push_back({-t, y});
    }
    return f.n - initial;
}
} // namespace GanakInt::project_factor
