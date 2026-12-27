// SPDX-License-Identifier: MIT
#pragma once
#include "project_reduce.hpp"

namespace GanakInt::project_enum::reduction {
// Guess an order for one more reduction attempt. No guesses become
// constraints. The only change to the formula is a variable permutation.
inline RowIds dependency_order(const Rows &rows, uint32_t n, const RowIds &show,
                               circuit::Budget &work, uint32_t fanout = 32) {
    size_t entries = 0;
    work.charge(20ULL * n + rows.size());
    for (const auto &row : rows) {
        if (row.empty() || row.size() > 128)
            throw Decline{};
        entries += row.size();
        work.charge(8 * row.size() + 2 * row.size() * row.size());
    }
    if (entries > 32000000)
        throw Decline{};
    // Missing counts other occurrences that have not been placed yet,
    // summed over every clause of one polarity. Start with the projection,
    // units and high fan-out signals, which often feed many definitions.
    RowIds missing(2 * n), occ(2 * n), offset(n + 1), ids(entries);
    for (const auto &row : rows)
        for (auto l : row) {
            missing[l.toInt()] += row.size() - 1;
            ++occ[l.toInt()];
            ++offset[l.var()];
        }
    for (unsigned i = 1; i <= n; i++)
        offset[i] += offset[i - 1];
    for (uint32_t i = 0; i < rows.size(); i++)
        for (auto l : rows[i])
            ids[--offset[l.var()]] = i;
    RowIds rank(n, UINT32_MAX), queue;
    queue.reserve(n);
    auto place = [&](uint32_t v) {
        if (rank[v] == UINT32_MAX) {
            rank[v] = queue.size();
            queue.push_back(v);
        }
    };
    for (auto v : show)
        place(v);
    for (uint32_t v = 0; v < n; v++) {
        // A signal with just two opposing binary links can be the
        // common target of a pair of complementary threshold cones.
        const auto x = 2 * v;
        const bool link = occ[x] == 1 && occ[x + 1] == 1 && missing[x] == 1 && missing[x + 1] == 1;
        if (link || occ[x] + occ[x + 1] >= fanout)
            place(v);
    }
    for (const auto &r : rows)
        if (r.size() == 1)
            place(r.front().var());
    const auto initial = queue.size();
    // A gate with uses in both polarities (e.g. XOR) may never own
    // all occurrences of either sign. Keep a second queue for signals
    // with at least one ready clause of each sign. Drain it only after
    // the stronger, one-sided definition criterion has stalled.
    std::vector<uint8_t> ready(n);
    RowIds deferred;
    for (size_t j = 0; j < queue.size(); j++) {
        auto v = queue[j];
        for (auto i = offset[v]; i < offset[v + 1]; i++) {
            const auto &r = rows[ids[i]];
            uint32_t last = 0, pending = 0;
            for (auto l : r) {
                if (rank[l.var()] != UINT32_MAX)
                    continue;
                last = l.toInt();
                ++pending;
                // A single binary link to an output is often a use, not
                // a definition. Wait for the opposite side to be ready.
                if (--missing[last] == 0 && (j >= initial || occ[last] != 1 || r.size() != 2))
                    place(l.var());
            }
            if (pending == 1 && ready[last / 2] != 3) {
                ready[last / 2] |= 1U << (last & 1);
                if (ready[last / 2] == 3)
                    deferred.push_back(last / 2);
            }
        }
        if (j + 1 == queue.size()) {
            for (auto u : deferred)
                place(u);
            deferred.clear();
        }
    }
    // Place unresolved variables (including possible output targets)
    // before the gates so their linking clauses remain visible.
    uint32_t next = show.size(), shift = n - queue.size();
    for (auto &id : rank) {
        if (id == UINT32_MAX)
            id = next++;
        else if (id >= show.size())
            id += shift;
    }
    return rank;
}

inline std::optional<Network> retry(const Rows &rows, uint32_t n, const RowIds &show,
                                    circuit::Budget &work, uint32_t fanout = 32) try {
    auto rank = dependency_order(rows, n, show, work, fanout);
    RowIds projected = show;
    for (auto &v : projected)
        v = rank[v];
    Rows ordered(rows);
    for (auto &r : ordered) {
        for (auto &l : r)
            l = Lit(rank[l.var()], l.sign());
        std::sort(r.begin(), r.end());
    }
    // Input rows are already canonical. Keep their stable iteration order.
    return reduce(ordered, n, projected, work, true);
} catch (const Decline &) {
    return {};
}
} // namespace GanakInt::project_enum::reduction
