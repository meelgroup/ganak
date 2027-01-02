// SPDX-License-Identifier: MIT
#pragma once
#include "project_enum.hpp"

namespace GanakInt::project_enum {

// The projected counters below are heuristic in what they recognize and in
// how fast they propagate, and both follow the order of the rows. Give them
// a private copy in a canonical order, so that permuting the clauses of the
// input, or the literals within a clause, changes neither the answer nor
// the work. Rows are grouped by their largest variable: if definitions are
// numbered after their inputs, as Tseitin encoders do, one pass in this
// order propagates from the inputs to the outputs.
class CanonicalFormula {
    uint32_t vars = 0;
    std::vector<uint32_t> show, opt_show;
    Rows rows;

  public:
    // Depends only on the sizes, which no permutation changes.
    template <class Formula> static uint64_t cost(const Formula &f) {
        uint64_t total = 4ULL * f.nVars();
        for (const auto &row : f.get_clauses())
            total += 8 + 8ULL * row.size();
        return total;
    }

    template <class Formula>
    explicit CanonicalFormula(const Formula &f)
        : vars(f.nVars()), show(f.get_sampl_vars()), opt_show(f.get_opt_sampl_vars()) {
        const auto &input = f.get_clauses();
        // Counting sort by largest variable. Empty clauses come first.
        std::vector<size_t> start(size_t(vars) + 2); // offsets of buckets 0..vars, then the end
        const auto bucket = [](const auto &row) {
            size_t top = 0;
            for (auto l : row)
                top = std::max<size_t>(top, l.var() + 1);
            return top;
        };
        for (const auto &row : input)
            ++start[bucket(row) + 1];
        for (size_t v = 1; v < start.size(); ++v)
            start[v] += start[v - 1];
        rows.resize(input.size());
        auto next = start;
        auto repeated = [](Lit a, Lit b) { return a.var() == b.var(); };
        bool cleanup = false;
        for (const auto &row : input) {
            auto &copy = rows[next[bucket(row)]++];
            copy.assign(row.begin(), row.end());
            std::sort(copy.begin(), copy.end());
            // Repeated heads can obscure gates and repeated inputs can
            // obscure binary aliases. The largest variable stays the same.
            auto at = std::adjacent_find(copy.begin(), copy.end(), repeated);
            if (at != copy.end()) {
                copy.erase(std::unique(at, copy.end()), copy.end());
                cleanup = true;
            }
        }
        // Within a group, short rows first and then by literals. Rows that
        // still tie are equal, so the sequence is unique.
        const auto before = [](const auto &a, const auto &b) {
            return a.size() != b.size() ? a.size() < b.size() : a < b;
        };
        for (size_t v = 0; v <= vars; ++v)
            std::sort(rows.begin() + start[v], rows.begin() + start[v + 1], before);
        // After removing repeated literals, a repeated variable means
        // opposite signs. Compact only after using all bucket offsets.
        if (cleanup)
            std::erase_if(rows, [&](const auto &row) {
                return std::adjacent_find(row.begin(), row.end(), repeated) != row.end();
            });
        rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
    }

    uint32_t nVars() const { return vars; }
    const std::vector<uint32_t> &get_sampl_vars() const { return show; }
    const std::vector<uint32_t> &get_opt_sampl_vars() const { return opt_show; }
    const Rows &get_clauses() const { return rows; }
};
} // namespace GanakInt::project_enum
