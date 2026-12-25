// SPDX-License-Identifier: MIT
// Optional CLI adapter. Including count.hpp alone does not require CaDiCaL.
#pragma once
#include "count.hpp"

#include <cadical.hpp>

namespace GanakInt::control {
namespace detail {

// Each SAT answer yields one extendible pattern. Block exactly its
// projection, so no assignment to other variables can repeat it.
// Only a final UNSAT answer certifies completeness.
inline std::optional<circuit::Clauses> enumerate(const circuit::Formula &f, const circuit::Clause &indicators,
                                                 circuit::Budget &budget) {
    constexpr size_t max_patterns = 4096;
    if (indicators.empty() || indicators.size() > 1024) return {};
    CaDiCaL::Solver solver;
    solver.set("quiet", 1);
    for (const auto &row : f.clauses) {
        budget.charge(row.size() + 1);
        for (int l : row) solver.add(l);
        solver.add(0);
    }
    for (int v : indicators) solver.freeze(v);
    circuit::Clauses patterns;
    for (;;) {
        budget.charge(f.n + 3 * indicators.size());
        const int decisions = int(std::min<uint64_t>(2'000'000, budget.remaining()));
        const int conflicts = std::min(100'000, decisions / 8);
        if (!conflicts || !solver.limit("decisions", decisions) || !solver.limit("conflicts", conflicts))
            return {};
        const auto before = solver.get_statistic_value("ticks");
        const int status = solver.solve();
        const auto after = solver.get_statistic_value("ticks");
        if (before < 0 || after < before) return {};
        budget.charge(after - before);
        if (status == 20) return patterns;
        if (status != 10 || patterns.size() == max_patterns) return {};

        auto &pattern = patterns.emplace_back();
        pattern.reserve(indicators.size());
        for (int v : indicators) {
            const int lit = solver.val(v);
            if (lit != v && lit != -v) return {};
            pattern.push_back(lit);
        }
        for (int l : pattern) solver.add(-l);
        solver.add(0);
    }
}
} // namespace detail

inline std::optional<mpz_class> count_patterns(unsigned n, const circuit::Clauses &rows,
                                               circuit::Budget &budget, std::string &detail) {
    return count_with_patterns(n, rows, budget, detail, detail::enumerate);
}
} // namespace GanakInt::control
