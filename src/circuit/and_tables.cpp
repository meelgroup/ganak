// SPDX-License-Identifier: MIT
#include "and_tables.hpp"

#include <algorithm>
#include <map>

namespace GanakInt::circuit {

std::optional<Clauses> compress_and_tables(const Clauses &clauses, Budget &budget) {
    // Group full-width clauses by scope. Their signs identify exactly
    // the forbidden rows in the local truth table.
    constexpr unsigned max_inputs = 8;
    if (clauses.size() > 150000)
        return {};
    struct Row {
        unsigned mask, index;
    };
    std::map<Clause, std::vector<Row>> groups;
    for (unsigned i = 0; i < clauses.size(); ++i) {
        const auto &c = clauses[i];
        budget.charge(1 + c.size());
        if (c.size() < 3 || c.size() > max_inputs + 1)
            continue;
        Clause scope = c;
        std::sort(scope.begin(), scope.end(), [](int a, int b) { return var_of(a) < var_of(b); });
        unsigned mask = 0;
        for (unsigned j = 0; j < scope.size(); ++j) {
            mask |= unsigned(scope[j] < 0) << j;
            scope[j] = var_of(scope[j]);
        }
        if (std::adjacent_find(scope.begin(), scope.end()) == scope.end())
            groups[scope].push_back({mask, i});
    }

    std::vector<bool> used(clauses.size());
    Clauses out;
    for (const auto &[scope, rows] : groups) {
        const unsigned n = unsigned(scope.size());
        if (rows.size() != (1u << (n - 1)))
            continue;
        for (unsigned j = 0; j < n; ++j) {
            budget.charge(1 + rows.size());
            const unsigned bit = 1u << j;
            unsigned negatives = 0;
            for (auto r : rows)
                negatives += bool(r.mask & bit);
            if (negatives != 1 && negatives + 1 != rows.size())
                continue;
            // Each assignment of the other variables must forbid exactly
            // one output value. The exceptional output occurs on one row.
            bool seen[1u << (max_inputs + 1)]{};
            unsigned special = 0;
            bool complete = true;
            for (auto r : rows) {
                unsigned inputs = r.mask & ~bit;
                if (seen[inputs]) {
                    complete = false;
                    break;
                }
                seen[inputs] = true;
                if (bool(r.mask & bit) == (negatives == 1))
                    special = r.mask;
            }
            if (!complete)
                continue;
            int y = (special & bit) ? -scope[j] : scope[j];
            Clause reverse{y};
            for (unsigned k = 0; k < n; ++k)
                if (k != j) {
                    int x = (special & (1u << k)) ? scope[k] : -scope[k];
                    reverse.push_back(-x);
                    out.push_back({-y, x});
                }
            out.push_back(std::move(reverse));
            for (auto r : rows)
                used[r.index] = true;
            break;
        }
    }
    if (out.empty())
        return {};
    for (unsigned i = 0; i < clauses.size(); ++i)
        if (!used[i]) {
            budget.charge(1 + clauses[i].size());
            out.push_back(clauses[i]);
        }
    return out;
}

} // namespace GanakInt::circuit
