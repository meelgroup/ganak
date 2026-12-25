// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/formula.hpp"

#include <iterator>
#include <map>
#include <set>

namespace GanakInt::control {

// (C | a | b) & (C | !a | !b) == C | (a XOR b).  The four clauses
// defining the fresh variable preserve exactly one extension per model.
// Inputs must be normalized in increasing order of variable number.
class Comparisons {
    using Clause = circuit::Clause;
    using Clauses = circuit::Clauses;
    circuit::Budget &budget;
    unsigned n;
    std::map<std::pair<int, int>, int> symbols;
    Clauses definitions;

    int literal(int a, int b, bool create) {
        const int x = circuit::var_of(a), y = circuit::var_of(b);
        auto it = symbols.find({x, y});
        if (it == symbols.end()) {
            if (!create || symbols.size() >= 4096 || n >= 200000) return 0;
            const int z = ++n;
            budget.charge(32);
            it = symbols.emplace(std::pair{x, y}, z).first;
            definitions.push_back({x, y, -z});
            definitions.push_back({-x, -y, -z});
            definitions.push_back({x, -y, z});
            definitions.push_back({-x, y, z});
        }
        return (a < 0) == (b < 0) ? it->second : -it->second;
    }
    bool fold(std::set<Clause> &rows, bool create) {
        for (auto i = rows.begin(); i != rows.end(); ++i)
            for (auto j = std::next(i); j != rows.end(); ++j) {
                const auto &a = *i, &b = *j;
                budget.charge(a.size() + 1);
                if (a.size() != b.size()) continue;
                int first = 0, second = 0;
                bool compatible = true;
                for (size_t t = 0; t < a.size(); ++t) {
                    if (a[t] == b[t]) continue;
                    if (a[t] != -b[t] || second) {
                        compatible = false;
                        break;
                    }
                    if (!first)
                        first = a[t];
                    else
                        second = a[t];
                }
                if (!compatible || !second) continue;
                const int z = literal(first, second, create);
                if (!z) continue;
                Clause row;
                for (int l : a)
                    if (l != first && l != second) row.push_back(l);
                row.push_back(z);
                std::sort(row.begin(), row.end(),
                          [](int x, int y) { return circuit::var_of(x) < circuit::var_of(y); });
                rows.erase(i);
                rows.erase(j);
                rows.insert(std::move(row));
                return true;
            }
        return false;
    }

  public:
    Comparisons(unsigned vars, circuit::Budget &work) : budget(work), n(vars) {}

    unsigned run(Clauses &rows) {
        // Discover comparisons on wide scopes before folding matching short
        // implications. Leave unrelated gates and short parity proofs alone.
        for (bool wide : {true, false}) {
            if (!wide && symbols.empty()) break;
            std::map<Clause, std::vector<size_t>> groups;
            for (size_t i = 0; i < rows.size(); ++i) {
                auto &r = rows[i];
                if (wide ? (r.size() < 6 || r.size() > 257) : r.size() != 3) continue;
                budget.charge(4 * r.size());
                Clause key;
                for (int l : r) key.push_back(circuit::var_of(l));
                groups[std::move(key)].push_back(i);
            }
            std::vector<bool> remove(rows.size());
            for (const auto &[scope, ids] : groups) {
                if (ids.size() < 2 || ids.size() > 64) continue;
                std::set<Clause> terms;
                for (auto i : ids) terms.insert(std::move(rows[i]));
                while (terms.size() > 1 && fold(terms, wide)) {
                }
                auto term = terms.begin();
                for (auto i : ids) {
                    if (term == terms.end())
                        remove[i] = true;
                    else
                        rows[i] = *term++;
                }
            }
            size_t k = 0;
            for (size_t i = 0; i < rows.size(); ++i)
                if (!remove[i]) {
                    if (k != i) rows[k] = std::move(rows[i]);
                    ++k;
                }
            rows.resize(k);
        }
        for (auto &row : definitions) rows.push_back(std::move(row));
        return n;
    }
};
} // namespace GanakInt::control
