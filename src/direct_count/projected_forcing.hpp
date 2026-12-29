// SPDX-License-Identifier: MIT
#pragma once

#include "circuit/formula.hpp"

#include <deque>
#include <string>

namespace GanakInt::projected_forcing {

using Stop = circuit::OutOfBudget;

// Delete individually blocked clauses, never using a projected pivot.
// If a model of the remaining clauses falsifies the deleted clause C,
// flip its pivot x. Every live clause D containing -x has another literal
// opposite to one in C, hence D remains satisfied. This repairs a witness
// without touching the projection. Apply the argument in reverse deletion
// order. It does not preserve the number of unprojected witnesses.
struct Counter {
    circuit::Budget work;
    std::string reason = "input limits";

    explicit Counter(uint64_t limit = 60'000'000) : work(limit) {}

    bool count(int n, const circuit::Clauses &rows, const circuit::Clause &show, mpz_class &answer,
               std::string *trace = nullptr) {
        std::string steps;
        if (n <= 0 || show.empty() || show.size() > 384 || !circuit::within_limits(n, rows))
            return false;
        circuit::Projection visible(n + 1);
        for (int v : show) {
            if (v <= 0 || v > n || visible[v]) return false;
            visible[v] = 1;
        }

        std::vector<circuit::Clause> occ(2 * n + 1);
        std::deque<int> queue;
        std::vector<bool> live(rows.size(), true), queued(rows.size(), true);
        std::vector<bool> mark(2 * n + 1);
        work.charge(n + rows.size());
        for (int i = 0; i < int(rows.size()); ++i) {
            work.charge(rows[i].size());
            for (int x : rows[i]) occ[n + x].push_back(i);
            queue.push_back(i);
        }

        auto blocked = [&](int x) {
            if (visible[circuit::var_of(x)]) return false;
            for (int j : occ[n - x]) {
                work.charge();
                if (!live[j]) continue;
                bool tautology = false;
                for (int y : rows[j]) {
                    work.charge();
                    if (y != -x && mark[n - y]) {
                        tautology = true;
                        break;
                    }
                }
                if (!tautology) return false;
            }
            return true;
        };

        size_t remaining = rows.size();
        while (!queue.empty()) {
            int i = queue.front();
            queue.pop_front();
            queued[i] = false;
            const auto &row = rows[i];
            work.charge(1 + 3 * row.size());
            for (int x : row) mark[n + x] = true;
            const auto pivot = std::find_if(row.begin(), row.end(), blocked);
            for (int x : row) mark[n + x] = false;
            if (pivot == row.end()) continue;
            // Same X syntax as count 1. Every live resolvent clashes, so
            // the list of subsumption hints is always empty.
            if (trace)
                steps += "X " + std::to_string(i + 1) + " " + std::to_string(*pivot) + " 0\n";
            live[i] = false;
            --remaining;
            // Only clauses with an opposite occurrence can become blocked.
            for (int x : row) {
                if (visible[circuit::var_of(x)]) continue;
                work.charge(occ[n - x].size());
                for (int j : occ[n - x]) {
                    if (live[j] && !queued[j]) {
                        queued[j] = true;
                        queue.push_back(j);
                    }
                }
            }
        }

        // Retry only after substantial reduction. Keep projected variables
        // absent from the residual, since they still contribute a factor two.
        if (remaining * 2 >= rows.size()) {
            reason = "at least half the clauses remain";
            return false;
        }
        circuit::Clauses reduced;
        reduced.reserve(remaining);
        for (size_t i = 0; i < rows.size(); ++i) {
            if (!live[i]) continue;
            work.charge(1 + rows[i].size());
            reduced.push_back(rows[i]);
        }
        if (!remaining) {
            answer = mpz_class(1) << show.size();
            if (trace) *trace = std::move(steps);
            return true;
        }
        std::string detail;
        auto z = circuit::count_cnf(n, reduced, work, detail, &visible);
        if (!z) {
            reason = "residual circuit declined " + detail;
            return false;
        }
        answer = *z;
        if (trace) *trace = std::move(steps);
        return true;
    }
};

} // namespace GanakInt::projected_forcing
