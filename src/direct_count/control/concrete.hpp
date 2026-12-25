// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/truth_table.hpp"

namespace GanakInt::control::word_order {
// The concrete projection repeatedly evaluates the same CNFs on different
// bit vectors. A program is usable only if total definitions account for
// all clauses and determine every output and internal coordinate.
struct ConcreteProgram {
    struct Step {
        int output;
        FunctionTable function;
    };
    std::vector<Step> steps;
    uint64_t cost = 0;
    bool complete = false;

    void compile(const Clauses &rows, const Clause &vars, Clause known, Budget &b) {
        std::vector<std::vector<uint32_t>> ready(known.size());
        std::vector<uint8_t> used(rows.size());
        size_t remaining = rows.size();
        while (remaining) {
            b.charge(rows.size() + vars.size());
            for (unsigned i = 0; i < rows.size(); ++i) {
                if (used[i]) continue;
                int v = 0;
                b.charge(rows[i].size());
                for (int l : rows[i])
                    if (!known[var_of(l)]) {
                        if (v) {
                            v = -1;
                            break;
                        }
                        v = var_of(l);
                    }
                if (!v) return;
                if (v > 0) ready[v].push_back(i);
            }
            size_t before = remaining;
            for (int v : vars) {
                auto &ids = ready[v];
                if (ids.empty()) continue;
                // A single unit is a constant gate. All other definitions
                // use the same proof as the ordinary circuit compiler.
                std::optional<FunctionTable> table;
                if (ids.size() == 1 && rows[ids[0]].size() == 1)
                    table = FunctionTable{{}, Table{uint64_t(rows[ids[0]][0] > 0)}};
                else
                    table = table_definition(rows, v, ids, b);
                if (table) {
                    cost += 1 + table->inputs.size();
                    steps.push_back({v, std::move(*table)});
                    known[v] = 1;
                    remaining -= ids.size();
                    for (auto i : ids) used[i] = true;
                }
                ids.clear();
            }
            if (before == remaining) return;
        }
        complete = std::all_of(vars.begin(), vars.end(), [&](int v) { return known[v]; });
    }

    void evaluate(std::vector<uint32_t> &values, Budget &b) const {
        b.charge(cost);
        for (auto &step : steps) {
            unsigned row = 0;
            auto &args = step.function.inputs;
            for (unsigned i = 0; i < args.size(); ++i) row |= values[args[i]] << i;
            values[step.output] = table_bit(step.function.values, row);
        }
    }
};
} // namespace GanakInt::control::word_order
