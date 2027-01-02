// SPDX-License-Identifier: MIT
#include "count.hpp"

#include "and_tables.hpp"
#include "methods.hpp"
#include "forward.hpp"
#include "inline.hpp"
#include "image.hpp"
#include "projected.hpp"
#include "simplify.hpp"
#include "sweep.hpp"

#include <algorithm>
#include <new>

namespace GanakInt::circuit {

static std::optional<mpz_class> unprojected(unsigned variables, const Clauses &clauses, Budget &budget,
                                            std::string &detail) {
    try {
        auto simplified = simplify({variables, clauses}, budget);
        if (simplified.unsatisfiable) {
            detail = "unsatisfiable by propagation";
            return mpz_class(0);
        }
        unsigned unused = 0;
        auto parts = components(simplified.formula, unused, budget);
        mpz_class total = mpz_class(1) << (simplified.free + unused);
        detail.clear();
        for (const auto &part : parts) {
            std::string method;
            auto count = count_affine(part, budget, method);
            if (!count) {
                std::string circuit;
                count = count_circuit(part, budget, circuit);
                method += "; " + circuit;
            }
            if (!count) {
                std::string forward;
                count = count_forward(part, budget, forward);
                if (!forward.empty()) method += ", " + forward;
            }
            detail += (detail.empty() ? "" : " | ") + method;
            if (!count) return {};
            total *= *count;
            if (total == 0) break;
        }
        detail += " | components " + std::to_string(parts.size());
        return total;
    } catch (const std::bad_alloc &) {
        detail += " | out of memory";
    }
    return {};
}

// Every route draws from one work budget. A decline leaves the caller's
// original CNF, variable numbering and projection untouched.
std::optional<mpz_class> count_cnf(unsigned variables, const Clauses &clauses, Budget &budget,
                                   std::string &detail, const Projection *visible) {
    detail.clear();
    if (!within_limits(variables, clauses) ||
        (visible && (visible->size() != variables + 1 || visible->front())))
        return {};
    auto attempt = [&](unsigned n, const Clauses &cs, const Projection *mask) -> std::optional<mpz_class> {
        budget.charge();
        if (!mask) {
            if (auto count = unprojected(n, cs, budget, detail)) return count;
            // A unit on a gate output can obscure the original definition.
            // Recover on the unmodified clauses and then restrict to pins.
            if (n <= 20000 && cs.size() <= 100000 &&
                std::any_of(cs.begin(), cs.end(), [](const Clause &c) { return c.size() == 1; })) {
                budget.charge();
                if (auto count = count_conditioned({n, cs}, budget, detail)) return count;
            }
        } else {
            if (auto count = count_projected(n, cs, *mask, budget, detail)) return count;
        }
        // Eliminate XOR-only variables and join local constraints on
        // their parity syndromes. Limit work on large circuit declines.
        if (n <= 30000 && cs.size() <= 150000) {
            budget.charge();
            std::string image;
            auto count = count_image({n, cs}, mask ? *mask : Projection(n + 1, 1), budget, image);
            if (count) detail = "affine image " + image;
            return count;
        }
        return {};
    };
    // All internal passes index variables directly by signed DIMACS
    // literal. Validate once before the first attempt, including the
    // paths that run after another method has declined.
    for (const auto &row : clauses) {
        budget.charge(1 + row.size());
        for (int l : row)
            if (!l || l < -int(variables) || l > int(variables)) return {};
    }
    // A complete table of a signed conjunction can otherwise exhaust
    // the budget constructing a large BDD before its short clauses
    // reveal the original gate. This rewrite preserves every model.
    auto normalized = [&](unsigned n, const Clauses &cs, const Projection *mask) -> std::optional<mpz_class> {
        if (auto compact = compress_and_tables(cs, budget)) {
            if (auto result = attempt(n, *compact, mask)) {
                detail = "compressed truth tables, " + detail;
                return result;
            }
        }
        return attempt(n, cs, mask);
    };
    if (auto count = normalized(variables, clauses, visible)) return count;
    budget.charge();
    Projection reduced;
    if (visible) reduced = *visible;
    // An OR definition can hide both a gate and a parity family.
    // Preserve the unsplit attempt even if inlining is unhelpful.
    auto inlined = inline_disjunction_tree(variables, clauses, budget, visible ? &reduced : nullptr);
    if (inlined) {
        auto result = normalized(inlined->n, inlined->clauses, visible ? &reduced : nullptr);
        if (result) {
            detail = "inlined " + std::to_string(variables - inlined->n) + " ORs, " + detail;
            return result;
        }
    }
    if (visible) {
        try {
            if (auto z = budget.limited(32'000'000, [&](Budget &b) {
                    return count_projection_sweep(variables, clauses, *visible, b, detail);
                })) return z;
        } catch (const OutOfBudget &) {
            detail = "projection sweep work limit";
        }
        try {
            return budget.limited(64'000'000, [&](Budget &b) {
                return count_grouped_projection(variables, clauses, *visible, b, detail);
            });
        } catch (const OutOfBudget &) {
            detail = "grouped projection work limit";
        }
    }
    return {};
}

std::optional<mpz_class> count_cnf(unsigned variables, const Clauses &clauses, uint64_t work_limit,
                                   std::string &detail, const Projection *visible, uint64_t *work_used) {
    return with_budget(work_limit, detail, work_used, [&](Budget &budget) {
        return count_cnf(variables, clauses, budget, detail, visible);
    });
}

} // namespace GanakInt::circuit
