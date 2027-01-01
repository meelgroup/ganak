// SPDX-License-Identifier: MIT
#include "count.hpp"

#include "and_tables.hpp"
#include "methods.hpp"
#include "forward.hpp"
#include "inline.hpp"
#include "image.hpp"
#include "projected.hpp"
#include "simplify.hpp"

#include <algorithm>
#include <new>

namespace GanakInt::circuit {

// One connected, simplified formula without weights.
static std::optional<mpz_class> count_part(const Formula &part, Budget &budget, std::string &method) {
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
    return count;
}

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
            auto count = count_part(part, budget, method);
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

// The weighted count over integer weights. A component without a weighted
// variable is counted as usual. In the others only the circuit method
// knows how to carry the weights.
std::optional<mpz_class> count_weighted_formula(const Formula &formula, const Weights &weights, Budget &budget,
                                                std::string &detail, bool &unsatisfiable,
                                                const CircuitLimits &limits) {
    try {
        auto simplified = simplify(formula, budget, nullptr, &weights);
        if (simplified.unsatisfiable) {
            detail = "unsatisfiable by propagation";
            unsatisfiable = true;
            return mpz_class(0);
        }
        unsigned unused = 0;
        ComponentSources sources;
        const auto parts = partition(simplified.formula.n, simplified.formula.clauses, unused, budget, {}, &sources);
        std::vector<size_t> order(parts.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return parts[a].n > parts[b].n; });
        mpz_class total = simplified.factor << (simplified.free + unused);
        detail.clear();
        size_t heavy_parts = 0;
        for (const size_t i : order) {
            const Formula &part = parts[i];
            budget.charge(part.n);
            Weights local(part.n);
            bool heavy = false;
            for (unsigned v = 1; v <= part.n; ++v) {
                const unsigned source = sources[i][v];
                if (!simplified.weights.weighted[source]) continue;
                local.set(v, simplified.weights.pos[source], simplified.weights.neg[source]);
                local.weighted[v] = 1;
                heavy = true;
            }
            std::string method;
            const auto count = heavy ? count_circuit(part, budget, method, limits, &local) : count_part(part, budget, method);
            heavy_parts += heavy;
            detail += (detail.empty() ? "" : " | ") + method;
            if (!count) return {};
            total *= *count;
        }
        detail += " | components " + std::to_string(parts.size()) + ", with weights " + std::to_string(heavy_parts);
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
        if (result) detail = "inlined " + std::to_string(variables - inlined->n) + " ORs, " + detail;
        return result;
    }
    return {};
}

std::optional<mpq_class> count_weighted(unsigned variables, const Clauses &clauses, const LiteralWeights &weights,
                                        uint64_t work_limit, std::string &detail, bool &unsatisfiable,
                                        uint64_t *work_used) {
    unsatisfiable = false;
    detail.clear();
    if (!within_limits(variables, clauses) || weights.size() != variables + 1) return {};
    // Integer weights over one denominator per variable. The product of
    // the denominators divides the integer count at the end.
    mpz_class denominator = 1;
    const auto count = with_budget(work_limit, detail, work_used, [&](Budget &budget) -> std::optional<mpz_class> {
        budget.charge(variables);
        Weights integers(variables);
        uint64_t limbs = 1;
        for (unsigned v = 1; v <= variables; ++v) {
            const auto &[neg, pos] = weights[v];
            if (neg == 1 && pos == 1) continue;
            const uint64_t size = mpz_size(neg.get_num_mpz_t()) + mpz_size(pos.get_num_mpz_t())
                                + mpz_size(neg.get_den_mpz_t()) + mpz_size(pos.get_den_mpz_t());
            // Bound scaling, the growing denominator and subsequent products.
            if (size > 65536 || limbs + size > 65536) return {};
            limbs += size;
            budget.charge(limbs * size);
            mpz_class common;
            mpz_lcm(common.get_mpz_t(), neg.get_den_mpz_t(), pos.get_den_mpz_t());
            integers.set(v, pos.get_num() * (common / pos.get_den()), neg.get_num() * (common / neg.get_den()));
            integers.weighted[v] = 1;
            denominator *= common;
        }

        for (const auto &row : clauses) {
            budget.charge(1 + row.size());
            for (int l : row)
                if (!l || l < -int(variables) || l > int(variables)) return {};
        }
        const Formula formula{variables, clauses};
        // As for count_cnf: the rewrite keeps every model and every variable.
        if (auto compact = compress_and_tables(clauses, budget)) {
            budget.charge();
            std::string first;
            if (auto result = count_weighted_formula({variables, *compact}, integers, budget, first, unsatisfiable)) {
                detail = "compressed truth tables, " + first;
                return result;
            }
        }
        budget.charge();
        if (auto result = count_weighted_formula(formula, integers, budget, detail, unsatisfiable)) return result;
        // As for count_cnf: a unit on a gate output can obscure the definition.
        if (variables <= 20000 && clauses.size() <= 100000 &&
            std::any_of(clauses.begin(), clauses.end(), [](const Clause &c) { return c.size() == 1; })) {
            budget.charge();
            std::string conditioned;
            if (auto result = count_conditioned(formula, budget, conditioned, {}, &integers)) {
                detail = conditioned;
                return result;
            }
            detail += " || " + conditioned;
        }
        return {};
    });
    if (!count) return {};
    mpq_class result(*count, denominator);
    result.canonicalize();
    return result;
}

std::optional<mpz_class> count_cnf(unsigned variables, const Clauses &clauses, uint64_t work_limit,
                                   std::string &detail, const Projection *visible, uint64_t *work_used) {
    return with_budget(work_limit, detail, work_used, [&](Budget &budget) {
        return count_cnf(variables, clauses, budget, detail, visible);
    });
}

} // namespace GanakInt::circuit
