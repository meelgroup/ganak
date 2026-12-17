// SPDX-License-Identifier: MIT
#include "count.hpp"

#include "methods.hpp"
#include "simplify.hpp"

#include <new>

namespace GanakInt::circuit {

std::optional<mpz_class> count_cnf(unsigned variables, const Clauses &clauses, uint64_t work_limit,
                                   std::string &detail) {
    Budget budget(work_limit);
    try {
        auto simplified = simplify({variables, clauses}, budget);
        if (simplified.unsatisfiable) {
            detail = "unsatisfiable by propagation";
            return mpz_class(0);
        }
        unsigned unused = 0;
        auto parts = components(simplified.formula, unused);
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
            detail += (detail.empty() ? "" : " | ") + method;
            if (!count) {
                detail += " | work " + std::to_string(budget.used());
                return {};
            }
            total *= *count;
            if (total == 0)
                break;
        }
        detail += " | components " + std::to_string(parts.size()) + " | work " + std::to_string(budget.used());
        return total;
    } catch (const OutOfBudget &) {
        detail += " | out of budget, work " + std::to_string(budget.used());
    } catch (const std::bad_alloc &) {
        detail += " | out of memory";
    }
    return {};
}

} // namespace GanakInt::circuit
