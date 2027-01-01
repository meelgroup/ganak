// SPDX-License-Identifier: MIT
#pragma once

#include <array>
#include <cstdint>
#include <gmpxx.h>
#include <optional>
#include <string>
#include <vector>

namespace GanakInt::circuit {

using Clause = std::vector<int>;
using Clauses = std::vector<Clause>;
using Projection = std::vector<uint8_t>; // one-based mask, zero means hidden
class Budget;
inline constexpr uint64_t default_work_limit = 3'000'000'000ULL;

// Larger inputs are declined before any work. Works for any container of
// clauses that have size(), so callers can check before converting.
template <class ClauseList> bool within_limits(unsigned variables, const ClauseList &clauses) {
    constexpr unsigned max_variables = 200000, max_clauses = 1000000;
    constexpr size_t max_literals = 4000000;
    if (variables == 0 || variables > max_variables || clauses.size() > max_clauses)
        return false;
    size_t literals = 0;
    for (const auto &clause : clauses)
        if ((literals += clause.size()) > max_literals)
            return false;
    return true;
}

// Inside another counter, charge its budget directly and propagate exhaustion.
std::optional<mpz_class> count_cnf(unsigned variables, const Clauses &clauses, Budget &budget,
                                   std::string &detail, const Projection *visible = nullptr);

// The exact model count of a CNF over the variables 1..variables, if the
// CNF is a parity system or a Boolean circuit with constraints that one of
// the methods counts within the work limit. Literals are signed and
// one-based. A null mask counts all variables, including those absent from the
// clauses. On success `detail` names the methods, on a decline the reason.
std::optional<mpz_class> count_cnf(unsigned variables, const Clauses &clauses, uint64_t work_limit,
                                   std::string &detail, const Projection *visible = nullptr,
                                   uint64_t *work_used = nullptr);

// The weighted model count of an unprojected CNF: the sum over its models
// of the product of the weights of their literals. weights[v] holds the
// weight of the literal -v and then of v; entry 0 is unused. The circuit
// methods carry the weights of the gate outputs, so a weight may sit on any
// variable. A count of zero leaves open whether there is a model, unless
// `unsatisfiable` is set.
using LiteralWeights = std::vector<std::array<mpq_class, 2>>;
std::optional<mpq_class> count_weighted(unsigned variables, const Clauses &clauses, const LiteralWeights &weights,
                                        uint64_t work_limit, std::string &detail, bool &unsatisfiable,
                                        uint64_t *work_used = nullptr);

} // namespace GanakInt::circuit
