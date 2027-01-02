// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/formula.hpp"

namespace GanakInt::coverage {
constexpr unsigned max_variables = 8192;
constexpr unsigned max_clauses = 150000;
constexpr uint64_t default_work = 36'000'000'000ULL;

// Count all labelled Boolean models or decline. Each retry shares the same
// deterministic allowance. Input literals are signed, one-based DIMACS IDs.
// The shared form propagates circuit::OutOfBudget to the caller.
std::optional<mpz_class> count(unsigned variables, const circuit::Clauses &clauses,
                               circuit::Budget &budget, std::string &method);

// Standalone calls report work on both a count and a decline.
std::optional<mpz_class> count(unsigned variables, const circuit::Clauses &clauses, uint64_t work,
                               std::string &method, uint64_t *work_used = nullptr);
// Unweighted projected models of verified optional-selector blocks.
std::optional<mpz_class> project_selectors(unsigned variables, const circuit::Clauses &clauses,
                                          const circuit::Projection &visible, uint64_t work,
                                          std::string &method, uint64_t *work_used);
} // namespace GanakInt::coverage
