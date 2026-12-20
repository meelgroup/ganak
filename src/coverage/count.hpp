// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/count.hpp"

namespace GanakInt::coverage {
constexpr unsigned max_variables = 8192;
constexpr unsigned max_clauses = 150000;
constexpr uint64_t default_work = 36'000'000'000ULL;

// Count all labelled Boolean models or decline. Each retry shares the same
// deterministic allowance. Report work even when declining the input.
// Input literals are signed, one-based DIMACS IDs.
std::optional<mpz_class> count(unsigned variables, const circuit::Clauses &clauses, uint64_t work,
                               std::string &method, uint64_t *work_used = nullptr);
} // namespace GanakInt::coverage
