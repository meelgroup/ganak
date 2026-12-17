// SPDX-License-Identifier: MIT
#pragma once

#include <chrono>
#include <cstdint>
#include <gmpxx.h>
#include <optional>
#include <string>
#include <vector>

namespace GanakInt::color {
struct Coloring;
}

namespace GanakInt::finite_domain {

using Clauses = std::vector<std::vector<int>>;
using Deadline = std::chrono::steady_clock::time_point;
using Result = std::optional<mpz_class>;

constexpr unsigned max_input_variables = 32768;
constexpr unsigned max_input_clauses = 1000000;
constexpr unsigned max_input_literals = 3000000;
constexpr unsigned max_clause_width = 128;

// Every Boolean variable, including unconstrained ones, contributes to the
// count. Literals are signed and one-based. Declining leaves the input intact.
Result count_cnf(unsigned variables, Clauses clauses, Deadline deadline, std::string &detail);

// The coloring decoder has already proved that Boolean assignments
// correspond bijectively to labelled colorings of this graph.
Result count_coloring(const color::Coloring &coloring, std::optional<uint64_t> node_limit);

} // namespace GanakInt::finite_domain
