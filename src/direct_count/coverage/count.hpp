// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/formula.hpp"
#include <array>
#include <gmpxx.h>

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

// Weighted selector covers: blocks of private variables whose optional
// selectors must cover shared rows, with a rational weight on any literal.
// The work counts operations on eight residues; the default is about what
// one hour allows.
namespace weighted {
constexpr uint64_t default_work = 1'000'000'000'000ULL;
using Weights = std::vector<std::array<mpq_class, 2>>; // per variable 1..n: false, true
struct Answer {
    mpq_class total;
    bool feasible;
};
// `portable` forces the plain C++ arithmetic where a vector unit exists.
std::optional<Answer> count(unsigned variables, const circuit::Clauses &clauses, const Weights &weights,
                            circuit::Budget &budget, std::string &detail, bool portable = false);
} // namespace weighted
} // namespace GanakInt::coverage
