// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/formula.hpp"

namespace GanakInt::control {
// Exact, unweighted, all variables counted. Decline on unsupported
// structure or exhausted resources. The budget includes failed work.
std::optional<mpz_class> count(unsigned n, const circuit::Clauses &clauses, circuit::Budget &budget,
                               std::string &detail);

// How promising it is to branch on each variable: those that guard the uses of
// wide AND gates. Empty without such gates.
std::vector<unsigned> guards(unsigned n, const circuit::Clauses &clauses, circuit::Budget &budget);

// A trusted enumerator must return exactly the distinct, extendible
// signed assignments to the given variables, in coordinate order, or
// nullopt. The count still includes the full multiplicity of each.
using Enumerator = std::optional<circuit::Clauses> (*)(const circuit::Formula &, const circuit::Clause &,
                                                       circuit::Budget &);
std::optional<mpz_class> count_with_patterns(unsigned n, const circuit::Clauses &clauses,
                                             circuit::Budget &budget, std::string &detail,
                                             Enumerator enumerate);

// A prefix counter receives the expanded CNF and its fresh indicator IDs.
// Substituted gates are unused indices, each with a unique original value.
using PrefixCounter = std::optional<mpz_class> (*)(const circuit::Formula &, const circuit::Clause &,
                                                   unsigned, circuit::Budget &, std::string &);
std::optional<mpz_class> extend(unsigned n, const circuit::Clauses &rows, circuit::Budget &budget,
                                std::string &detail, PrefixCounter counter);
} // namespace GanakInt::control
