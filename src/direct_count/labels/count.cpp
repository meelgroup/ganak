// SPDX-License-Identifier: MIT
#include "anchored.hpp"
#include "comparisons.hpp"
#include "decode.hpp"
#include "histogram.hpp"
#include "orbits.hpp"
#include "../circuit/simplify.hpp"

namespace GanakInt::labels {

std::optional<mpz_class> count_decoded(const Problem &p, circuit::Budget &budget, std::string &detail) {
    if (auto z = orbits::run(p, budget, detail)) return z;
    if (auto z = anchor::run(p, budget, detail)) return z;
    return histogram(p, budget, detail);
}

std::optional<mpz_class> count(unsigned n, const circuit::Clauses &rows, circuit::Budget &budget,
                               std::string &detail) {
    if (auto z = count_raw(n, rows, budget, detail)) return z;
    // A copy in just one exclusion can hide both grid and bit layouts.
    // Keep unit eligibility lists intact and certify the entire layout
    // again after substitution. Each removed bit has one extension.
    auto compact = circuit::coalesce_aliases(n, rows, budget);
    if (!compact) return comparisons::count(n, rows, budget, detail);
    auto z = count_raw(compact->n, compact->clauses, budget, detail);
    if (!z) z = comparisons::count(compact->n, compact->clauses, budget, detail);
    if (z) detail += " aliases=" + std::to_string(n - compact->n);
    return z;
}

} // namespace GanakInt::labels
