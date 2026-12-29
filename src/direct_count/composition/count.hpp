// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include "../control/count.hpp"
#include <functional>

namespace GanakInt::composition {

inline constexpr uint64_t default_work = 300'000'000;

// Also respect the remaining allowances of the individual methods. A
// disabled counter must stay disabled inside components and retries.
struct Limits {
    uint64_t finite, circuit, coverage, relations;
    uint64_t labels = 0, control = 0, elimination = 0;
    control::Enumerator enumerate = nullptr;
    bool enabled() const {
        return finite || circuit || coverage || relations || labels || control || elimination;
    }
};

struct Remainder {
    circuit::Formula formula;
    mpz_class multiplier = 1;
    unsigned completed = 0;
    // On a whole-input decline, the remaining budget for the original
    // circuit after both the root trial and component retries.
    uint64_t circuit_left = 0;
};

using Report = std::function<void(const char *, bool, const std::string &, uint64_t)>;

// Pass only the remaining per-method allowances into composition.
std::optional<mpz_class> count_whole(unsigned n, const circuit::Clauses &rows, Limits limits,
                                     circuit::Budget &budget, Remainder &partial, const Report &report);

// Ordinary unweighted CNFs only. If some independent factors were
// discharged, a decline may return a smaller equivalent counting problem:
// #input = multiplier * #formula. Never publish a partial bridge result.
std::optional<mpz_class> count(unsigned n, const circuit::Clauses &rows, Limits limits,
                               circuit::Budget &budget, std::string &detail, Remainder *partial = nullptr);

} // namespace GanakInt::composition
