// SPDX-License-Identifier: MIT
#pragma once

#include "problem.hpp"
#include "../circuit/formula.hpp"

#include <variant>

namespace GanakInt::finite_domain {

// Most subproblems fit in a word. Promote the subtotal that overflows to
// GMP while keeping other branches and memo entries in the same search.
class Subtotal {
    std::variant<Word, mpz_class> value;

  public:
    Subtotal(Word v = 0) : value(v) {}

    mpz_class integer() const {
        if (const auto *v = std::get_if<Word>(&value))
            return circuit::integer(*v);
        return std::get<mpz_class>(value);
    }

    bool zero() const {
        if (const auto *v = std::get_if<Word>(&value))
            return !*v;
        return std::get<mpz_class>(value) == 0;
    }

    void add(const Subtotal &term, unsigned copies = 1) {
        if (!copies)
            return;
        const auto *part = std::get_if<Word>(&term.value);
        if (auto *small = std::get_if<Word>(&value); small && part) {
            const Word room = ~Word(0) - *small;
            if (copies == 1 ? *part <= room : *part <= room / copies) {
                *small += *part * copies;
                return;
            }
        }
        // Materialize the GMP expression before replacing either operand.
        value = mpz_class(integer() + term.integer() * copies);
    }

    void multiply(const Subtotal &factor) {
        const auto *b = std::get_if<Word>(&factor.value);
        if (auto *a = std::get_if<Word>(&value); a && b && (!*b || *a <= ~Word(0) / *b)) {
            *a *= *b;
            return;
        }
        value = mpz_class(integer() * factor.integer());
    }
};

} // namespace GanakInt::finite_domain
