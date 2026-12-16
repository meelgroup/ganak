// SPDX-License-Identifier: MIT
#pragma once
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <vector>

namespace Structural::truth {
// Bit i denotes assignment base+i. Base is a multiple of 64. Smaller
// supports use just the low 2^k bits, including bit zero when k is zero.
using Word = std::uint64_t;
inline constexpr unsigned inputs_per_word = 6;
inline constexpr Word valid(unsigned k) {
    return k >= inputs_per_word ? ~Word(0) : (Word(1) << (1u << k)) - 1;
}
inline constexpr Word variable(unsigned column, Word base = 0) {
    constexpr Word masks[] = {0xaaaaaaaaaaaaaaaaULL, 0xccccccccccccccccULL, 0xf0f0f0f0f0f0f0f0ULL,
                              0xff00ff00ff00ff00ULL, 0xffff0000ffff0000ULL, 0xffffffff00000000ULL};
    return column < inputs_per_word ? masks[column] : Word(0) - ((base >> column) & 1);
}

// Here the signed literal IDs are dense one-based column numbers.
inline Word clause(const std::vector<int>& terms, Word base) {
    Word sat = 0;
    for (int x : terms) {
        const Word value = variable(std::abs(x) - 1, base);
        sat |= x < 0 ? ~value : value;
    }
    return sat;
}

// On up to six distinct input variables, intersect the clauses incident
// on a signed output. A row is a function precisely when the two cofactors
// are disjoint AND cover the support. A caller consuming clauses must
// reject an out-of-scope row. A caller substituting into every use may
// leave it as a side constraint. Input clauses are normalized.
template <class Id> struct Cofactors {
    const int output;
    const std::vector<Id>& inputs;
    const Word full;
    Word when_false, when_true;

    Cofactors(int y, const std::vector<Id>& args)
        : output(y), inputs(args), full(valid(unsigned(args.size()))), when_false(full),
          when_true(full) {}

    bool include(const std::vector<int>& c) {
        if (inputs.size() > inputs_per_word || c.size() > inputs.size() + 1) return false;
        int pivot = 0;
        Word sat = 0;
        for (int x : c) {
            if (x == output || x == -output) {
                pivot = x;
                continue;
            }
            auto pos = std::find(inputs.begin(), inputs.end(), Id(std::abs(x)));
            if (pos == inputs.end()) return false;
            const Word v = variable(unsigned(pos - inputs.begin()));
            sat |= x < 0 ? ~v : v;
        }
        if (!pivot) return false;
        (pivot == output ? when_false : when_true) &= sat;
        return true;
    }
    bool functional() const { return (when_false ^ when_true) == full; }
};
} // namespace Structural::truth
