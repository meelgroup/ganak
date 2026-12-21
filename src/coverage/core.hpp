// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/formula.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <gmpxx.h>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Bounded exact counter for labeled copies of a common support histogram.
// GCC or Clang on a platform supporting 128-bit unsigned arithmetic.
namespace GanakInt::coverage {
using Mask = __uint128_t;
using Histogram = std::map<Mask, uint64_t>;
struct Unsupported : std::runtime_error {
    using std::runtime_error::runtime_error;
};
inline void need(bool ok, const char *why) {
    if (!ok)
        throw Unsupported(why);
}
inline unsigned population(Mask x) { return std::popcount(uint64_t(x)) + std::popcount(uint64_t(x >> 64)); }
inline unsigned first(Mask x) {
    return uint64_t(x) ? std::countr_zero(uint64_t(x)) : 64 + std::countr_zero(uint64_t(x >> 64));
}
inline Mask ones(unsigned r) { return r == 128 ? ~Mask(0) : (Mask(1) << r) - 1; }
inline mpz_class as_mpz(Mask x) {
    mpz_class r;
    uint64_t w[2]{uint64_t(x), uint64_t(x >> 64)};
    mpz_import(r.get_mpz_t(), 2, -1, sizeof(uint64_t), 0, 0, w);
    return r;
}
using circuit::Budget;
inline constexpr unsigned max_selector_rows = 126, max_fragment_rows = 60;
inline constexpr unsigned max_private_variables = 24, max_cut_variables = 18;

inline uint64_t factorial(unsigned k) {
    uint64_t f = 1;
    for (unsigned i = 2; i <= k; ++i)
        f *= i;
    return f;
}
inline mpz_class power(uint64_t a, unsigned k) {
    mpz_class z = as_mpz(a);
    mpz_pow_ui(z.get_mpz_t(), z.get_mpz_t(), k);
    return z;
}
inline uint64_t choose(unsigned n, unsigned j) {
    if (n < j)
        return 0;
    uint64_t ans = 1;
    for (unsigned i = 1; i <= j; i++)
        ans = ans * (n + 1 - i) / i;
    return ans;
}
} // namespace GanakInt::coverage
