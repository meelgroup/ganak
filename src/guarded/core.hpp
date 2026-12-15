#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <sstream>
#include <vector>
#include <gmpxx.h>

// Bounded exact counter for labeled copies of a common support histogram.
// GCC or Clang on a platform supporting 128-bit unsigned arithmetic.
namespace GanakInt::guarded {
using Mask = __uint128_t;
using U = uint64_t;
using I = uint32_t;
using Hist = std::map<Mask, U>;
struct Unsupported : std::runtime_error {
    using std::runtime_error::runtime_error;
};
inline void need(bool ok, const char *why) {
    if (!ok)
        throw Unsupported(why);
}
inline unsigned pc(Mask x) { return std::popcount(U(x)) + std::popcount(U(x >> 64)); }
inline unsigned first(Mask x) { return U(x) ? std::countr_zero(U(x)) : 64 + std::countr_zero(U(x >> 64)); }
inline Mask ones(unsigned r) { return r == 128 ? ~Mask(0) : (Mask(1) << r) - 1; }
inline mpz_class as_mpz(Mask x) {
    mpz_class r;
    uint64_t w[2]{U(x), U(x >> 64)};
    mpz_import(r.get_mpz_t(), 2, -1, sizeof(U), 0, 0, w);
    return r;
}
struct Clock {
    std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    double limit;
    double elapsed() const {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    }
    void check() const { need(elapsed() < limit, "wall budget"); }
};
struct Input {
    unsigned k, r;
    Hist h;
};
inline U choose(unsigned n, unsigned j) {
    if (n < j)
        return 0;
    U ans = 1;
    for (unsigned i = 1; i <= j; i++)
        ans = ans * (n + 1 - i) / i;
    return ans;
}
} // namespace GanakInt::guarded
