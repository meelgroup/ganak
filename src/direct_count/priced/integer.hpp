// SPDX-License-Identifier: MIT
#pragma once
#include "count.hpp"

namespace GanakInt::priced::integer {
using circuit::Budget;

struct Unsupported {};
inline void require(bool condition) {
    if (!condition)
        throw Unsupported{};
}

// Use mathematical bit counts and fixed 64-bit units even on a different
// GMP build. In particular no plan depends on sizeof(mp_limb_t).
inline uint64_t bits(const mpz_class &v) { return mpz_sizeinbase(v.get_mpz_t(), 2); }
inline uint64_t words(uint64_t length) { return (length + 63) / 64; }

struct Gaussian {
    mpz_class real, imag;

    bool operator==(const Gaussian &) const = default;
    uint64_t length() const { return std::max(bits(real), bits(imag)); }
    void add(const Gaussian &b) {
        real += b.real;
        imag += b.imag;
    }

    void multiply(const Gaussian &b) {
        if (b.imag == 0) {
            if (b.real != 1) {
                real *= b.real;
                imag *= b.real;
            }
        } else {
            mpz_class r = real * b.real - imag * b.imag;
            imag = real * b.imag + imag * b.real;
            real.swap(r);
        }
    }
};

inline void pay_product(Gaussian &a, const Gaussian &b, Budget &budget) {
    budget.charge(1 + 4 * words(a.length()) * words(b.length()));
    a.multiply(b);
}

struct Factor {
    circuit::Clause vars;
    std::array<Gaussian, 2> prices;
};

// Distinct, nonempty parity supports (or one scalar) on independent
// visible bits. Recognition or planning failure throws Unsupported.
Gaussian sum_cliques(unsigned n, const std::vector<Factor> &factors, Budget &structure,
                     Budget &arithmetic, std::string &detail);
} // namespace GanakInt::priced::integer
