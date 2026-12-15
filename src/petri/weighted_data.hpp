// SPDX-License-Identifier: MIT
#pragma once
#include "instance.hpp"

namespace Petri {

// Every assignment picks exactly one of each pair of literal weights,
// including cells outside a row's required subset. Extract the common
// rational scale once. All subsequent arithmetic is over signed integers.
struct Weights {
    std::vector<std::array<mpz_class, 2>> w;
    std::vector<bool> special; // row has a pair of unequal weights
    mpq_class scale = 1;
    size_t total_bits = 0, column_bits = 0;

    static size_t width(const mpz_class& v) {
        return mpz_sizeinbase(v.get_mpz_t(), 2);
    }

    explicit Weights(const Instance& in) {
        using GanakInt::setcover::check;
        const auto& p = in.p;
        check(p.n >= 1 && p.n <= 512 && p.q >= 1 && p.q <= 64);
        check(in.weights.size() == size_t(p.n * p.q));
        w.resize(in.weights.size());
        special.resize(p.n);
        for (int j = 0; j < p.q; ++j) {
            size_t column = 0;
            for (int u = 0; u < p.n; ++u) {
                const int k = u * p.q + j;
                const auto& z = in.weights[k];
                for (const auto& a : z)
                    check(a.get_den() > 0 && width(a.get_num()) <= 4096
                          && width(a.get_den()) <= 4096);
                if (z[0] == 1 && z[1] == 1) {
                    w[k] = {1,1};
                    column += 2;
                    continue;
                }
                mpz_class d, common;
                mpz_lcm(d.get_mpz_t(), z[0].get_den_mpz_t(), z[1].get_den_mpz_t());
                for (int h = 0; h < 2; ++h)
                    w[k][h] = z[h].get_num() * (d / z[h].get_den());
                mpz_gcd(common.get_mpz_t(), w[k][0].get_mpz_t(), w[k][1].get_mpz_t());
                if (common == 0) { scale = 0; return; }
                if (common != 1 || d != 1) {
                    mpq_class factor(common, d);
                    factor.canonicalize();
                    scale *= factor;
                    check(width(scale.get_num()) + width(scale.get_den()) <= 262144);
                    w[k][0] /= common;
                    w[k][1] /= common;
                }
                // A constant negative pair is also nontrivial. Retain the
                // row to apply one negative factor for each such cell.
                if (w[k][0] != 1 || w[k][1] != 1) special[u] = true;
                column += std::max(width(w[k][0]), width(w[k][1])) + 1;
            }
            column_bits = std::max(column_bits, column);
            total_bits += column;
            check(total_bits <= 131072);
        }
    }
};
}
