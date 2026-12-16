// SPDX-License-Identifier: MIT
#pragma once
#include "bit_sets.hpp"
#include <algorithm>
#include <bitset>

namespace Structural::bits {

// Find a per-variable change of polarity that gives each clause exactly
// 'wanted' positive literals. Parity is a necessary filter. A full scan is
// the certificate. If the bounded search misses an orientation, decline.
using Orientation = std::bitset<513>;
inline Orientation orient(int n, const Clauses& clauses, unsigned arity, unsigned wanted, Budget time) {
    if (n <= 0 || n >= int(Orientation{}.size()) || wanted > arity) throw Stop{};
    unsigned steps = 0;
    bool direct = true;
    for (const auto& c : clauses) {
        if (!(++steps & 4095)) time.check();
        if (c.size() != arity) throw Stop{};
        unsigned positive = 0;
        for (size_t i = 0; i < c.size(); ++i) {
            if (!c[i] || c[i] > n || c[i] < -n) throw Stop{};
            for (size_t j = 0; j < i; ++j)
                if (std::abs(c[i]) == std::abs(c[j])) throw Stop{};
            positive += c[i] > 0;
        }
        direct &= positive == wanted;
    }
    if (direct) return {};
    std::vector<Orientation> basis(n);
    int free = n;
    for (const auto& c : clauses) {
        if (!(++steps & 4095)) time.check();
        Orientation row;
        row[n] = wanted & 1;
        for (int x : c) {
            row.set(std::abs(x) - 1);
            if (x > 0) row.flip(n);
        }
        for (int j = 0; j < n; ++j)
            if (row[j]) {
                if (!basis[j][j]) {
                    basis[j] = row;
                    --free;
                    row.reset();
                    break;
                }
                row ^= basis[j];
            }
        if (row[n]) throw Stop{};
    }
    for (int seed = 0; seed < (1 << std::min(free, 12)); ++seed) {
        time.check();
        Orientation flip;
        flip.set(n);
        int choices = seed;
        for (int j = n - 1; j >= 0; --j) {
            if (basis[j][j])
                flip[j] = (basis[j] & flip).count() & 1;
            else {
                flip[j] = choices & 1;
                choices >>= 1;
            }
        }
        bool valid = true;
        for (const auto& c : clauses) {
            if (!(++steps & 4095)) time.check();
            unsigned positive = 0;
            for (int x : c) positive += (x > 0) != flip[std::abs(x) - 1];
            if (positive != wanted) {
                valid = false;
                break;
            }
        }
        if (valid) return flip;
    }
    throw Stop{};
}
} // namespace Structural::bits
