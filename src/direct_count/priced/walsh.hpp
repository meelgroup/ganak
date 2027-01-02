// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdlib>
#include <iterator>
#include <numeric>
#include <utility>

namespace GanakInt::priced::walsh {
using Row = std::vector<unsigned>;
struct Decline {};
inline void check(bool valid) {
    if (!valid) throw Decline{};
}

// Every variable is summed over both values. In the Walsh expansion of
// the product, a tuple of frequencies survives precisely when each bit
// occurs an even number of times across the selected local characters.
class Expansion {
    circuit::Budget &work;
    static constexpr unsigned max_slots = 3072;
    static constexpr unsigned max_free = 1024;
    struct Pivot {
        Row bits;
        mpz_class origin;
    };
    std::vector<Pivot> pivots;
    std::vector<uint8_t> phase;
    std::vector<Row> columns;
    uint64_t stored = 0;
    int power;

    // Sparse elimination of the original bit positions. The origin
    // tracks the surviving frequency slots modulo the period span.
    void reduce(Row &v, mpz_class &origin) {
        Row scratch;
        while (!v.empty()) {
            auto &p = pivots[v.back()];
            if (p.bits.empty()) break;
            work.charge(v.size() + p.bits.size() + 1 + columns.size() / 64);
            scratch.clear();
            std::set_symmetric_difference(v.begin(), v.end(), p.bits.begin(), p.bits.end(),
                                          std::back_inserter(scratch));
            v.swap(scratch);
            origin ^= p.origin;
        }
    }

    bool insert(Row &v, mpz_class &origin) {
        reduce(v, origin);
        if (v.empty()) return false;
        stored += v.size();
        check(stored <= 8'000'000);
        unsigned i = v.back();
        pivots[i] = {std::move(v), std::move(origin)};
        return true;
    }

    struct Local {
        std::array<unsigned, 8> rows{};
        bool insert(unsigned mask) {
            while (mask) {
                unsigned &p = rows[std::bit_width(mask) - 1];
                if (!p) {
                    p = mask;
                    return true;
                }
                mask ^= p;
            }
            return false;
        }
    };

public:
    struct Factor {
        unsigned offset, size;
        std::vector<mpz_class> values;
    };
    std::vector<Factor> factors;
    std::vector<mpz_class> basis;
    mpz_class particular = 0, scalar = 1;

    Expansion(unsigned bound, unsigned active, circuit::Budget &b)
        : work(b), pivots(bound + 1), phase(bound + 1), power(int(active)) {
        work.charge(2 * bound);
    }

    // vars are increasing, and table indices use bit j for vars[j].
    // Restrict to at most eight axes per original factor.
    void add(const Row &vars, std::vector<mpz_class> table, uint64_t length) {
        unsigned n = unsigned(vars.size());
        check(n <= 8 && table.size() == (1u << n));
        check(std::is_sorted(vars.begin(), vars.end()) && std::adjacent_find(vars.begin(), vars.end()) == vars.end());
        check(vars.empty() || (vars.front() > 0 && vars.back() < pivots.size()));
        const unsigned cells = unsigned(table.size());
        work.charge(cells * (1 + n * (12 + 3 * ((length + n + 63) / 64))));
        auto lift = [&](unsigned mask) {
            Row r;
            for (unsigned j = 0; j < n; ++j)
                if (mask >> j & 1u) r.push_back(vars[j]);
            return r;
        };

        // A mask perpendicular to every nonzero row is a period of
        // the Walsh coefficients. Its freely varying coordinate sums
        // to twice the indicator of one homogeneous parity equation.
        Local support, directions;
        for (unsigned i = 0; i < cells; ++i)
            if (table[i] != 0) support.insert(i);
        power -= int(n);
        for (unsigned mask = 1; mask < cells; ++mask) {
            if (std::any_of(support.rows.begin(), support.rows.end(),
                            [&](unsigned a) { return std::popcount(a & mask) & 1; })) continue;
            if (!directions.insert(mask)) continue;
            ++power;
            Row equation = lift(mask);
            mpz_class zero;
            if (insert(equation, zero)) --power;
        }

        for (unsigned bit = 1; bit < cells; bit *= 2)
            for (unsigned i = 0; i < cells; ++i)
                if (!(i & bit)) {
                    mpz_class diff = table[i] - table[i | bit];
                    table[i] += table[i | bit];
                    table[i | bit].swap(diff);
                }
        unsigned start = 0;
        while (start < cells && table[start] == 0) ++start;
        if (start == cells) {
            scalar = 0;
            return;
        }

        // Represent the remaining frequencies in an affine basis.
        // Holes in this affine hull receive their actual zero values.
        for (unsigned x : lift(start)) phase[x] ^= 1;
        Row indices{start};
        const unsigned offset = unsigned(columns.size());
        for (unsigned i = 0; i < cells; ++i) {
            unsigned mask = i ^ start;
            if (table[i] == 0 || !directions.insert(mask)) continue;
            check(columns.size() < max_slots);
            columns.push_back(lift(mask));
            unsigned size = unsigned(indices.size());
            for (unsigned j = 0; j < size; ++j)
                indices.push_back(indices[j] ^ mask);
        }
        if (indices.size() == 1) {
            work.charge(1 + ((mpz_sizeinbase(scalar.get_mpz_t(), 2) + 63) / 64) * ((length + n + 63) / 64));
            scalar *= table[start];
            return;
        }
        auto &f = factors.emplace_back(Factor{offset, unsigned(columns.size()) - offset, {}});
        for (unsigned idx : indices)
            f.values.push_back(std::move(table[idx]));
    }

    // Once all periods have entered the sparse basis, solve the
    // frequency incidence equations modulo those periods. Each
    // dependency gives one independent free bit. An inconsistent
    // phase implies exact cancellation.
    void solve() {
        work.charge(phase.size() + columns.size() * (1 + (columns.size() + 63) / 64));
        for (unsigned j = 0; j < columns.size(); ++j) {
            mpz_class origin;
            mpz_setbit(origin.get_mpz_t(), j);
            if (!insert(columns[j], origin)) {
                check(basis.size() < max_free);
                basis.push_back(std::move(origin));
            }
        }
        Row target;
        for (unsigned v = 1; v < phase.size(); ++v)
            if (phase[v]) target.push_back(v);
        reduce(target, particular);
        if (!target.empty()) scalar = 0;
    }

    // Replacing one basis vector by its XOR with another preserves
    // the solution set. Prefer exchanges that reduce total incidence.
    void sparsify() {
        const auto size = basis.size();
        uint64_t words = (columns.size() + 63) / 64;
        std::vector<unsigned> costs(size);
        bool changed;
        do {
            work.charge((3 * words + 2) * size * size + (words + 1) * size);
            changed = false;
            for (unsigned i = 0; i < size; ++i)
                costs[i] = unsigned(mpz_popcount(basis[i].get_mpz_t()));
            Row order(size);
            std::iota(order.begin(), order.end(), 0);
            std::stable_sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
                return costs[a] < costs[b];
            });
            for (unsigned i : order)
                for (unsigned j = 0; j < size; ++j) {
                    if (i == j || costs[i] >= 2 * costs[j]) continue;
                    unsigned cost = unsigned(mpz_hamdist(basis[i].get_mpz_t(), basis[j].get_mpz_t()));
                    if (cost < costs[j]) {
                        basis[j] ^= basis[i];
                        costs[j] = cost;
                        changed = true;
                    }
                }
        } while (changed);
    }

    static unsigned extract(const Factor &f, const mpz_class &x) {
        unsigned result = 0;
        for (unsigned j = 0; j < f.size; ++j)
            result |= unsigned(mpz_tstbit(x.get_mpz_t(), f.offset + j)) << j;
        return result;
    }

    // The negative exponent divides out the local Walsh normalizers.
    // The original sum was integral, so no rounding is permitted.
    mpz_class finish(mpz_class sum) {
        const uint64_t a = (mpz_sizeinbase(sum.get_mpz_t(), 2) + 63) / 64;
        const uint64_t b = (mpz_sizeinbase(scalar.get_mpz_t(), 2) + 63) / 64;
        work.charge(1 + a * b + 3 * (a + b) + unsigned(std::abs(power)) / 64);
        sum *= scalar;
        if (power < 0) {
            check(mpz_divisible_2exp_p(sum.get_mpz_t(), unsigned(-power)));
            sum >>= unsigned(-power);
        } else
            sum <<= unsigned(power);
        return sum;
    }
};
} // namespace GanakInt::priced::walsh
