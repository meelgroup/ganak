// SPDX-License-Identifier: MIT
#pragma once
#include "api.hpp"
#include <array>
#include <bit>
#include <cstdlib>
#include <utility>
#include <cstdint>
#include <limits>

// Common primitives for exact searches on small finite universes. All
// indices have been range-checked by the individual relation compiler.
namespace Structural::bits {
using Word = std::uint64_t;
struct Stop {};
struct Budget {
    Deadline end;
    void check() const {
        if (std::chrono::steady_clock::now() >= end) throw Stop{};
    }
};

inline Word bit(int i) {
    return Word(1) << (i % 64);
}
inline void checked_add(Word& total, Word value) {
    if (value > std::numeric_limits<Word>::max() - total) throw Stop{};
    total += value;
}

// Do not assume a GMP unsigned long has the size of the machine mask.
template <class Integer> inline mpz_class as_integer(Integer value) {
    static_assert(Integer(-1) > Integer(0), "unsigned input required");
    mpz_class z;
    mpz_import(z.get_mpz_t(), 1, 1, sizeof(value), 0, 0, &value);
    return z;
}

template <int W> struct Set {
    std::array<Word, W> data{};
    void add(int v) { data[v / 64] |= bit(v); }
    void erase(int v) { data[v / 64] &= ~bit(v); }
    bool has(int v) const { return (data[v / 64] & bit(v)) != 0; }
    int size() const {
        int count = 0;
        for (auto v : data) count += std::popcount(v);
        return count;
    }
    int first() const {
        for (int i = 0; i < W; ++i)
            if (data[i]) return 64 * i + std::countr_zero(data[i]);
        return W * 64;
    }
    bool any() const {
        Word u = 0;
        for (auto v : data) u |= v;
        return u != 0;
    }
    explicit operator bool() const { return any(); }
    int take() {
        int v = first();
        erase(v);
        return v;
    } // requires any()
    Set& operator|=(const Set& rhs) {
        for (int i = 0; i < W; ++i) data[i] |= rhs.data[i];
        return *this;
    }
    Set operator|(Set b) const {
        b |= *this;
        return b;
    }
    Set operator&(Set b) const {
        for (int i = 0; i < W; ++i) b.data[i] &= data[i];
        return b;
    }
    Set operator-(Set b) const {
        for (int i = 0; i < W; ++i) b.data[i] = data[i] & ~b.data[i];
        return b;
    }
    bool operator==(const Set&) const = default;
};

// Some counters branch on every variable in their universe. Unmentioned
// variables need no search. Their exact multiplicity is paid once, including
// when the count must grow beyond one machine word.
template <class Count> Result on_support(unsigned n, const Clauses& clauses, Budget time, Count count) {
    time.check();
    std::vector<unsigned> label(n + 1);
    size_t visited = 0;
    for (const auto& c : clauses) {
        if (!(++visited & 4095)) time.check();
        for (int x : c) {
            if (!x || x < -int(n) || x > int(n)) throw Stop{};
            label[std::abs(x)] = 1;
        }
    }
    unsigned live = 0;
    for (auto& index : label)
        if (index) index = ++live;
    Result result;
    if (live == n) {
        result = count(n, clauses);
    } else {
        Clauses reduced;
        reduced.reserve(clauses.size());
        for (auto row : clauses) {
            if (!(++visited & 4095)) time.check();
            for (int& x : row) x = (x < 0 ? -1 : 1) * int(label[std::abs(x)]);
            reduced.emplace_back(std::move(row));
        }
        result = count(live, reduced);
        if (result) *result <<= n - live;
    }
    time.check();
    return result;
}
} // namespace Structural::bits
