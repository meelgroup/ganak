// SPDX-License-Identifier: MIT
#pragma once

#include "formula.hpp"
#include <array>

namespace GanakInt::circuit {

// A signed clause forbids one point on its sorted unsigned support.
// Duplicate literals name the same coordinate, and tautologies forbid
// nothing. The support may contain sparse, arbitrarily numbered IDs.
constexpr unsigned max_point_width = 16;
inline std::optional<unsigned> forbidden_point(Clause &scope) {
    if (scope.size() > max_point_width)
        return {};
    std::sort(scope.begin(), scope.end(), [](int a, int b) { return var_of(a) < var_of(b); });
    unsigned width = 0, point = 0;
    for (int l : scope) {
        if (width && scope[width - 1] == var_of(l)) {
            if (bool(point & (1u << (width - 1))) != (l < 0))
                return {};
            continue;
        }
        point |= unsigned(l < 0) << width;
        scope[width++] = var_of(l);
    }
    scope.resize(width);
    return point;
}

// Bit r of a k-input table is the output when input j has value bit j of r.
using Table = std::vector<uint64_t>;
constexpr int max_table_inputs = 10;
constexpr size_t table_words(size_t k) { return k <= 6 ? 1 : size_t(1) << (k - 6); }
inline bool table_bit(const Table &t, uint64_t row) { return t[row >> 6] >> (row & 63) & 1; }

inline Clause inputs_of(const Clauses &clauses, int v, const std::vector<uint32_t> &ids) {
    Clause in;
    for (uint32_t i : ids)
        for (int l : clauses[i])
            if (var_of(l) != v)
                in.push_back(var_of(l));
    std::sort(in.begin(), in.end());
    in.erase(std::unique(in.begin(), in.end()), in.end());
    return in;
}

struct FunctionTable {
    Clause inputs;
    Table values;
};

// A total definition must admit exactly one value of v at every input
// row. Both gate extraction and removal of unused outputs use this proof.
inline std::optional<FunctionTable> table_definition(const Clauses &clauses, int v,
                                                      const std::vector<uint32_t> &ids, Budget &budget) {
    bool positive = false, negative = false;
    for (uint32_t i : ids)
        for (int l : clauses[i]) {
            positive |= l == v;
            negative |= l == -v;
        }
    if (!positive || !negative)
        return {};
    auto inputs = inputs_of(clauses, v, ids);
    const size_t k = inputs.size();
    if (k > max_table_inputs)
        return {};

    // Column j has a one on every row where input j is true. Every
    // smaller table is a prefix of the same columns.
    using Mask = std::array<uint64_t, table_words(max_table_inputs)>;
    static constexpr auto columns = [] {
        std::array<Mask, max_table_inputs> result{};
        for (unsigned j = 0; j < max_table_inputs; ++j)
            for (unsigned r = 0; r < (1u << max_table_inputs); ++r)
                if (r & (1u << j))
                    result[j][r >> 6] |= uint64_t(1) << (r & 63);
        return result;
    }();

    const size_t words = table_words(k);
    budget.charge(ids.size() * words * (k + 1));
    Mask off, on, satisfied;
    std::fill_n(off.begin(), words, ~uint64_t(0));
    std::fill_n(on.begin(), words, ~uint64_t(0));
    for (uint32_t i : ids) {
        std::fill_n(satisfied.begin(), words, 0);
        bool has_pos = false, has_neg = false;
        for (int l : clauses[i]) {
            if (var_of(l) == v) {
                (l > 0 ? has_pos : has_neg) = true;
                continue;
            }
            const auto j = std::lower_bound(inputs.begin(), inputs.end(), var_of(l)) - inputs.begin();
            for (size_t w = 0; w < words; ++w)
                satisfied[w] |= l > 0 ? columns[j][w] : ~columns[j][w];
        }
        for (size_t w = 0; w < words; ++w) {
            if (!has_neg)
                off[w] &= satisfied[w];
            if (!has_pos)
                on[w] &= satisfied[w];
        }
    }
    const auto tail = k >= 6 ? ~uint64_t(0) : (uint64_t(1) << (1u << k)) - 1;
    off[words - 1] &= tail;
    on[words - 1] &= tail;
    for (size_t w = 0; w < words; ++w)
        if ((off[w] ^ on[w]) != (w + 1 == words ? tail : ~uint64_t(0)))
            return {};
    return FunctionTable{std::move(inputs), Table(on.begin(), on.begin() + words)};
}

} // namespace GanakInt::circuit
