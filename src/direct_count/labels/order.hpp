// SPDX-License-Identifier: MIT
#pragma once
#include "incidence.hpp"
#include <bit>
#include <map>

namespace GanakInt::labels::order {
using decoder::check;
using decoder::index;
using decoder::List;
using Mask = uint64_t;
inline Mask bit(unsigned i) {
    return Mask(1) << i;
}

// Unique extensions of an order ideal depend only on the remaining
// vertices. Branch on the next minimal vertex, preserving named choices.
inline mpz_class extensions(const std::vector<Mask> &pred, circuit::Budget &budget) {
    std::map<Mask, mpz_class> cache;
    auto visit = [&](auto &&self, Mask todo) -> mpz_class {
        budget.charge(1);
        if (!todo) return 1;
        if (auto it = cache.find(todo); it != cache.end()) return it->second;
        budget.charge(std::popcount(todo));
        mpz_class total = 0;
        for (Mask t = todo; t; t &= t - 1) {
            unsigned i = std::countr_zero(t);
            if (!(pred[i] & todo)) total += self(self, todo ^ bit(i));
        }
        check(cache.size() < 500000); // Each value is bounded by 63!.
        cache.emplace(todo, total);
        return total;
    };
    return visit(visit, bit(pred.size()) - 1);
}

// Two transverse partitions into exactly-one scopes define a permutation
// matrix. A strict comparison of two positions forbids an entire triangle.
// Infer a common order of columns from one triangle's distinct degrees,
// then verify every pair, including all absent and redundant exclusions.
template <class Rows> struct Reader {
    const unsigned n, q;
    const Rows &input;
    circuit::Budget &budget;
    List row, col, sign;

    void axes() {
        budget.charge(input.size() + 6 * n);
        row.assign(n, q);
        col.assign(n, q);
        sign.assign(n, 2);
        unsigned a = 0, b = 0;
        for (const auto &c : input)
            if (c.size() != 2) {
                check(c.size() == q);
                bool intersects = false;
                for (auto x : c)
                    if (row[index(x, n) / 2] == 0) intersects = true;
                unsigned i = intersects ? b++ : a++;
                check(i < q);
                for (auto x : c) {
                    unsigned v = index(x, n);
                    auto &slot = (intersects ? col : row)[v / 2];
                    check(slot == q && (sign[v / 2] == 2 || sign[v / 2] == v % 2));
                    sign[v / 2] = v % 2;
                    slot = i;
                }
            }
        check(a == q && b == q);
        std::vector<bool> used(n);
        for (unsigned v = 0; v < n; ++v) {
            check(row[v] < q && col[v] < q);
            auto k = q * row[v] + col[v];
            check(!used[k]);
            used[k] = true;
        }
    }

    std::vector<Mask> verify() {
        budget.charge(input.size() * 2 + n * q * 2);
        std::vector<Mask> horiz(n), vert(n), off(n * q), lower(q), pred(q);
        for (const auto &c : input)
            if (c.size() == 2) {
                unsigned a = index(c[0], n), b = index(c[1], n);
                check(sign[a / 2] != a % 2 && sign[b / 2] != b % 2);
                a /= 2;
                b /= 2;
                check(a != b);
                if (row[a] > row[b]) std::swap(a, b);
                if (row[a] == row[b]) {
                    horiz[a] |= bit(col[b]);
                    horiz[b] |= bit(col[a]);
                } else if (col[a] == col[b]) {
                    vert[a] |= bit(row[b]);
                    vert[b] |= bit(row[a]);
                } else
                    off[(row[a] * q + row[b]) * q + col[a]] |= bit(col[b]);
            }
        const Mask all = bit(q) - 1;
        for (unsigned v = 0; v < n; ++v) {
            check(horiz[v] == (all ^ bit(col[v])));
            check(vert[v] == (all ^ bit(row[v])));
        }
        bool ordered = false;
        for (unsigned i = 0; i < q; ++i)
            for (unsigned j = i + 1; j < q; ++j) {
                auto relation = off.data() + (i * q + j) * q;
                if (std::all_of(relation, relation + q, [](auto x) { return !x; })) continue;
                if (!ordered) {
                    List by_degree(q, q);
                    for (unsigned x = 0; x < q; ++x) {
                        auto d = unsigned(std::popcount(relation[x]));
                        check(d < q && by_degree[d] == q);
                        by_degree[d] = x;
                    }
                    Mask earlier = 0;
                    for (auto x : by_degree) {
                        lower[x] = earlier;
                        earlier |= bit(x);
                    }
                    ordered = true;
                }
                bool forward = true, reverse = true;
                for (unsigned x = 0; x < q; ++x) {
                    forward &= relation[x] == lower[x];
                    reverse &= relation[x] == (all ^ lower[x] ^ bit(x));
                }
                check(forward || reverse);
                if (forward)
                    pred[j] |= bit(i);
                else
                    pred[i] |= bit(j);
            }
        check(ordered);
        return pred;
    }

    std::vector<Mask> decode() {
        axes();
        try {
            return verify();
        } catch (const decoder::Miss &) {
        }
        row.swap(col);
        return verify();
    }
};

template <class Rows>
std::optional<mpz_class> count(unsigned n, const Rows &rows, circuit::Budget &budget, std::string &detail) {
    if (n < 9 || n > 63 * 63 || rows.size() > 4000000) return {};
    unsigned q = 3;
    while (q * q < n) ++q;
    if (q * q != n || rows.size() < n * (q - 1) + 2 * q) return {};
    try {
        auto pred = Reader<Rows>{n, q, rows, budget, {}, {}, {}}.decode();
        auto z = extensions(pred, budget);
        detail = "ordered labels size=" + std::to_string(q);
        return z;
    } catch (const decoder::Miss &) {
        return {};
    }
}
} // namespace GanakInt::labels::order
