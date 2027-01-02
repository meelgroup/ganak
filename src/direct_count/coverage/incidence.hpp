// SPDX-License-Identifier: MIT
#pragma once
#include "core.hpp"

// Enumerate support multisets without a table indexed by projections.
// A covered row with j available selectors contributes 2^j - 1.
namespace GanakInt::coverage::incidence {
class Counter {
    using Word = uint64_t;
    static constexpr unsigned words = 16; // 128 bytes copied per search level
    using Set = std::array<Word, words>;
    struct Item {
        Word mask, mass;
    };
    struct Profile {
        Word key = 0;
        // Exact multiplicity masks. We only append to profiles of length <= 5.
        Word a = 0, b = 0, c = 0, d = 0, e = 0;
    };
    Budget &budget;
    std::array<Set, 64> incident{};
    std::array<unsigned, 64> end{};
    std::vector<Item> items, free;
    std::vector<Word> low;
    std::vector<uint32_t> high;
    Word r3, r4, r5, r6;

    // Let d_j count rows hit at least j times. Pack the four digits
    // d2+2*d6, d3, d4-d6, d5-d6. This folds 63 into 3^2 * 7.
    // The change for moving a row from depth 5 to 6 is generally
    // negative. Unsigned arithmetic gives the correct final index
    // modulo 2^64 because all complete keys fit in the table.
    template<bool sixth = true> Word index(Profile p, Word s) const {
        Word i = p.key + std::popcount(p.a & s) + r3 * std::popcount(p.b & s)
                 + r4 * std::popcount(p.c & s) + r5 * std::popcount(p.d & s);
        if constexpr (sixth)
            i += r6 * std::popcount(p.e & s);
        return i;
    }
    Profile append(Profile p, Word s) const {
        return {index(p, s), (p.a & ~s) | (s & ~(p.a | p.b | p.c | p.d | p.e)),
                (p.b & ~s) | (p.a & s), (p.c & ~s) | (p.b & s), (p.d & ~s) | (p.c & s),
                (p.e & ~s) | (p.d & s)};
    }
    void add(Word key, Word weight) {
        low[key] += weight;
        if (low[key] < weight)
            ++high[key];
    }
    template<bool sixth> void lane(Profile p, Item t, Word weight) {
        add(index<sixth>(p, t.mask), t.mass * weight);
    }
    // With no further coverage requirement, the last four candidates
    // can be scored together. Charge one unit per group, including tails.
    template<bool sixth> void batch(Profile p, const Item *v, unsigned n, Word weight) {
        budget.charge((n + 3) / 4);
        for (; n >= 4; n -= 4, v += 4) {
            lane<sixth>(p, v[0], weight);
            lane<sixth>(p, v[1], weight);
            lane<sixth>(p, v[2], weight);
            lane<sixth>(p, v[3], weight);
        }
        for (unsigned i = 0; i < n; ++i)
            lane<sixth>(p, v[i], weight);
    }
    // Enumerate the free multiset in nondecreasing index order. The
    // prefix weight includes k! divided by the factorial of each run.
    void tail(Profile p, unsigned left, Word weight, const Item *v, unsigned n, unsigned run) {
        budget.charge();
        if (left == 1) {
            if (run) {
                lane<true>(p, v[0], weight / (run + 1));
                ++v;
                --n;
            }
            if (p.e)
                batch<true>(p, v, n, weight);
            else
                batch<false>(p, v, n, weight);
            return;
        }
        for (unsigned i = 0; i < n; ++i) {
            unsigned next = i ? 1 : run + 1;
            tail(append(p, v[i].mask), left - 1, weight / next * v[i].mass, v + i, n - i, next);
        }
    }

    // Branch on the first *included* support incident on a missing
    // row, and its entire multiplicity. Forbid that support and all
    // earlier ones on this row in the recursive call. Thus no other
    // branch can produce the same multiset, even after the pivot changes.
    void search(Word missing, unsigned left, Set available, Profile p, Word weight) {
        budget.charge();
        if (!missing) {
            if (!left) {
                add(p.key, weight);
                return;
            }
            free.clear();
            budget.charge(words);
            for (unsigned i = 0; i < words; ++i)
                for (Word s = available[i]; s; s &= s - 1)
                    free.push_back(items[64 * i + std::countr_zero(s)]);
            budget.charge(free.size());
            tail(p, left, weight, free.data(), unsigned(free.size()), 0);
            return;
        }

        unsigned row = std::countr_zero(missing);
        budget.charge(end[row]);
        if (left == 1) {
            for (unsigned i = 0; i < end[row]; ++i) {
                Word candidates = incident[row][i] & available[i];
                for (Word m = missing & (missing - 1); candidates && m; m &= m - 1)
                    candidates &= incident[std::countr_zero(m)][i];
                budget.charge(std::popcount(candidates));
                for (; candidates; candidates &= candidates - 1)
                    lane<true>(p, items[64 * i + std::countr_zero(candidates)], weight);
            }
            return;
        }
        for (unsigned i = 0; i < end[row]; ++i) {
            Word candidates = available[i] & incident[row][i];
            for (; candidates; candidates &= candidates - 1) {
                const auto t = items[64 * i + std::countr_zero(candidates)];
                available[i] ^= candidates & -candidates;
                const Word rest = missing & ~t.mask;
                auto q = p;
                auto w = weight;
                for (unsigned j = 1; j <= left - (rest != 0); ++j) {
                    q = append(q, t.mask);
                    w = w / j * t.mass;
                    search(rest, left - j, available, q, w);
                }
            }
        }
    }

    // A prefix that can be emitted has total support sizes at least
    // 'rows' after extension to k. Bound every weight by dropping the
    // factorial denominators. A zero mask is allowed only in free tails.
    void bounds(unsigned k, unsigned rows) {
        std::array<Mask, 65> dp{};
        dp[0] = factorial(k);
        Word total = 0, nonempty = 0;
        for (auto t : items) {
            total += t.mass;
            if (t.mask)
                nonempty = std::max(nonempty, t.mass);
        }
        // Infeasible prefixes can be evaluated before they fail. Those
        // before any free tail have used only nonempty supports.
        need(power(nonempty, k) * factorial(k) < (mpz_class(1) << 64), "prefix bound");
        need(power(total, k) < (mpz_class(1) << 96), "coefficient bound");
        const Mask cap = Mask(1) << 64;
        budget.charge(uint64_t(k) * items.size() * (rows + 1));
        for (unsigned j = 0; j < k; ++j) {
            std::array<Mask, 65> next{};
            for (auto t : items)
                for (unsigned i = 0; i <= rows; ++i) {
                    auto b = std::min(rows, i + unsigned(std::popcount(t.mask)));
                    next[b] = std::max(next[b], std::min(cap, dp[i] * t.mass));
                }
            dp = next;
        }
        need(dp[rows] < cap, "free tail bound");
    }

    mpz_class finish(unsigned rows) const {
        mpz_class answer = 0;
        for (Word i = 0; i < low.size(); ++i) {
            if (!low[i] && !high[i])
                continue;
            unsigned a = i % r3, b = i / r3 % (rows + 1), c = i / r4 % (rows + 1), d = i / r5;
            auto term = as_mpz((Mask(high[i]) << 64) | low[i]);
            term *= power(3, a - b);
            term *= power(7, b - c);
            term *= power(15, c - d);
            term *= power(31, d);
            answer += term;
        }
        return answer;
    }

  public:
    explicit Counter(Budget &b) : budget(b) {}
    mpz_class run(const Histogram &h, unsigned k, unsigned rows) {
        need(rows && rows <= 64 && k >= 2 && k <= 6 && h.size() <= words * 64, "incidence dimensions");
        std::vector<std::pair<unsigned, unsigned>> degree(rows);
        for (unsigned j = 0; j < rows; ++j)
            degree[j].second = j;
        budget.charge((rows + 2) * h.size() * 2);
        for (auto [s, mass] : h) {
            need(!(s & ~ones(rows)) && mass && mass <= (Word(1) << 32), "invalid support");
            for (Word m = Word(s); m; m &= m - 1)
                ++degree[std::countr_zero(m)].first;
        }
        std::sort(degree.begin(), degree.end());
        if (!degree.front().first)
            return 0;
        for (auto [s, mass] : h) {
            Word mask = 0;
            for (unsigned j = 0; j < rows; ++j)
                if (s & (Mask(1) << degree[j].second))
                    mask |= Word(1) << j;
            items.push_back({mask, mass});
        }
        std::sort(items.begin(), items.end(), [](Item x, Item y) {
            return std::popcount(x.mask) > std::popcount(y.mask);
        });
        bounds(k, rows);
        Set available{};
        for (unsigned i = 0; i < items.size(); ++i) {
            Word bit = Word(1) << (i % 64);
            available[i / 64] |= bit;
            for (Word m = items[i].mask; m; m &= m - 1) {
                unsigned j = std::countr_zero(m);
                incident[j][i / 64] |= bit;
                end[j] = 1 + i / 64;
            }
        }
        r3 = 3 * rows + 1;
        r4 = r3 * (rows + 1);
        r5 = r4 * (rows + 1);
        r6 = 2 - r4 - r5;
        Word slots = r5 * (rows + 1);
        // <=193*65^3 entries, 12 bytes per entry, under 610 MiB.
        budget.charge(2 * slots);
        low.resize(slots);
        high.resize(slots);
        free.reserve(items.size());
        search(Word(ones(rows)), k, available, {}, factorial(k));
        return finish(rows);
    }
};
} // namespace GanakInt::coverage::incidence
