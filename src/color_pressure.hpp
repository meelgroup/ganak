// SPDX-License-Identifier: MIT
// Optional bounded pressure-based counter for ordinary labelled list colorings.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <optional>
#if defined(__AVX512VL__) && defined(__AVX512CD__) && !defined(COLOR_SCALAR)
#include <immintrin.h>
#define GANAK_COLOR_SIMD 1
#endif

namespace GanakInt::color::pressure {
using Word = std::uint64_t;
struct Mask {
    std::array<Word, 4> a{};

    static Mask bit(unsigned i) {
        Mask t;
        t.a[i / 64] = Word(1) << (i % 64);
        return t;
    }
    Mask operator&(const Mask &b) const {
        Mask c;
        for (unsigned w = 0; w < 4; ++w)
            c.a[w] = a[w] & b.a[w];
        return c;
    }
    Mask operator|(const Mask &b) const {
        Mask c;
        for (unsigned w = 0; w < 4; ++w)
            c.a[w] = a[w] | b.a[w];
        return c;
    }
    Mask operator-(const Mask &b) const {
        Mask c;
        for (unsigned w = 0; w < 4; ++w)
            c.a[w] = a[w] & ~b.a[w];
        return c;
    }
    bool operator==(const Mask &b) const {
        Word diff = 0;
        for (unsigned w = 0; w < 4; ++w)
            diff |= a[w] ^ b.a[w];
        return !diff;
    }
    explicit operator bool() const { return (a[0] | a[1] | a[2] | a[3]) != 0; }
    unsigned first() const {
        for (unsigned w = 0; w < 4; ++w)
            if (a[w])
                return 64 * w + std::countr_zero(a[w]);
        return 256; // Precondition in search: nonempty mask.
    }
    int count() const {
        return std::popcount(a[0]) + std::popcount(a[1]) + std::popcount(a[2]) + std::popcount(a[3]);
    }

    // Return this mask restricted to b only when this column contains v.
    Mask shared(Mask v, Mask b) const {
#ifdef GANAK_COLOR_SIMD
        const auto x = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(a.data()));
        const auto y = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(v.a.data()));
        const auto z = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(b.a.data()));
        const auto hit = _mm256_broadcastmb_epi64(_mm256_test_epi64_mask(x, y));
        const auto bits = _mm256_maskz_and_epi64(_mm256_test_epi64_mask(hit, hit), x, z);
        Mask r;
        _mm256_storeu_si256(reinterpret_cast<__m256i *>(r.a.data()), bits);
        return r;
#else
        return (*this & v) ? (*this & b) : Mask{};
#endif
    }
};

struct Graph {
    unsigned n = 0, colors = 0;
    unsigned domain[256]{};
    Mask neighbor[256]{};
};
struct Exhausted {};
struct Overflow {};
struct Statistics {
    Word nodes = 0, leaves = 0, forced = 0;
};

// Each column is the set of remaining vertices where its color is permitted.
// Branching on a vertex partitions its legal assignments by the chosen label.
// At most four 64-bit words are needed for a column.
template <unsigned K> class Search {
    using State = std::array<Mask, K>;
    const Graph &graph;
    Statistics &stats;
    const Word limit;
    const unsigned mode;
    Mask singleton[256]{};

    static void classify(const State &d, Mask &any, Mask &two, Mask &three) {
        if constexpr (K == 3) {
            Mask x = d[0] | d[1], y = d[0] & d[1];
            any = x | d[2];
            two = y | (x & d[2]);
            three = y & d[2];
        } else if constexpr (K == 4) {
            Mask x = d[0] | d[1], y = d[0] & d[1], z = d[2] | d[3], w = d[2] & d[3];
            any = x | z;
            two = y | w | (x & z);
            three = (y & z) | (x & w);
        } else {
            any = two = three = Mask{};
            for (Mask x : d) {
                three = three | (two & x);
                two = two | (any & x);
                any = any | x;
            }
        }
    }

    // Called only when all remaining palettes have at least three colors.
    static Mask narrow(const State &d, Mask active) {
        if constexpr (K == 3)
            return active;
        if constexpr (K == 4) {
            Mask r = active - (d[0] & d[1] & d[2] & d[3]);
            return r ? r : active;
        }
        std::array<Mask, K> level{};
        for (unsigned j = 0; j < K; ++j) {
            for (unsigned i = j; i > 0; --i)
                level[i] = level[i] | (level[i - 1] & d[j]);
            level[0] = level[0] | d[j];
        }
        for (unsigned i = 3; i < K; ++i)
            if (Mask r = active - level[i])
                return r;
        return active;
    }

    // A neighbor with exactly two colors becomes forced when one is removed.
    // Mode 2 counts these implications. Mode 3 rewards balanced branches.
    unsigned choose(const State &d, Mask active, Mask tight) const {
        Mask choice = tight ? tight : narrow(d, active);
        int best = -1;
        unsigned vertex = 0;
        for (unsigned w = 0; w < 4; ++w)
            for (Word bits = choice.a[w]; bits; bits &= bits - 1) {
                unsigned u = 64 * w + std::countr_zero(bits);
                Mask adj = graph.neighbor[u], h = adj & tight;
                int score = (adj & active).count();
                if (mode == 1)
                    score += 4 * h.count();
                if (mode >= 2 && h) {
                    int total = 0, peak = 0;
                    for (auto col : d) {
                        int hits = col.shared(singleton[u], h).count();
                        total += hits;
                        peak = std::max(peak, hits);
                    }
                    if (mode == 2)
                        score += 4 * total;
                    else if (mode == 3)
                        score += 4 * (total - peak) + 2 * total;
                    else if (mode == 4)
                        score += 4 * total + 4 * peak;
                }
                if (score > best) {
                    best = score;
                    vertex = u;
                }
            }
        return vertex;
    }

    Word solve(State d, Mask active) {
        if (stats.nodes >= limit)
            throw Exhausted{};
        ++stats.nodes;
        Mask tight;
        for (;;) {
            if (!active) {
                ++stats.leaves;
                return 1;
            }
            Mask any, two, three;
            classify(d, any, two, three);
            if (!(any == active))
                return 0;
            Mask unit = active - two;
            if (!unit) {
                tight = active - three;
                break;
            }
            unsigned v = unit.first();
            Mask bit = singleton[v], rm = graph.neighbor[v] | bit;
            for (Mask &x : d)
                x = x - x.shared(bit, rm);
            active = active - bit;
            ++stats.forced;
        }
        unsigned v = choose(d, active, tight);
        Mask bit = singleton[v], adj = graph.neighbor[v];
        active = active - bit;
        unsigned idx[K], mult[K], num = 0;
        // Equal columns admit a transposition of color labels. Search one child,
        // multiply by its class size, and never identify distinct labeled models.
        for (unsigned c = 0; c < K; ++c)
            if (d[c] & bit) {
                d[c] = d[c] - bit;
                unsigned j = 0;
                while (j < num && !(d[idx[j]] == d[c]))
                    ++j;
                if (j == num) {
                    idx[num] = c;
                    mult[num++] = 1;
                } else
                    ++mult[j];
            }
        Word total = 0;
        for (unsigned j = 0; j < num; ++j) {
            Mask &x = d[idx[j]];
            Mask saved = x;
            x = x - adj;
            Word part = solve(d, active);
            x = saved;
            if (mult[j] > 1 && part > std::numeric_limits<Word>::max() / mult[j])
                throw Overflow{};
            Word next = total + part * mult[j];
            if (next < total)
                throw Overflow{};
            total = next;
        }
        return total;
    }

  public:
    Search(const Graph &g, Statistics &s, Word budget, unsigned option)
        : graph(g), stats(s), limit(budget), mode(option) {}
    Word run() {
        State d{};
        Mask active{};
        for (unsigned v = 0; v < graph.n; ++v) {
            singleton[v] = Mask::bit(v);
            active = active | singleton[v];
            for (unsigned c = 0; c < K; ++c)
                if ((graph.domain[v] >> c) & 1)
                    d[c] = d[c] | singleton[v];
        }
        return solve(d, active);
    }
};

inline Word compute(const Graph &g, Statistics &s, Word budget, unsigned mode) {
    if (g.n > 256 || mode > 4)
        throw Exhausted{};
    switch (g.colors) {
    case 1:
        return Search<1>(g, s, budget, mode).run();
    case 2:
        return Search<2>(g, s, budget, mode).run();
    case 3:
        return Search<3>(g, s, budget, mode).run();
    case 4:
        return Search<4>(g, s, budget, mode).run();
    case 5:
        return Search<5>(g, s, budget, mode).run();
    case 6:
        return Search<6>(g, s, budget, mode).run();
    case 7:
        return Search<7>(g, s, budget, mode).run();
    case 8:
        return Search<8>(g, s, budget, mode).run();
    default:
        throw Exhausted{};
    }
}
} // namespace GanakInt::color::pressure
#ifdef GANAK_COLOR_SIMD
#undef GANAK_COLOR_SIMD
#endif
