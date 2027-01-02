// SPDX-License-Identifier: MIT
#pragma once
#include <cstddef>
#include <cstdint>
#include <cstring>

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define GANAK_LANES_AVX2 1
#include <immintrin.h>
#endif

// Arithmetic modulo eight primes below 2^31 at once, one prime per 32-bit
// lane, in Montgomery form with R = 2^32 and fully reduced values. The
// loops exist twice: portable C++ and AVX2, chosen once at run time.
namespace GanakInt::coverage::lanes {
inline constexpr unsigned width = 8;
struct alignas(32) Word {
    uint32_t v[width];
};
struct Moduli {
    Word p, ninv, one, r2; // prime, -1/p mod 2^32, 2^32 mod p, 2^64 mod p
};

inline uint32_t mul1(uint32_t a, uint32_t b, uint32_t p, uint32_t ninv) {
    const uint64_t t = uint64_t(a) * b;
    const uint32_t m = uint32_t(t) * ninv;
    const uint64_t r = (t + uint64_t(m) * p) >> 32;
    return uint32_t(r >= p ? r - p : r);
}
inline uint32_t add1(uint32_t a, uint32_t b, uint32_t p) {
    const uint32_t s = a + b;
    return s >= p ? s - p : s;
}
// A sum of fewer than 2^32 reduced values, back to one reduced value.
inline uint32_t fold1(uint64_t sum, uint32_t p, uint32_t ninv, uint32_t r2) {
    const uint32_t m = uint32_t(sum) * ninv;
    const uint64_t r = (sum + uint64_t(m) * p) >> 32; // sum / R
    return mul1(uint32_t(r >= p ? r - p : r), r2, p, ninv);
}
inline Word mul(const Word &a, const Word &b, const Moduli &q) {
    Word out;
    for (unsigned l = 0; l < width; l++)
        out.v[l] = mul1(a.v[l], b.v[l], q.p.v[l], q.ninv.v[l]);
    return out;
}
inline Word add(const Word &a, const Word &b, const Moduli &q) {
    Word out;
    for (unsigned l = 0; l < width; l++)
        out.v[l] = add1(a.v[l], b.v[l], q.p.v[l]);
    return out;
}

struct Kernels {
    // dst = a * b elementwise; total = the sum of dst. n < 2^32.
    void (*multiply)(Word *dst, const Word *a, const Word *b, size_t n, const Moduli &q, Word &total);
    // One group of `size` interchangeable rows: for every block of
    // (size + 1) * stride entries, with a the entries of digit 0 and b those
    // of digit 1, entry of digit m becomes a * none + b * some[m].
    void (*spread)(Word *v, size_t states, size_t stride, unsigned size, bool unit, const Word &none,
                   const Word *some, Word *scratch, const Moduli &q);
    // dst[i] = a[i] * (inside[i] ? in : out)
    void (*select)(Word *dst, const Word *a, const uint8_t *inside, const Word &in, const Word &out, size_t n,
                   const Moduli &q);
    // v[pos[i]] += mass[i] * coef[pattern[i]]
    void (*scatter)(Word *v, const uint32_t *pos, const uint32_t *pattern, const Word *mass, const Word *coef,
                    size_t n, const Moduli &q);
    // sum over d of c[d] * a[d] * b[n - 1 - d]; n < 2^32
    void (*pair)(const Word *c, const Word *a, const Word *b, size_t n, const Moduli &q, Word &total);
};

namespace plain {
inline void multiply(Word *dst, const Word *a, const Word *b, size_t n, const Moduli &q, Word &total) {
    uint64_t sum[width] = {};
    for (size_t i = 0; i < n; i++)
        for (unsigned l = 0; l < width; l++)
            sum[l] += dst[i].v[l] = mul1(a[i].v[l], b[i].v[l], q.p.v[l], q.ninv.v[l]);
    for (unsigned l = 0; l < width; l++)
        total.v[l] = fold1(sum[l], q.p.v[l], q.ninv.v[l], q.r2.v[l]);
}
inline void spread(Word *v, size_t states, size_t stride, unsigned size, bool unit, const Word &none,
                   const Word *some, Word *scratch, const Moduli &q) {
    const size_t block = stride * (size + 1);
    for (size_t base = 0; base < states; base += block) {
        Word *a = v + base;
        if (!unit)
            for (size_t j = 0; j < stride; j++)
                a[j] = mul(a[j], none, q);
        std::memcpy(static_cast<void *>(scratch), a + stride, stride * sizeof(Word));
        for (unsigned m = size + 1; m-- > 0;) // digit 0 last: it overwrites a
            for (size_t j = 0; j < stride; j++)
                a[m * stride + j] = add(a[j], mul(scratch[j], some[m], q), q);
    }
}
inline void select(Word *dst, const Word *a, const uint8_t *inside, const Word &in, const Word &out, size_t n,
                   const Moduli &q) {
    for (size_t i = 0; i < n; i++)
        dst[i] = mul(a[i], inside[i] ? in : out, q);
}
inline void scatter(Word *v, const uint32_t *pos, const uint32_t *pattern, const Word *mass, const Word *coef,
                    size_t n, const Moduli &q) {
    for (size_t i = 0; i < n; i++)
        v[pos[i]] = add(v[pos[i]], mul(mass[i], coef[pattern[i]], q), q);
}
inline void pair(const Word *c, const Word *a, const Word *b, size_t n, const Moduli &q, Word &total) {
    uint64_t sum[width] = {};
    for (size_t d = 0; d < n; d++) {
        const Word x = mul(c[d], mul(a[d], b[n - 1 - d], q), q);
        for (unsigned l = 0; l < width; l++)
            sum[l] += x.v[l];
    }
    for (unsigned l = 0; l < width; l++)
        total.v[l] = fold1(sum[l], q.p.v[l], q.ninv.v[l], q.r2.v[l]);
}
inline constexpr Kernels kernels{multiply, spread, select, scatter, pair};
} // namespace plain

#ifdef GANAK_LANES_AVX2
namespace avx2 {
#define GANAK_AVX2 __attribute__((target("avx2")))
// The odd lanes of p and ninv, moved to the even positions that the
// widening multiplication reads.
struct Wide {
    __m256i p, ninv, p_odd, ninv_odd, r2;
};
GANAK_AVX2 inline __m256i load(const Word *w) { return _mm256_load_si256(reinterpret_cast<const __m256i *>(w)); }
GANAK_AVX2 inline void store(Word *w, __m256i x) { _mm256_store_si256(reinterpret_cast<__m256i *>(w), x); }
GANAK_AVX2 inline Wide widen(const Moduli &q) {
    Wide w;
    w.p = load(&q.p);
    w.ninv = load(&q.ninv);
    w.p_odd = _mm256_srli_epi64(w.p, 32);
    w.ninv_odd = _mm256_srli_epi64(w.ninv, 32);
    w.r2 = load(&q.r2);
    return w;
}
GANAK_AVX2 inline __m256i reduce(__m256i r, const Wide &w) { return _mm256_min_epu32(r, _mm256_sub_epi32(r, w.p)); }
GANAK_AVX2 inline __m256i mul(__m256i a, __m256i b, const Wide &w) {
    const __m256i t0 = _mm256_mul_epu32(a, b);
    const __m256i t1 = _mm256_mul_epu32(_mm256_srli_epi64(a, 32), _mm256_srli_epi64(b, 32));
    const __m256i m0 = _mm256_mul_epu32(t0, w.ninv), m1 = _mm256_mul_epu32(t1, w.ninv_odd);
    const __m256i r0 = _mm256_add_epi64(t0, _mm256_mul_epu32(m0, w.p));
    const __m256i r1 = _mm256_add_epi64(t1, _mm256_mul_epu32(m1, w.p_odd));
    return reduce(_mm256_blend_epi32(_mm256_srli_epi64(r0, 32), r1, 0xAA), w);
}
GANAK_AVX2 inline __m256i add(__m256i a, __m256i b, const Wide &w) { return reduce(_mm256_add_epi32(a, b), w); }
// 64-bit sums of the even and of the odd lanes, each below 2^63.
GANAK_AVX2 inline __m256i fold(__m256i even, __m256i odd, const Wide &w) {
    const __m256i m0 = _mm256_mul_epu32(even, w.ninv), m1 = _mm256_mul_epu32(odd, w.ninv_odd);
    const __m256i r0 = _mm256_add_epi64(even, _mm256_mul_epu32(m0, w.p));
    const __m256i r1 = _mm256_add_epi64(odd, _mm256_mul_epu32(m1, w.p_odd));
    return mul(reduce(_mm256_blend_epi32(_mm256_srli_epi64(r0, 32), r1, 0xAA), w), w.r2, w);
}
GANAK_AVX2 inline void multiply(Word *dst, const Word *a, const Word *b, size_t n, const Moduli &q, Word &total) {
    const Wide w = widen(q);
    const __m256i low = _mm256_set1_epi64x(0xffffffff);
    __m256i even = _mm256_setzero_si256(), odd = even;
    for (size_t i = 0; i < n; i++) {
        const __m256i x = mul(load(a + i), load(b + i), w);
        store(dst + i, x);
        even = _mm256_add_epi64(even, _mm256_and_si256(x, low));
        odd = _mm256_add_epi64(odd, _mm256_srli_epi64(x, 32));
    }
    store(&total, fold(even, odd, w));
}
GANAK_AVX2 inline void spread(Word *v, size_t states, size_t stride, unsigned size, bool unit, const Word &none,
                              const Word *some, Word *scratch, const Moduli &q) {
    const Wide w = widen(q);
    const __m256i c0 = load(&none);
    const size_t block = stride * (size + 1);
    for (size_t base = 0; base < states; base += block) {
        Word *a = v + base;
        if (!unit)
            for (size_t j = 0; j < stride; j++)
                store(a + j, mul(load(a + j), c0, w));
        std::memcpy(static_cast<void *>(scratch), a + stride, stride * sizeof(Word));
        for (unsigned m = size + 1; m-- > 0;) {
            const __m256i c = load(some + m);
            Word *dst = a + m * stride;
            for (size_t j = 0; j < stride; j++)
                store(dst + j, add(load(a + j), mul(load(scratch + j), c, w), w));
        }
    }
}
GANAK_AVX2 inline void select(Word *dst, const Word *a, const uint8_t *inside, const Word &in, const Word &out,
                              size_t n, const Moduli &q) {
    const Wide w = widen(q);
    const __m256i yes = load(&in), no = load(&out);
    for (size_t i = 0; i < n; i++)
        store(dst + i, mul(load(a + i), inside[i] ? yes : no, w));
}
GANAK_AVX2 inline void scatter(Word *v, const uint32_t *pos, const uint32_t *pattern, const Word *mass,
                               const Word *coef, size_t n, const Moduli &q) {
    const Wide w = widen(q);
    for (size_t i = 0; i < n; i++)
        store(v + pos[i], add(load(v + pos[i]), mul(load(mass + i), load(coef + pattern[i]), w), w));
}
GANAK_AVX2 inline void pair(const Word *c, const Word *a, const Word *b, size_t n, const Moduli &q, Word &total) {
    const Wide w = widen(q);
    const __m256i low = _mm256_set1_epi64x(0xffffffff);
    __m256i even = _mm256_setzero_si256(), odd = even;
    for (size_t d = 0; d < n; d++) {
        const __m256i x = mul(load(c + d), mul(load(a + d), load(b + (n - 1 - d)), w), w);
        even = _mm256_add_epi64(even, _mm256_and_si256(x, low));
        odd = _mm256_add_epi64(odd, _mm256_srli_epi64(x, 32));
    }
    store(&total, fold(even, odd, w));
}
#undef GANAK_AVX2
inline constexpr Kernels kernels{multiply, spread, select, scatter, pair};
} // namespace avx2
#endif

inline const Kernels &kernels(bool portable = false) {
#ifdef GANAK_LANES_AVX2
    static const bool fast = __builtin_cpu_supports("avx2");
    if (fast && !portable)
        return avx2::kernels;
#endif
    (void)portable;
    return plain::kernels;
}
} // namespace GanakInt::coverage::lanes
