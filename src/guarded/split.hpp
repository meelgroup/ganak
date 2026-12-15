#pragma once
#include "core.hpp"
#include <tuple>
// Variable elimination by separating supports incident on a pivot row.
// The outside traversal and local sums use bit-sliced binary counters.
// Keep integer bounds explicit. Every rejected plan returns no result.
namespace GanakInt::guarded::split {
using U128 = __uint128_t;
inline U compress(Mask s, Mask domain) {
    U out = 0;
    unsigned j = 0;
    while (domain) {
        if (s & (domain & -domain))
            out |= U(1) << j;
        ++j;
        domain &= domain - 1;
    }
    return out;
}
struct Bits {
    U a = 0, b = 0, c = 0;
    Bits plus(U s) const { return {a ^ s, b ^ (a & s), c ^ (a & b & s)}; }
    Bits plus(Bits t) const {
        U x = a & t.a;
        return {a ^ t.a, b ^ t.b ^ x, c ^ t.c ^ ((b & t.b) | (x & (b ^ t.b)))};
    }
    U covered() const { return a | b | c; }
    template <unsigned K> I exponent_key() const {
        I e = 0;
        if constexpr (K >= 2)
            e += std::popcount(b & ~a & ~c);
        if constexpr (K >= 3)
            e += I(std::popcount(b & a & ~c)) << 6;
        if constexpr (K >= 4)
            e += I(std::popcount(c & ~b & ~a)) << 12;
        if constexpr (K >= 5)
            e += I(std::popcount(c & ~b & a)) << 18;
        if constexpr (K >= 6)
            e += I(std::popcount(c & b & ~a)) << 24;
        return e;
    }
};
// Sum of products with three limbs. An input bound checked before visiting
// a branch proves that the accumulator cannot overflow.
struct Sum {
    U lo = 0, mi = 0, hi = 0;
    inline void add(U128 x, U w) {
        U128 temp = U128(U(x)) * w + lo;
        lo = U(temp);
        temp = U128(U(x >> 64)) * w + mi + (temp >> 64);
        mi = U(temp);
        hi += U(temp >> 64);
    }
    mpz_class as_integer() const {
        mpz_class z;
        U v[3]{lo, mi, hi};
        mpz_import(z.get_mpz_t(), 3, -1, sizeof(U), 0, 0, v);
        return z;
    }
};
struct Buckets {
    struct Bin {
        Sum sum;
        I code = ~I(0);
    };
    std::vector<Bin> table;
    I used = 0;
    Buckets() : table(4096) {}
    inline Sum &get(I key) {
        I mask = I(table.size()) - 1;
        I at = ((key * 2654435761u) >> (32 - std::countr_zero(I(table.size()))));
        while (true) {
            Bin &bin = table[at];
            if (bin.code == key)
                return bin.sum;
            if (bin.code == ~I(0)) {
                if (2 * used >= table.size()) {
                    need(table.size() < 1u << 21, "bucket limit");
                    auto old = std::move(table);
                    table.assign(2 * old.size(), {});
                    used = 0;
                    for (const auto &entry : old)
                        if (entry.code != ~I(0))
                            get(entry.code) = entry.sum;
                    return get(key);
                }
                ++used;
                bin.code = key;
                return bin.sum;
            }
            at = (at + 1) & mask;
        }
    }
    mpz_class finish() const {
        mpz_class ans = 0;
        for (const auto &entry : table)
            if (entry.code != ~I(0)) {
                auto t = entry.sum.as_integer();
                I code = entry.code;
                for (unsigned j = 2; code; ++j, code >>= 6) {
                    mpz_class p;
                    mpz_ui_pow_ui(p.get_mpz_t(), (1ul << j) - 1, code & 63);
                    t *= p;
                }
                ans += t;
            }
        return ans;
    }
};
struct Item {
    U outside, local;
    U h;
    I projection, capacity;
};
struct Term {
    Bits profile;
    U weight;
};
inline U factorial(unsigned k) {
    U f = 1;
    for (unsigned i = 2; i <= k; i++)
        f *= i;
    return f;
}
inline mpz_class power(U a, unsigned k) {
    mpz_class z = as_mpz(a);
    mpz_pow_ui(z.get_mpz_t(), z.get_mpz_t(), k);
    return z;
}
class Counter {
    const Clock &timer;
    const bool verbose;
    std::vector<Item> A, B;
    std::vector<Term> terms;
    unsigned k, nw, nv, pivot;
    U W, V, h_a = 0, h_b = 0, h_max = 0;
    unsigned a_bound = 0, b_bound = 0;
    I radix = 0;
    std::array<std::vector<I>, 64> candidates;
    std::array<std::array<U128, 64>, 8> powers{};
    std::vector<U128> memo;
    std::vector<I> stamp;
    I epoch = 0;
    U ticks = 0;
    U visits = 0, misses = 0, term_work = 0;
    Buckets buckets;
    void check(U units = 1) {
        if ((ticks += units) > 65536) {
            ticks = 0;
            timer.check();
        }
    }
    void next_epoch() { need(++epoch != 0, "cache stamp budget"); }
    void build(unsigned left, I at, unsigned rep, Bits profile, U weight) {
        if (!left) {
            need(terms.size() < (1u << 20), "local expansion");
            terms.push_back({profile, weight});
            check();
            return;
        }
        for (I i = at; i < A.size(); ++i) {
            auto r = i == at ? rep + 1 : 1;
            build(left - 1, i, r, profile.plus(A[i].local), (weight / r) * A[i].h);
        }
    }
    U128 local(Bits b, I idx) {
        if (stamp[idx] == epoch)
            return memo[idx];
        ++misses;
        stamp[idx] = epoch;
        U128 total = 0;
        for (const auto &t : terms) {
            auto x = b.plus(t.profile);
            if (x.covered() != W)
                continue;
            U128 w = t.weight;
            I key = x.exponent_key<6>();
            for (unsigned j = 2; key != 0; ++j, key >>= 6)
                w *= powers[j][key & 63];
            if (k == 7)
                w *= powers[7][std::popcount(x.a & x.b & x.c)];
            total += w;
        }
        term_work += terms.size();
        check(terms.size());
        memo[idx] = total;
        return total;
    }
    template <unsigned R> void walk(I start, unsigned repeated, Bits out, Bits inner, U weight, I idx) {
        auto u = V & ~out.covered();
        auto need_count = unsigned(std::popcount(u));
        if constexpr (R == 3) {
            next_epoch();
            idx = 0;
        }
        if constexpr (R == 1) {
            auto visit = [&](I j, U p) {
                auto &s = B[j];
                U128 z = local(inner.plus(s.local), idx * radix + s.projection);
                ++visits;
                if (!z)
                    return;
                auto y = out.plus(s.outside);
                buckets.get(y.exponent_key<6>()).add(z, p * s.h);
            };
            if (u) {
                auto &list = candidates[std::countr_zero(u)];
                check(list.size());
                for (auto j : list) {
                    if (j < start)
                        continue;
                    if (B[j].capacity < need_count)
                        break;
                    if (u & ~B[j].outside)
                        continue;
                    visit(j, j == start ? weight / (repeated + 1) : weight);
                }
            } else {
                check(B.size() - start);
                visit(start, weight / (repeated + 1));
                for (I j = start + 1; j < B.size(); j++)
                    visit(j, weight);
            }
        } else {
            auto hi = I(B.size());
            for (U v = u; v; v &= v - 1)
                hi = std::min<I>(hi, candidates[std::countr_zero(v)].back() + 1);
            check(B.size() - start);
            for (I j = start; j < hi; ++j) {
                auto &s = B[j];
                if (R * s.capacity < need_count)
                    break;
                if (unsigned(std::popcount(u & ~s.outside)) > (R - 1) * s.capacity)
                    continue;
                auto m = (j == start) ? repeated + 1 : 1;
                const I code = R > 3 ? 0 : idx * radix + s.projection;
                walk<R - 1>(j, m, out.plus(s.outside), inner.plus(s.local), (weight / m) * s.h, code);
                if (verbose && R > 3 && start == 0 && !repeated && (j < 20 || j % 100 == 0))
                    std::cerr << "prefix " << j << " visits " << visits << " local_calls " << misses
                              << " wall_s " << timer.elapsed() << '\n';
            }
        }
    }
    template <unsigned Bn> mpz_class group() {
        if (Bn >= k || nv > Bn * B.front().capacity)
            return 0;
        const unsigned An = k - Bn;
        const U mult = choose(k, Bn);
        // Allow at most a 128-bit local sum, a 64-bit outer prefactor, and
        // a 192-bit subtotal before multiplying by outside witness counts.
        const mpz_class zmax = power(h_a, An) << (An * a_bound + Bn * b_bound);
        need(mpz_sizeinbase(zmax.get_mpz_t(), 2) <= 128, "local integer bound");
        const mpz_class vmax = zmax * power(h_b, Bn);
        need(mpz_sizeinbase(vmax.get_mpz_t(), 2) <= 192, "bucket integer bound");
        // Every prefix of length d is <= Bn!/d! times h_b^d by
        // the multinomial identity. The maximum over d is bounded
        // by max(h_b,Bn)^Bn, independently of repeated supports.
        const mpz_class pmax = power(std::max<U>(h_b, Bn), Bn);
        need(mpz_sizeinbase(pmax.get_mpz_t(), 2) <= 64, "outer integer bound");
        const mpz_class tmax = power(std::max<U>(h_a, An), An);
        need(mpz_sizeinbase(tmax.get_mpz_t(), 2) <= 64, "local term bound");
        terms.clear();
        build(An, 0, 0, {}, factorial(An));
        buckets = Buckets();
        next_epoch();
        visits = misses = term_work = 0;
        walk<Bn>(0, 0, {}, {}, factorial(Bn), 0);
        mpz_class z = buckets.finish() * as_mpz(mult);
        if (verbose)
            std::cerr << "q " << An << " local_terms " << terms.size() << " outer_covers " << visits
                      << " local_calls " << misses << " term_visits " << term_work << " bins " << buckets.used
                      << " subtotal " << z << " wall_s " << timer.elapsed() << '\n';
        return z;
    }

  public:
    Counter(const Clock &c, bool v) : timer(c), verbose(v) {}
    mpz_class run(const Input &data) {
        k = data.k;
        need(k >= 2 && k <= 7 && data.r <= 126 && data.r >= 2 && data.h.size() <= 8192, "split dimensions");
        std::array<Mask, 128> neighbors{};
        std::array<unsigned, 128> degrees{};
        for (auto [s, h] : data.h) {
            need((s & ~ones(data.r)) == 0 && h && h <= U(1) << 32, "bad histogram");
            for (Mask t = s; t; t &= t - 1) {
                auto r = first(t);
                neighbors[r] |= s;
                ++degrees[r];
            }
        }
        auto best = std::tuple{~0u, ~0u, ~0u};
        for (unsigned i = 0; i < data.r; i++) {
            if (!degrees[i])
                return 0;
            auto n = pc(neighbors[i]);
            if (n < 64 && n < data.r && data.r - n < 64)
                best = std::min(best, std::tuple{degrees[i], n, i});
        }
        pivot = std::get<2>(best);
        need(pivot < data.r, "no low-width pivot");
        auto w = neighbors[pivot], v = ones(data.r) ^ w;
        nw = pc(w);
        nv = pc(v);
        W = U(ones(nw));
        V = U(ones(nv));
        std::map<U, I> ids;
        for (auto [s, h] : data.h) {
            auto x = compress(s, v), y = compress(s, w);
            if ((s >> pivot) & 1) {
                A.push_back({0, y, h, 0, 0});
                h_a += h;
                a_bound = std::max(a_bound, unsigned(std::popcount(y)));
            } else {
                auto [it, _] = ids.try_emplace(y, I(ids.size()));
                B.push_back({x, y, h, it->second, unsigned(std::popcount(x))});
                h_b += h;
                b_bound = std::max(b_bound, unsigned(std::popcount(y)));
                h_max = std::max(h_max, h);
            }
        }
        radix = ids.size();
        std::sort(B.begin(), B.end(), [](auto &a, auto &b) {
            if (a.capacity != b.capacity)
                return a.capacity > b.capacity;
            if (a.projection != b.projection)
                return a.projection < b.projection;
            return a.outside > b.outside;
        });
        for (I i = 0; i < B.size(); i++)
            for (U s = B[i].outside; s; s &= s - 1)
                candidates[std::countr_zero(s)].push_back(i);
        for (unsigned i = 0; i < nv; i++)
            if (candidates[i].empty())
                return 0;
        U slots = 1;
        for (unsigned j = 0; j < std::min(k - 1, 3u); j++)
            slots *= radix;
        if (verbose)
            std::cerr << "pivot " << pivot << " local_rows " << nw << " outer_rows " << nv
                      << " local_supports " << A.size() << " outer_supports " << B.size()
                      << " projected_types " << radix << " cache_slots " << slots << '\n';
        need(slots <= (1u << 24), "projection table memory");
        memo.resize(slots);
        stamp.resize(slots);
        for (unsigned i = 2; i <= k; i++) {
            powers[i][0] = 1;
            for (unsigned j = 1; j <= nw; j++)
                powers[i][j] = powers[i][j - 1] * ((U(1) << i) - 1);
        }
        mpz_class answer = 0;
        answer += group<1>();
        answer += group<2>();
        answer += group<3>();
        answer += group<4>();
        answer += group<5>();
        answer += group<6>();
        timer.check();
        return answer;
    }
};
} // namespace GanakInt::guarded::split
