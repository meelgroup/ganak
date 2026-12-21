// SPDX-License-Identifier: MIT
#pragma once
#include "blocks.hpp"
#include "pivot.hpp"

namespace GanakInt::coverage::mixed {
using namespace generic;
using Z = mpz_class;
using Groups = std::vector<Mask>;
using I64 = int64_t;

// Rows with identical incidence can be indexed by their number of allowed
// members. states() restores their signed binomial multiplicities.
inline Groups compress_rows(const std::map<Mask, unsigned> &support, unsigned r, Budget &budget) {
    budget.charge(support.size() * r);
    Groups groups{ones(r)};

    for (auto [s, _] : support) {
        if (groups.size() == r)
            break;
        const auto n = groups.size();
        for (unsigned j = 0; j < n; j++)
            if ((groups[j] & s) && (groups[j] & ~s)) {
                groups.push_back(groups[j] & s);
                groups[j] &= ~s;
            }
    }
    return groups;
}
// No support may meet both sides. Remaining rows are the separator.
struct Plan {
    Mask left, right;
    uint64_t estimates;
};
inline Plan plan(const Groups &groups, const std::map<Mask, unsigned> &support, unsigned rows, unsigned types,
                 unsigned D, Budget &budget, uint64_t work_cap) {
    const Mask all = ones(rows);
    std::set<Mask> sets{all};
    std::vector<Mask> compatible;

    for (auto g : groups) {
        budget.charge(sets.size() + support.size());
        Mask other = all ^ g;
        for (auto [s, _] : support) {
            if (s & g)
                other &= ~s;
        }
        compatible.push_back(other);
        Groups before(sets.begin(), sets.end());
        for (auto l : before)
            sets.insert(l & other);
        need(sets.size() <= 32768, "separator candidate budget");
    }
    Plan best{0, 0, ~uint64_t(0)};
    for (auto l : sets) {
        budget.charge(groups.size());
        Mask r = all;
        for (unsigned i = 0; i < groups.size(); i++)
            if (l & groups[i])
                r &= compatible[i];
        uint64_t a = 1, b = 1, z = 1;
        for (auto g : groups) {
            auto &target = g & l ? a : g & r ? b : z;
            target *= 1 + population(g);
        }
        if (a > (1u << 20) / types || b > (1u << 20) / types || z > (1u << 25))
            continue;
        const uint64_t work = (a + b) * z * D + z * support.size() * types;
        if (work < best.estimates)
            best = {l, r, work};
    }
    need(best.estimates <= work_cap, "mixed-moment work cap");
    return best;
}
struct State {
    Mask allowed;
    I64 sign;
};
inline std::vector<State> states(const Groups &g) {
    std::vector<State> out{{0, 1}};
    for (auto s : g) {
        unsigned n = population(s);
        std::vector<State> next;
        next.reserve(out.size() * (n + 1));
        Mask t = s;
        for (unsigned j = 0; j <= n; ++j) {
            I64 w = I64(choose(n, j)) * (((n - j) & 1) ? -1 : 1);
            for (auto [m, v] : out) {
                next.push_back({m | (s ^ t), v * w});
            }
            if (t)
                t &= t - 1;
        }
        out.swap(next);
    }
    return out;
}
// Exact short accumulator. A caller has already checked that the sum of
// absolute contributions fits in L limbs. Every product and partial sum
// is nonnegative, so discarding the proven-zero last carry is harmless.
template <unsigned L> struct Small {
    std::array<uint64_t, L> w{};
    inline void muladd(uint64_t x, Small &sum) {
        uint64_t c = 0;
        for (unsigned j = 0; j < L; j++) {
            Mask p = Mask(w[j]) * x + c;
            w[j] = uint64_t(p);
            c = uint64_t(p >> 64);
        }
        uint64_t a = 0;
        for (unsigned j = 0; j < L; j++) {
            Mask t = Mask(sum.w[j]) + w[j] + a;
            sum.w[j] = uint64_t(t);
            a = uint64_t(t >> 64);
        }
    }
    Z as_integer() const {
        Z z;
        mpz_import(z.get_mpz_t(), L, -1, sizeof(uint64_t), 0, 0, w.data());
        return z;
    }
};
// For each fixed separator assignment compute the signed sums of powers
// on one side. Each distinct block type contributes a separate exponent.
struct Side {
    struct Term {
        Mask mask;
        uint64_t weight;
        uint32_t pos;
    };
    Groups g;
    std::vector<State> choice;
    std::vector<std::vector<Term>> terms;
    std::vector<std::vector<uint64_t>> values;
    std::vector<unsigned> copies;
    unsigned r = 0, D = 1, limbs = 0;

    bool required = false;
    Mask separator = 0;
    Side(Groups groups, const std::vector<unsigned> &k)
        : g(std::move(groups)), choice(states(g)), terms(k.size()), values(k.size()), copies(k) {
        for (auto &v : values)
            v.resize(choice.size());
        for (auto q : k)
            D *= q + 1;
        for (auto m : g)
            r += population(m);
    }
    void add(uint32_t t, Mask mask, uint64_t h) {
        uint32_t pos = 0, stride = 1;
        for (auto m : g) {
            if (mask & m)
                pos += stride;
            stride *= population(m) + 1;
        }
        terms[t].push_back({mask, h, pos});
    }
    void bounds() {
        if (copies.size() != 1)
            return;
        uint64_t bound = 0;
        for (auto t : terms[0])
            bound += t.weight << (required ? 0 : population(t.mask));

        Z max = split::power(std::max<uint64_t>(bound, 1), copies[0]) << r;
        limbs = (mpz_sizeinbase(max.get_mpz_t(), 2) + 63) / 64;
    }
    template <unsigned L> void powers(std::vector<Z> &ans) {
        std::array<Small<L>, 33> positive{}, negative{};
        const unsigned k = copies[0];
        auto &v = values[0];
        for (size_t j = 0; j < choice.size(); ++j) {
            auto s = choice[j].sign;
            auto &dest = s < 0 ? negative : positive;
            Small<L> p;
            p.w[0] = s < 0 ? uint64_t(-s) : uint64_t(s);
            for (unsigned d = 1; d <= k; d++)
                p.muladd(v[j], dest[d]);
        }
        ans[0] = choice.size() == 1 ? 1 : 0;
        for (unsigned d = 1; d <= k; d++)
            ans[d] = positive[d].as_integer() - negative[d].as_integer();
    }
    void compute(Mask z, std::vector<Z> &ans) {
        for (unsigned t = 0; t < copies.size(); ++t) {
            auto &v = values[t];
            std::fill(v.begin(), v.end(), 0);
            if (required) {
                for (auto term : terms[t])
                    if (!(term.mask & separator & ~z))
                        v[term.pos] += term.weight;
            } else {
                for (auto term : terms[t])
                    v[term.pos] += term.weight << population(z & term.mask);
            }
            unsigned stride = 1;
            for (auto group : g) {
                unsigned n = population(group);
                const unsigned block = (n + 1) * stride;
                for (unsigned base = 0; base < v.size(); base += block) {
                    for (unsigned j = base; j < base + stride; ++j) {
                        uint64_t a = v[j], b = v[j + stride];
                        if (required) {
                            // A fixed satisfaction mask contributes once only when
                            // every touched row is permitted.
                            for (unsigned q = 0; q < n; q++)
                                v[j + q * stride] = a;
                            v[j + n * stride] = a + b;
                        } else {
                            v[j] = a + b;
                            v[j + stride] = a + 2 * b;
                            for (unsigned q = 2; q <= n; q++)
                                v[j + q * stride] = a + (b << q);
                        }
                    }
                }
                stride = block;
            }
        }

        switch (limbs) {
        case 1:
            return powers<1>(ans);
        case 2:
            return powers<2>(ans);
        case 3:
            return powers<3>(ans);
        case 4:
            return powers<4>(ans);
        case 5:
            return powers<5>(ans);
        case 6:
            return powers<6>(ans);
        default:
            break;
        }
        // Mixed-radix joint moments. GMP is used for heterogeneous systems
        // and high-degree homogeneous systems outside the fixed-limb bound.
        std::fill(ans.begin(), ans.end(), 0);
        std::vector<Z> a(D);
        for (unsigned j = 0; j < choice.size(); j++) {
            I64 w = choice[j].sign;
            a[0] = as_mpz(uint64_t(w < 0 ? -w : w));
            if (w < 0)
                a[0] = -a[0];
            unsigned stride = 1;
            for (unsigned t = 0; t < copies.size(); t++) {
                uint64_t f = values[t][j];
                const unsigned end = stride * (copies[t] + 1);
                for (unsigned i = stride; i < end; i++) {
                    if constexpr (sizeof(unsigned long) >= sizeof(uint64_t))
                        mpz_mul_ui(a[i].get_mpz_t(), a[i - stride].get_mpz_t(),
                                   static_cast<unsigned long>(f));
                    else
                        a[i] = a[i - stride] * as_mpz(f);
                }
                stride = end;
            }
            for (unsigned d = 0; d < D; d++)
                ans[d] += a[d];
        }
    }
};
inline Z solve(const System &sys, Budget &budget, bool required = false, uint64_t work_cap = 36000000000ULL) {
    if (sys.independent == 0)
        return 0;

    need(sys.rows && sys.rows <= 60 && !sys.types.empty(), "moment row limit");
    std::map<Mask, unsigned> support;
    Mask seen = 0;
    std::vector<unsigned> copies;
    unsigned D = 1;
    for (auto &[h, k] : sys.types) {
        need(k >= 1 && k <= 32 && D * (k + 1) <= 4096, "joint degree cap");
        D *= k + 1;
        copies.push_back(k);
        Mask bound = 0;
        for (auto [s, n] : h) {
            need((s & ~ones(sys.rows)) == 0 && n > 0 && n <= uint64_t(1) << 32, "bad support");
            seen |= s;
            ++support[s];
            bound += Mask(n) << (required ? 0 : population(s));
            need(bound <= ~uint64_t(0), "local moment integer bound");
        }
    }
    if (seen != ones(sys.rows))
        return 0;
    auto groups = compress_rows(support, sys.rows, budget);
    auto p = plan(groups, support, sys.rows, sys.types.size(), D, budget, work_cap);
    budget.charge(p.estimates);
    Groups l, r, z;
    for (auto g : groups) {
        if (g & p.left)
            l.push_back(g);
        else if (g & p.right)
            r.push_back(g);
        else
            z.push_back(g);
    }
    Side a(l, copies), b(r, copies);
    // Split separator assignments into two short independent tables. The
    // Cartesian product recovers each state and its signed multiplicity
    // exactly, including groups of rows with equivalent incidence.
    Groups z0, z1;
    uint64_t n0 = 1, n1 = 1;
    for (auto g : z) {
        if (n0 <= n1) {
            z0.push_back(g);
            n0 *= population(g) + 1;
        } else {
            z1.push_back(g);
            n1 *= population(g) + 1;
        }
    }
    auto sep0 = states(z0), sep1 = states(z1);
    a.required = b.required = required;
    a.separator = b.separator = ones(sys.rows) ^ p.left ^ p.right;
    unsigned type = 0;
    for (auto &[h, k] : sys.types) {
        for (auto [s, n] : h) {
            need(!(s & p.left) || !(s & p.right), "crossing support");
            (s & p.right ? b : a).add(type, s, n);
        }
        ++type;
    }
    a.bounds();
    b.bounds();
    // Expand each (left + right)^copies. In mixed radix the complement
    // of exponent tuple d has index D - 1 - d.
    std::vector<Z> coeff{1};
    for (auto k : copies) {
        unsigned stride = coeff.size();
        coeff.resize(stride * (k + 1));
        for (unsigned j = 1; j <= k; j++)
            for (unsigned i = 0; i < stride; i++)
                coeff[j * stride + i] = coeff[i] * as_mpz(choose(k, j));
    }
    std::vector<Z> left(D), right(D);
    Z total = 0, subtotal = 0, prod = 0;
    for (auto [lmask, lweight] : sep0)
        for (auto [rmask, rweight] : sep1) {
            const auto m = lmask | rmask;
            const auto w = lweight * rweight;
            a.compute(m, left);
            b.compute(m, right);
            subtotal = 0;
            for (unsigned d = 0; d < D; d++) {
                prod = left[d] * right[D - 1 - d];
                mpz_addmul(subtotal.get_mpz_t(), prod.get_mpz_t(), coeff[d].get_mpz_t());
            }
            subtotal *= as_mpz(uint64_t(w < 0 ? -w : w));
            if (w < 0)
                total -= subtotal;
            else
                total += subtotal;
        }
    return total * sys.independent;
}
} // namespace GanakInt::coverage::mixed
