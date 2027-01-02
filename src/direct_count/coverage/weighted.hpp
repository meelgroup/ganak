// SPDX-License-Identifier: MIT
#pragma once
#include "blocks.hpp"
#include "lanes.hpp"

#include <array>
#include <set>

// Weighted selector covers.
//
// Blocks with private variables offer optional selectors to shared rows.
// Each row needs one true selector. With S(x) the rows a private
// assignment x of block j supports and T a set of allowed rows,
//
//   F_j(T) = sum_x w_j(x) * prod_{r in rows(j)} (r in S(x) & T ? on_jr : off_jr),
//   total  = sum_{T} (-1)^{|R \ T|} * prod_j F_j(T),
//
// where off is the weight of the false selector and on adds the weight of
// the true one. Weights are scaled to integers, so the sum is an integer;
// it is evaluated modulo 31-bit primes, eight at a time, and recombined.
//
// Rows are split into a separator and two sides that no support of any
// block meets at once. For a fixed separator state F_j = A_j + B_j with
// A_j depending on the left rows only and B_j on the right rows only. The
// product over the blocks is expanded, and the signed sums of the
// monomials of A and of B are taken on each side separately. Identical
// blocks share an exponent; unequal or weighted blocks get their own.
namespace GanakInt::coverage::weighted {
using namespace generic;
using Z = mpz_class;
using U128 = __uint128_t;

struct Pair {
    Z off = 1, on = 1;
    bool operator==(const Pair &o) const { return off == o.off && on == o.on; }
    bool operator<(const Pair &o) const { return off != o.off ? off < o.off : on < o.on; }
};
struct Block {
    std::vector<std::pair<Mask, Z>> mass; // sorted by support, nonzero
    std::vector<Pair> factor;             // one per row; {1,1} without a selector
    bool operator<(const Block &o) const {
        if (mass != o.mass)
            return mass < o.mass;
        return factor < o.factor;
    }
};
struct System {
    unsigned rows = 0;
    std::map<Block, unsigned> types;
    Z independent = 1;
    bool nonnegative = true;
};

inline bool is_prime(uint64_t n) {
    if (n < 4)
        return n >= 2;
    if (!(n & 1))
        return false;
    auto mulmod = [&](uint64_t a, uint64_t b) { return uint64_t(U128(a) * b % n); };
    auto power = [&](uint64_t a, uint64_t e) {
        uint64_t r = 1;
        for (; e; e >>= 1, a = mulmod(a, a))
            if (e & 1)
                r = mulmod(r, a);
        return r;
    };
    uint64_t d = n - 1;
    unsigned s = 0;
    while (!(d & 1))
        d >>= 1, ++s;
    // These bases decide primality for every 64-bit integer.
    for (uint64_t a : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) {
        if (a % n == 0)
            continue;
        uint64_t x = power(a % n, d);
        if (x == 1 || x == n - 1)
            continue;
        bool composite = true;
        for (unsigned i = 1; i < s && composite; i++) {
            x = mulmod(x, x);
            composite = x != n - 1;
        }
        if (composite)
            return false;
    }
    return true;
}

// Rows with the same incidence in every support and the same factors in
// every block are interchangeable. A group of n such rows has n + 1 states.
struct Group {
    Mask rows;
    unsigned size;
};
inline std::vector<Group> group_rows(const System &sys, Budget &budget) {
    std::vector<Mask> groups{ones(sys.rows)};
    auto split = [&](Mask s) {
        const auto n = groups.size();
        for (size_t j = 0; j < n; j++)
            if ((groups[j] & s) && (groups[j] & ~s)) {
                groups.push_back(groups[j] & s);
                groups[j] &= ~s;
            }
    };
    for (const auto &[block, copies] : sys.types) {
        budget.charge(block.mass.size() + sys.rows);
        for (const auto &[s, m] : block.mass) {
            if (groups.size() == sys.rows)
                break;
            budget.charge(groups.size());
            split(s);
        }
        std::map<Pair, Mask> by_factor;
        for (unsigned r = 0; r < sys.rows; r++)
            by_factor[block.factor[r]] |= Mask(1) << r;
        for (const auto &[f, rows] : by_factor)
            split(rows);
    }
    std::sort(groups.begin(), groups.end(), [](Mask a, Mask b) { return first(a) < first(b); });
    std::vector<Group> out;
    for (auto g : groups)
        out.push_back({g, population(g)});
    return out;
}

struct Plan {
    std::vector<Group> z, side[2];
    double states[2] = {1, 1}, zstates = 1;
    double work = 0; // operations on eight residues, for one pass
};
// A left set is the common non-neighbourhood of some rows, the right set
// the common non-neighbourhood of the left set. Every pair of sides that
// cannot be enlarged has this form.
inline Plan make_plan(const System &sys, const std::vector<Group> &groups, unsigned degree, Budget &budget) {
    const Mask all = ones(sys.rows);
    std::vector<Mask> apart; // rows no support shares with the group
    size_t terms = 0;
    for (const auto &[block, copies] : sys.types)
        terms += block.mass.size();
    for (const auto &g : groups) {
        budget.charge(terms);
        Mask other = all ^ g.rows;
        for (const auto &[block, copies] : sys.types)
            for (const auto &[s, m] : block.mass)
                if (s & g.rows)
                    other &= ~s;
        apart.push_back(other);
    }
    std::set<Mask> lefts{all};
    for (size_t i = 0; i < groups.size() && lefts.size() <= 32768; i++) {
        budget.charge(lefts.size());
        std::vector<Mask> before(lefts.begin(), lefts.end());
        for (auto l : before)
            lefts.insert(l & apart[i]);
    }
    const double types = double(sys.types.size());
    Plan best;
    best.work = -1;
    for (auto l : lefts) {
        budget.charge(groups.size());
        Mask r = all;
        for (size_t i = 0; i < groups.size(); i++)
            if (l & groups[i].rows)
                r &= apart[i];
        Plan p;
        for (const auto &g : groups) {
            if (g.rows & l) {
                p.side[0].push_back(g);
                p.states[0] *= g.size + 1;
            } else if (g.rows & r) {
                p.side[1].push_back(g);
                p.states[1] *= g.size + 1;
            } else {
                p.z.push_back(g);
                p.zstates *= g.size + 1;
            }
        }
        if (p.states[0] > double(1u << 20) || p.states[1] > double(1u << 20))
            continue;
        double per = 0;
        for (unsigned x = 0; x < 2; x++)
            per += p.states[x] * (degree + 2 * types * double(p.side[x].size())) + 3 * double(terms);
        p.work = p.zstates * per;
        if (best.work < 0 || p.work < best.work)
            best = std::move(p);
    }
    need(best.work >= 0, "no row split within the table limit");
    return best;
}

// Everything that does not depend on the prime.
struct Prepared {
    struct Term {
        uint32_t pos, pattern;
        Z mass;
    };
    struct Half {
        std::vector<Term> terms;
        std::vector<Mask> patterns; // distinct separator parts of the supports
    };
    // Factors of a group of n equal rows: unsupported off^n, supported with
    // m rows allowed on^m * off^(n-m).
    struct Powers {
        Z none;
        std::vector<Z> some;
        bool unit; // none == 1
    };
    struct Type {
        unsigned copies;
        Half half[2];
        std::vector<Powers> z, side[2];
    };
    Plan plan;
    std::vector<Type> types;
    unsigned degree = 1;
    std::vector<unsigned> stride;
    std::vector<Z> binomial; // by exponent tuple

    static Powers powers(const Pair &f, unsigned n) {
        Powers out;
        mpz_pow_ui(out.none.get_mpz_t(), f.off.get_mpz_t(), n);
        out.unit = out.none == 1;
        Z on = 1;
        for (unsigned m = 0; m <= n; m++) {
            Z off;
            mpz_pow_ui(off.get_mpz_t(), f.off.get_mpz_t(), n - m);
            out.some.push_back(on * off);
            on *= f.on;
        }
        return out;
    }
    Prepared(const System &sys, Plan chosen, Budget &budget) : plan(std::move(chosen)) {
        Mask region[2] = {0, 0}, zrows = 0;
        for (unsigned x = 0; x < 2; x++)
            for (const auto &g : plan.side[x])
                region[x] |= g.rows;
        for (const auto &g : plan.z)
            zrows |= g.rows;
        for (const auto &[block, copies] : sys.types) {
            budget.charge(block.mass.size() * (1 + plan.side[0].size() + plan.side[1].size()));
            Type type;
            type.copies = copies;
            stride.push_back(degree);
            degree *= copies + 1;
            for (const auto &g : plan.z)
                type.z.push_back(powers(block.factor[first(g.rows)], g.size));
            Z outside[2] = {1, 1}; // rows of one side, seen from the other
            for (unsigned x = 0; x < 2; x++)
                for (const auto &g : plan.side[x]) {
                    type.side[x].push_back(powers(block.factor[first(g.rows)], g.size));
                    outside[x] *= type.side[x].back().none;
                }
            std::map<Mask, uint32_t> ids[2];
            for (const auto &[s, m] : block.mass) {
                need(!(s & region[0]) || !(s & region[1]), "support on both sides");
                const unsigned x = (s & region[1]) ? 1 : 0;
                uint32_t pos = 0, step = 1;
                for (const auto &g : plan.side[x]) {
                    if (s & g.rows)
                        pos += step;
                    step *= g.size + 1;
                }
                auto [it, fresh] = ids[x].try_emplace(s & zrows, uint32_t(ids[x].size()));
                if (fresh)
                    type.half[x].patterns.push_back(s & zrows);
                type.half[x].terms.push_back({pos, it->second, m * outside[1 - x]});
            }
            types.push_back(std::move(type));
        }
        binomial.assign(1, 1);
        for (const auto &t : types) {
            const size_t base = binomial.size();
            binomial.resize(base * (t.copies + 1));
            for (unsigned j = 1; j <= t.copies; j++)
                for (size_t i = 0; i < base; i++)
                    binomial[j * base + i] = binomial[i] * as_mpz(choose(t.copies, j));
        }
    }
};

// The residues of the signed sum modulo eight primes.
class Residue {
    using Word = lanes::Word;
    const Prepared &prep;
    const lanes::Kernels &K;
    lanes::Moduli q;
    struct Level {
        std::vector<uint8_t> inside; // per pattern: contains the separator group
        Word none;
        std::vector<Word> some;
    };
    struct Half {
        std::vector<uint32_t> pos, pattern;
        std::vector<Word> mass;
        std::vector<Level> levels;           // separator groups
        std::vector<std::vector<Word>> coef; // [level][pattern]: product over groups >= level
    };
    struct Step {
        unsigned size;
        bool unit;
        Word none;
        std::vector<Word> some;
    };
    struct Type {
        Half half[2];
        std::vector<Step> steps[2];
    };
    std::vector<Type> types;
    std::vector<Word> sign[2];            // per side state
    Word sign_sum[2];
    std::vector<std::vector<Word>> zsign; // [level][digit]
    std::vector<std::vector<Word>> value; // [type][state]
    std::vector<std::vector<Word>> buffer;
    std::vector<Word> sums[2], binomial, scratch;
    size_t states = 0;

    Word enter(const Z &z) const {
        Word out;
        for (unsigned l = 0; l < lanes::width; l++) {
            const uint32_t p = q.p.v[l];
            out.v[l] = lanes::mul1(uint32_t(mpz_fdiv_ui(z.get_mpz_t(), p)), q.r2.v[l], p, q.ninv.v[l]);
        }
        return out;
    }
    Word signed_binomial(unsigned n, unsigned m) const {
        Z c;
        mpz_bin_uiui(c.get_mpz_t(), n, m);
        if ((n - m) & 1)
            c = -c;
        return enter(c);
    }
    void monomials(unsigned t, const Word *a, unsigned index, const Word &total, std::vector<Word> &out) {
        if (t == types.size()) {
            out[index] = total;
            return;
        }
        monomials(t + 1, a, index, total, out);
        Word *dst = buffer[t].data();
        for (unsigned e = 1; e <= prep.types[t].copies; e++) {
            Word s;
            K.multiply(dst, a, value[t].data(), states, q, s);
            monomials(t + 1, dst, index + e * prep.stride[t], s, out);
            a = dst;
        }
    }
    void side_sums(unsigned x) {
        states = sign[x].size();
        const auto &groups = prep.plan.side[x];
        for (size_t t = 0; t < types.size(); t++) {
            auto &v = value[t];
            const auto &h = types[t].half[x];
            std::memset(static_cast<void *>(v.data()), 0, states * sizeof(Word));
            K.scatter(v.data(), h.pos.data(), h.pattern.data(), h.mass.data(), h.coef[0].data(), h.pos.size(), q);
            size_t stride = 1;
            for (size_t g = 0; g < groups.size(); g++) {
                const auto &step = types[t].steps[x][g];
                K.spread(v.data(), states, stride, step.size, step.unit, step.none, step.some.data(), scratch.data(),
                         q);
                stride *= step.size + 1;
            }
        }
        monomials(0, sign[x].data(), 0, sign_sum[x], sums[x]);
    }

  public:
    Residue(const Prepared &prepared, const std::array<uint32_t, lanes::width> &primes, bool portable)
        : prep(prepared), K(lanes::kernels(portable)) {
        for (unsigned l = 0; l < lanes::width; l++) {
            const uint32_t p = primes[l];
            uint32_t inv = p; // Newton: p * inv == 1 mod 2^32
            for (int i = 0; i < 5; i++)
                inv *= 2 - p * inv;
            q.p.v[l] = p;
            q.ninv.v[l] = 0 - inv;
            q.one.v[l] = uint32_t((uint64_t(1) << 32) % p);
            q.r2.v[l] = uint32_t(uint64_t(q.one.v[l]) * q.one.v[l] % p);
        }
        const auto &plan = prep.plan;
        size_t largest = 0;
        for (unsigned x = 0; x < 2; x++) {
            sign[x].assign(1, q.one);
            for (const auto &g : plan.side[x]) {
                const size_t base = sign[x].size();
                sign[x].resize(base * (g.size + 1));
                for (unsigned m = g.size + 1; m-- > 0;) {
                    const Word c = signed_binomial(g.size, m);
                    for (size_t i = 0; i < base; i++)
                        sign[x][m * base + i] = lanes::mul(sign[x][i], c, q);
                }
            }
            sign_sum[x] = enter(0);
            for (const auto &w : sign[x])
                sign_sum[x] = lanes::add(sign_sum[x], w, q);
            largest = std::max(largest, sign[x].size());
            sums[x].resize(prep.degree);
        }
        for (const auto &g : plan.z) {
            zsign.emplace_back();
            for (unsigned m = 0; m <= g.size; m++)
                zsign.back().push_back(signed_binomial(g.size, m));
        }
        for (const auto &source : prep.types) {
            Type type;
            for (unsigned x = 0; x < 2; x++) {
                auto &h = type.half[x];
                for (const auto &term : source.half[x].terms) {
                    h.pos.push_back(term.pos);
                    h.pattern.push_back(term.pattern);
                    h.mass.push_back(enter(term.mass));
                }
                const auto &patterns = source.half[x].patterns;
                for (size_t g = 0; g < plan.z.size(); g++) {
                    Level level;
                    for (auto pattern : patterns)
                        level.inside.push_back((pattern & plan.z[g].rows) != 0);
                    level.none = enter(source.z[g].none);
                    for (const auto &c : source.z[g].some)
                        level.some.push_back(enter(c));
                    h.levels.push_back(std::move(level));
                }
                h.coef.assign(plan.z.size() + 1, std::vector<Word>(patterns.size(), q.one));
                for (size_t g = 0; g < plan.side[x].size(); g++) {
                    const auto &powers = source.side[x][g];
                    Step step{plan.side[x][g].size, powers.unit, enter(powers.none), {}};
                    for (const auto &c : powers.some)
                        step.some.push_back(enter(c));
                    type.steps[x].push_back(std::move(step));
                }
            }
            types.push_back(std::move(type));
        }
        value.assign(types.size(), std::vector<Word>(largest));
        buffer.assign(types.size(), std::vector<Word>(largest));
        scratch.resize(largest);
        for (const auto &c : prep.binomial)
            binomial.push_back(enter(c));
    }
    std::array<uint32_t, lanes::width> run() {
        const auto &plan = prep.plan;
        const size_t depth = plan.z.size();
        std::vector<unsigned> digit(depth);
        std::vector<Word> prefix(depth + 1, q.one); // sign of the separator digits >= level
        Word total = enter(0);
        size_t changed = depth;
        while (true) {
            // Refresh the products of the digits below the one that moved.
            for (size_t level = changed; level-- > 0;) {
                prefix[level] = lanes::mul(prefix[level + 1], zsign[level][digit[level]], q);
                for (auto &type : types)
                    for (auto &h : type.half) {
                        const auto &l = h.levels[level];
                        K.select(h.coef[level].data(), h.coef[level + 1].data(), l.inside.data(),
                                 l.some[digit[level]], l.none, h.coef[level].size(), q);
                    }
            }
            side_sums(0);
            side_sums(1);
            Word sub;
            K.pair(binomial.data(), sums[0].data(), sums[1].data(), prep.degree, q, sub);
            total = lanes::add(total, lanes::mul(sub, prefix[0], q), q);
            size_t level = 0;
            while (level < depth && digit[level] == plan.z[level].size)
                digit[level++] = 0;
            if (level == depth)
                break;
            ++digit[level];
            changed = level + 1;
        }
        std::array<uint32_t, lanes::width> out;
        for (unsigned l = 0; l < lanes::width; l++)
            out[l] = lanes::mul1(total.v[l], 1, q.p.v[l], q.ninv.v[l]);
        return out;
    }
};

struct Report {
    unsigned rows = 0, groups = 0, blocks = 0, types = 0, degree = 0, primes = 0;
    unsigned separator = 0, left = 0, right = 0;
    double work = 0;
};

// The integer numerator of a system, or a decline by exception.
inline Z solve(const System &sys, Budget &budget, Report &report, bool portable = false) {
    report.rows = sys.rows;
    report.types = unsigned(sys.types.size());
    need(sys.rows >= 1 && sys.rows <= max_selector_rows && !sys.types.empty(), "row count");
    unsigned degree = 1, blocks = 0;
    Mask seen = 0;
    for (const auto &[block, copies] : sys.types) {
        need(copies >= 1 && uint64_t(degree) * (copies + 1) <= 65536, "degree limit");
        degree *= copies + 1;
        blocks += copies;
        if (block.mass.empty())
            return 0;
        for (const auto &[s, m] : block.mass)
            seen |= s;
    }
    need(sys.types.size() <= 16, "block type limit");
    report.blocks = blocks;
    report.degree = degree;
    if (seen != ones(sys.rows) || sys.independent == 0)
        return 0; // a row without any support, or a contradictory free part
    const auto groups = group_rows(sys, budget);
    report.groups = unsigned(groups.size());
    auto plan = make_plan(sys, groups, degree, budget);
    report.separator = unsigned(plan.z.size());
    report.left = unsigned(plan.side[0].size());
    report.right = unsigned(plan.side[1].size());

    // |sum| <= prod_j F_j(all rows) for nonnegative weights. Otherwise bound
    // each of the 2^rows terms by the absolute values.
    Z bound = 1;
    for (const auto &[block, copies] : sys.types) {
        Z all = 0;
        for (const auto &[s, m] : block.mass) {
            Z term = abs(m);
            for (unsigned r = 0; r < sys.rows; r++) {
                const auto &f = block.factor[r];
                if (sys.nonnegative)
                    term *= ((s >> r) & 1) ? f.on : f.off;
                else
                    term *= abs(f.on) > abs(f.off) ? Z(abs(f.on)) : Z(abs(f.off));
            }
            all += term;
        }
        for (unsigned i = 0; i < copies; i++)
            bound *= all;
    }
    if (!sys.nonnegative)
        bound <<= sys.rows;
    bound = 2 * bound + 1; // room for the sign
    need(mpz_sizeinbase(bound.get_mpz_t(), 2) <= 32768, "prime budget");
    // Eight primes per pass; the last pass is filled with further primes.
    std::vector<uint32_t> primes;
    Z modulus = 1;
    for (uint32_t candidate = (uint32_t(1) << 31) - 1; modulus <= bound || primes.size() % lanes::width;
         candidate -= 2)
        if (is_prime(candidate)) {
            primes.push_back(candidate);
            modulus *= candidate;
        }
    report.primes = unsigned(primes.size());
    report.work = plan.work * double(primes.size() / lanes::width);
    need(report.work <= double(budget.remaining()), "work estimate above the limit");
    budget.charge(uint64_t(report.work));

    const Prepared prepared(sys, std::move(plan), budget);
    Z total = 0;
    for (size_t first = 0; first < primes.size(); first += lanes::width) {
        std::array<uint32_t, lanes::width> pass;
        std::copy_n(primes.begin() + first, lanes::width, pass.begin());
        const auto residues = Residue(prepared, pass, portable).run();
        for (unsigned l = 0; l < lanes::width; l++) {
            // Chinese remainder: total += r * (M/p) * ((M/p)^-1 mod p).
            const Z prime = pass[l], rest = modulus / prime;
            Z inverse;
            mpz_invert(inverse.get_mpz_t(), rest.get_mpz_t(), prime.get_mpz_t());
            total += rest * ((Z(residues[l]) * inverse) % prime);
        }
    }
    total %= modulus;
    if (2 * total > modulus)
        total -= modulus;
    need(abs(total) <= bound && (!sys.nonnegative || total >= 0), "residues outside the proven bound");
    return total * sys.independent;
}
} // namespace GanakInt::coverage::weighted
