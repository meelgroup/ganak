// SPDX-License-Identifier: MIT
#include "weighted_data.hpp"
#include "weighted_anchor.hpp"

namespace Petri {
namespace {
using namespace GanakInt::setcover;
// If every normalized literal pair depends only on its row and eligibility,
// a permutation with h eligible hits has a known weight. The ordinary slot
// DP already records h. No subset permanent or row omissions are needed.
struct RowMass {
    const Weights& weights;
    int q;
    bool symmetric=true;
    std::vector<std::array<int,2>> representative;

    RowMass(const Problem& p,const Weights& w):weights(w),q(p.q),representative(p.n,{-1,-1}) {
        for (int u=0;u<p.n;++u) if (w.special[u]) {
            for (int j=0;j<q;++j) {
                int& k=representative[u][bool(p.eligible[u]&bit(j))];
                if (k<0) k=u*q+j;
                else if (w.w[k]!=w.w[u*q+j]) {symmetric=false;return;}
            }
        }
    }

    static mpz_class power(const mpz_class& v,int n) {
        mpz_class result;
        mpz_pow_ui(result.get_mpz_t(),v.get_mpz_t(),n);
        return result;
    }

    mpz_class operator()(const Rule& r,int hits) const {
        if (r.weighted_row<0) return unit_mass(r,hits);
        const auto& ids=representative[r.weighted_row];
        const int eligible=std::popcount(r.eligible);
        const int optional=std::popcount(r.slots)-hits;
        check(hits>0 && hits<=eligible && optional>=0 && optional<=q-eligible);
        const auto& a=weights.w[ids[1]];
        // A free row may take any nonempty subset of its eligible hits.
        mpz_class z=power(a[0],eligible-hits);
        if (r.free) z*=power(a[0]+a[1],hits)-power(a[0],hits);
        else z*=power(a[1],hits);
        if (ids[0]>=0) {
            const auto& b=weights.w[ids[0]];
            z*=power(b[0],q-eligible-optional);
            z*=power(r.free ? b[0]+b[1] : b[1],optional);
        }
        return z;
    }
};

// A q-clique uses q different singleton slots. Assigning the actual labels
// to those slots is a bijection. A matrix entry (j,s) holds the product of
// factors induced by assigning label j to slot s. Sum over bijections by
// the subset recurrence for the permanent, with row coverage constraints.
class Labelings {
    const int q;
    const Weights& weights;
    std::vector<int> order;
    std::vector<mpz_class> dp;
    Budget budget;

    // At depth k the set of occupied slots is S. A prefix OR of length k
    // can now be checked. For an isolated unweighted row, count every
    // subset of its domain that meets S, including optional later slots.
    mpz_class permanent(const std::vector<mpz_class>& matrix,
                        const std::vector<Term>& guards,
                        const std::vector<Mask>& required) {
        dp[0] = 1;
        for (Mask s = 1; s < dp.size(); ++s) {
            if (!(s&4095)) weights.poll();
            const int j = std::popcount(s) - 1;
            mpz_class& v = dp[s];
            v = 0;
            if (required[j] & ~s) continue;
            budget.pay(j+1 + guards[j].size());
            mpz_class choices = 1;
            for (const auto& r : guards[j]) {
                if (!(s & r.slots)) { choices = 0; break; }
                if (r.free)
                    choices *= (1UL << std::popcount(r.slots))
                             - (1UL << std::popcount(r.slots & ~s));
            }
            if (choices == 0) continue;
            for (Mask t = s; t; t &= t-1) {
                const int k = std::countr_zero(t);
                const auto& a = dp[s ^ bit(k)];
                const auto& b = matrix[j*q + k];
                if (a != 0 && b != 0)
                    mpz_addmul(v.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
            }
            if (choices != 1) v *= choices;
        }
        return dp.back();
    }

public:
    Labelings(const Problem& p, const Weights& w) :
        q(p.q), weights(w), order(q)
    {
        weights.grow(dp,bit(q));
        budget.left = 150000000;
        budget.end = weights.deadline;
        // Nested eligibility sets become prefixes even after a permutation.
        std::iota(order.begin(), order.end(), 0);
        std::vector<int> freq(q);
        for (Mask m : p.eligible)
            for (; m; m &= m-1) ++freq[std::countr_zero(m)];
        std::stable_sort(order.begin(), order.end(),
            [&](int a, int b) { return freq[a] > freq[b]; });
    }

    mpz_class sum(const Term& term) {
        std::vector<Term> guards(q);
        std::vector<Mask> required(q);
        Term inclusion;
        std::vector<mpz_class> fixed(q*q, 1);
        budget.pay((1+term.size()) * q*q);
        for (const auto& r : term) {
            if (!r.free && r.weighted_row >= 0) {
                for (int j = 0; j < q; ++j) {
                    const auto& v = weights.w[r.weighted_row*q + order[j]];
                    for (int k = 0; k < q; ++k)
                        fixed[j*q + k] *= v[bool(r.slots & bit(k))];
                }
            }
            if (!r.free && std::has_single_bit(r.slots)) {
                const int k = std::countr_zero(r.slots);
                int last = 0;
                for (int j = 0; j < q; ++j) {
                    if (r.eligible & bit(order[j])) last = j;
                    else fixed[j*q + k] = 0;
                }
                // This slot must be used by the row's final eligible
                // label. Prune all later subsets that still lack it.
                required[last] |= r.slots;
                continue;
            }
            if (!r.free && r.eligible == mask(q)) continue;
            const int width = std::popcount(r.eligible);
            int i = 0;
            while (i < width && (r.eligible & bit(order[i]))) ++i;
            if (i == width && (!r.free || r.weighted_row < 0))
                guards[width-1].push_back(r);
            else
                inclusion.push_back(r);
        }
        // Inclusion-exclusion over weighted isolated rows and the few
        // coverage masks which did not become prefixes. In an omitted row
        // every eligible label is forced absent. Other labels remain free.
        check(inclusion.size() <= 10);
        const Mask subsets = bit(static_cast<int>(inclusion.size()));
        for (int j = 1; j < q; ++j) required[j] |= required[j-1];
        budget.pay((bit(q) + (1 + inclusion.size()) * q*q) * subsets);
        mpz_class answer = 0;
        for (Mask omitted = 0; omitted < subsets; ++omitted) {
            weights.poll();
            auto matrix = fixed;
            for (size_t i = 0; i < inclusion.size(); ++i) {
                const auto& r = inclusion[i];
                const bool forbid = omitted & bit(static_cast<int>(i));
                if (!r.free && !forbid) continue;
                for (int j = 0; j < q; ++j) {
                    const int label = order[j];
                    const bool ban = forbid && (r.eligible & bit(label));
                    for (int k = 0; k < q; ++k) {
                        auto& entry = matrix[j*q + k];
                        const bool member = r.slots & bit(k);
                        if (!r.free) {
                            if (member && ban) entry = 0;
                        } else if (r.weighted_row < 0) {
                            if (member && !ban) entry *= 2;
                        } else {
                            const auto& v = weights.w[r.weighted_row*q + label];
                            if (member && !ban) entry *= v[0] + v[1];
                            else entry *= v[0];
                        }
                    }
                }
            }
            const mpz_class part = permanent(matrix, guards, required);
            if (std::popcount(omitted) & 1) answer -= part;
            else answer += part;
        }
        return answer;
    }
};
} // namespace

std::optional<mpq_class> weighted_anchor(const Instance& in,Deadline end) {
    using namespace GanakInt::setcover;
    const auto& p = in.p;
    try {
        check_time(end);
        check(p.q<=p.n);
        conflicts<512>(p);
        const Weights weights(in,end);
        const RowMass mass(p,weights);
        check(mass.symmetric || p.q<=18);
        weights.poll();
        if (weights.scale==0) return mpq_class(0);
        Budget budget{.end=end};
        const auto poly=anchored(p,budget,&weights.special);
        if (mass.symmetric) {
            // Reserve room for two maps with GMP coefficients, including
            // the label permutation multiplicity and all active row counts.
            size_t bytes=160+p.n+p.q+(weights.total_bits+6*p.q+7)/8;
            size_t cap=std::min<size_t>(100000,(48u<<20)/bytes);
            try {
                auto z=sum_terms(poly,[&](const Term& t){return assign(p.q,t,budget,mass,cap);});
                mpq_class result=weights.scale*z;
                weights.poll();
                return result;
            } catch (const Decline&) {}
        }
        // Arbitrary pair matrices retain the dense subset recurrence.
        weights.poll();
        check(p.q<=18);
        check((uint64_t(weights.total_bits+640)<<p.q)<=(96ULL<<23));
        Labelings labels(p,weights);
        auto z=sum_terms(poly,[&](const Term& t){return labels.sum(t);});
        mpq_class result=weights.scale*z;
        weights.poll();
        return result;
    } catch (const Decline&) {
        return std::nullopt;
    } catch (const std::bad_alloc&) {
        return std::nullopt;
    }
}
} // namespace Petri
