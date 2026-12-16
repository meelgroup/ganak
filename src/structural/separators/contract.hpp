// SPDX-License-Identifier: MIT
#pragma once
#include "plan.hpp"

namespace Structural::separators {
// A table is keyed by assignments of the local boundary variables. The value
// counts extensions inside the subtree, including every variable that no
// longer occurs outside it. Counts need <=128 bits when n<=127.
// Every prefix of a product sum is nonnegative and no larger than the
// number of all assignments to the private variables of the parent.
struct Table {
    std::vector<uint32_t> tiny;
    std::vector<uint64_t> small;
    std::vector<Mask> large;
    Table() = default;
    Table(unsigned n, int local) {
        if (local < 32) tiny.resize(n);
        else if (local < 64) small.resize(n);
        else large.resize(n);
    }
    Mask at(unsigned i) const {
        if (!tiny.empty()) return tiny[i];
        return small.empty() ? large[i] : small[i];
    }
    void set(unsigned i, Mask value) {
        if (!tiny.empty()) tiny[i] = uint32_t(value);
        else if (small.empty()) large[i] = value;
        else small[i] = uint64_t(value);
    }
};

// For each assignment to common exposed bits, multiply the left (A,K)
// and right (K,B) matrices, summing the bits K disappearing at this join.
template<class T>
inline void product(std::vector<T>& output, const Table& l, const Table& r,
                    unsigned batches, unsigned A, unsigned K, unsigned B, Deadline end) {
    const unsigned checkMask = std::max(1u, (1u << 18) / B) - 1;
    for (unsigned i = 0; i < batches; ++i) {
        for (unsigned a = 0; a < A; ++a) {
            T* out = output.data() + (i*A+a)*B;
            for (unsigned k = 0; k < K; ++k) {
                if (!(((i*A+a)*K+k) & checkMask)) check(end);
                T factor = T(l.at((i*A+a)*K+k));
                if (!factor) continue;
                unsigned start = (i*K+k)*B;
                if (!r.tiny.empty()) {
                    for (unsigned b = 0; b < B; ++b) out[b] += factor * T(r.tiny[start+b]);
                } else if (r.small.empty()) {
                    for (unsigned b = 0; b < B; ++b) out[b] += factor * T(r.large[start+b]);
                } else {
                    for (unsigned b = 0; b < B; ++b) out[b] += factor * T(r.small[start+b]);
                }
            }
        }
    }
}

using Order = std::vector<int>;
// Axes are listed least significant first.
inline Order order(Mask low, Mask mid = 0, Mask high = 0) {
    Order dst;
    for (Mask m : {low,mid,high})
        for (; m; m &= m-1) dst.push_back(first(m));
    return dst;
}
inline unsigned restrict_bits(Mask x, const Order& keys) {
    unsigned code = 0;
    for (unsigned k = 0; k < keys.size(); ++k) code |= unsigned((x >> keys[k]) & 1) << k;
    return code;
}

struct Counter {
    const std::vector<Clause>& input;
    const Plan& plan;
    Deadline end;

    Table visit(int id, Mask assignment, const Order& target) const {
        check(end);
        const auto& p = plan.nodes[id];
        Mask open = p.open & ~plan.fixed;
        int local = bits(p.vars & ~(open | plan.fixed));
        unsigned size = 1u << bits(open);
        if (p.left < 0) {
            const auto& c = input[id];
            bool satisfied = ((assignment ^ c.forbidden) & c.vars & plan.fixed) != 0;
            Table dst(size, local);
            Mask extensions = Mask(1) << local;
            std::fill(dst.large.begin(), dst.large.end(), extensions);
            std::fill(dst.small.begin(), dst.small.end(), uint64_t(extensions));
            std::fill(dst.tiny.begin(), dst.tiny.end(), uint32_t(extensions));
            if (!satisfied) dst.set(restrict_bits(c.forbidden,target), extensions-1);
            return dst;
        }

        Mask l = plan.nodes[p.left].open & ~plan.fixed;
        Mask r = plan.nodes[p.right].open & ~plan.fixed;
        Mask a = l & ~r, b = r & ~l, both = l & r;
        Mask k = both & ~open, i = both & open;
        Table tmp;
        {
            auto lhs = visit(p.left, assignment, order(k,a,i));
            auto rhs = visit(p.right, assignment, order(b,k,i));
            unsigned batches = 1u << bits(i), A = 1u << bits(a), K = 1u << bits(k), B = 1u << bits(b);
            tmp = Table(size, local);
            if (local < 32) product(tmp.tiny,lhs,rhs,batches,A,K,B,end);
            else if (local >= 64) product(tmp.large,lhs,rhs,batches,A,K,B,end);
            else product(tmp.small,lhs,rhs,batches,A,K,B,end);
        }
        // Reorder only the output. Advancing j-1 to j toggles exactly the
        // low 1 + countr_zero(j) bits. Precompute their images in target.
        auto from = order(b,a,i);
        if (from == target) return tmp;
        unsigned flip[max_width]{};
        for (size_t j = 0; j < from.size(); ++j) {
            flip[j] = restrict_bits(Mask(1) << from[j], target);
            if (j) flip[j] |= flip[j-1];
        }
        Table dst(size, local);
        unsigned pos = 0;
        for (unsigned j = 0; j < size; ++j) {
            if (!(j & 65535)) check(end);
            if (j) pos ^= flip[std::countr_zero(j)];
            dst.set(pos,tmp.at(j));
        }
        return dst;
    }

    mpz_class run(unsigned n) const {
        Mask total = 0, slice = plan.fixed;
        for (;;) {
            total += visit(int(plan.nodes.size())-1, slice, {}).at(0);
            if (!slice) break;
            slice = (slice-1) & plan.fixed;
        }
        mpz_class result;
        mpz_import(result.get_mpz_t(),1,1,sizeof(total),0,0,&total);
        result <<= n - bits(plan.nodes.back().vars);
        return result;
    }
};
} // namespace Structural::separators
