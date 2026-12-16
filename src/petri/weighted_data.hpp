// SPDX-License-Identifier: MIT
#pragma once
#include "instance.hpp"
#include <bitset>

namespace Petri {

// All weighted kernels rely on a simple, undirected conflict graph.
// Check both directions before using compact masks or multiplying by zero.
template<int MaxRows>
std::vector<std::bitset<MaxRows>> conflicts(const Problem& p) {
    using namespace GanakInt::setcover;
    check(p.n>=1 && p.n<=MaxRows && p.q>=1 && p.q<=64);
    check(p.eligible.size()==size_t(p.n) && p.adj.size()==size_t(p.n));
    std::vector<std::bitset<MaxRows>> adj(p.n);
    for (int u=0;u<p.n;++u) {
        check(p.eligible[u] && !(p.eligible[u]&~mask(p.q)));
        for (int v:p.adj[u]) {
            check(v>=0 && v<p.n && u!=v && !adj[u][v]);
            adj[u].set(v);
        }
    }
    for (int u=0;u<p.n;++u) for (int v:p.adj[u]) check(adj[v][u]);
    return adj;
}

// Integer pair with a single denominator. The frontier counter keeps
// the denominator. Set-valued kernels also divide out the integer gcd.
inline mpz_class integer_pair(const std::array<mpq_class,2>& z,std::array<mpz_class,2>& out) {
    for (const auto& a:z)
        GanakInt::setcover::check(a.get_den()>0 && mpz_sizeinbase(a.get_num_mpz_t(),2)<=4096
                                 && mpz_sizeinbase(a.get_den_mpz_t(),2)<=4096);
    mpz_class d;
    mpz_lcm(d.get_mpz_t(),z[0].get_den_mpz_t(),z[1].get_den_mpz_t());
    for (int h=0;h<2;++h) out[h]=z[h].get_num()*(d/z[h].get_den());
    return d;
}

// Every assignment picks exactly one of each pair of literal weights,
// including cells outside a row's required subset. Extract the common
// rational scale once. All subsequent arithmetic is over signed integers.
struct Weights {
    std::vector<std::array<mpz_class, 2>> w;
    std::vector<bool> special; // row has a pair of unequal weights
    mpq_class scale = 1;
    size_t total_bits = 0, column_bits = 0;

    static size_t width(const mpz_class& v) {
        return mpz_sizeinbase(v.get_mpz_t(), 2);
    }

    const Deadline deadline;
    void poll() const { GanakInt::setcover::check_time(deadline); }

    // Reserving capacity is cheap. Constructing millions of GMP values
    // eagerly can consume a short invocation before any table work begins.
    void grow(std::vector<mpz_class>& values,size_t target) const {
        values.reserve(target);
        while (values.size()<target) {
            poll();
            values.resize(std::min(target,values.size()+4096));
        }
    }

    explicit Weights(const Instance& in,Deadline end=Deadline::max()):deadline(end) {
        poll();
        using GanakInt::setcover::check;
        const auto& p = in.p;
        check(p.n >= 1 && p.n <= 512 && p.q >= 1 && p.q <= 64);
        check(in.weights.size() == size_t(p.n * p.q));
        w.resize(in.weights.size());
        special.resize(p.n);
        for (int j = 0; j < p.q; ++j) {
            size_t column = 0;
            for (int u = 0; u < p.n; ++u) {
                if (!(u&63)) poll();
                const int k = u * p.q + j;
                const auto& z = in.weights[k];
                if (z[0] == 1 && z[1] == 1) {
                    w[k] = {1,1};
                    column += 2;
                    continue;
                }
                mpz_class d=integer_pair(z,w[k]), common;
                mpz_gcd(common.get_mpz_t(), w[k][0].get_mpz_t(), w[k][1].get_mpz_t());
                if (common == 0) { scale = 0; return; }
                // Extract a common sign even for negative constant pairs.
                if (w[k][0]<0 || (w[k][0]==0 && w[k][1]<0)) common=-common;
                if (common != 1 || d != 1) {
                    mpq_class factor(common, d);
                    factor.canonicalize();
                    scale *= factor;
                    check(width(scale.get_num()) + width(scale.get_den()) <= 262144);
                    w[k][0] /= common;
                    w[k][1] /= common;
                }
                if (w[k][0] != 1 || w[k][1] != 1) special[u] = true;
                column += std::max(width(w[k][0]), width(w[k][1])) + 1;
            }
            column_bits = std::max(column_bits, column);
            total_bits += column;
            check(total_bits <= 131072);
        }
    }
};
}
