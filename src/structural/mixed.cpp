// SPDX-License-Identifier: MIT
#include "mixed.hpp"
#include "finite/weighted.hpp"
#include <arjun/arjun.h>
#include <array>

namespace Structural {
using Pairs = std::vector<std::array<mpq_class,2>>;

std::optional<ExactPair> mixed(const ArjunNS::SimplifiedCNF& cnf, const RootFormula& input,
                             const Options& opts, int mode, Deadline end, std::string& route) try {
    const unsigned n = input.variables();
    const auto& rows = input.rows();
    if (cnf.nVars() != n || !input.supports_sets() || mode < 0 || mode > 2) return {};
    std::vector<bool> show(n);
    for (auto v : cnf.get_sampl_vars()) {
        if (v >= n || show[v]) return {};
        show[v] = true;
    }
    const bool full = cnf.get_sampl_vars().size() == n;
    Pairs weights, imag;
    if (mode != 0) weights.resize(n, {1,1});
    if (mode == 2) imag.resize(n, {0,0});
    size_t bits = 0;
    for (const auto& [v, w] : cnf.get_weights()) {
        // An optional projection variable can be priced under a different
        // contract. Leave such inputs to Arjun and the general counter.
        if (v >= n || !show[v] || !mode) return {};
        if ((v & 127) == 0 && std::chrono::steady_clock::now() >= end) return {};
        for (int b = 0; b < 2; ++b) {
            const auto* value = (b ? w.pos : w.neg).get();
            if (mode == 1) {
                auto p = dynamic_cast<const ArjunNS::FMpq*>(value);
                if (!p) return {};
                weights[v][b] = p->val;
            } else {
                auto p = dynamic_cast<const ArjunNS::FComplex*>(value);
                if (!p) return {};
                weights[v][b] = p->real;
                imag[v][b] = p->imag;
                bits += mpz_sizeinbase(p->imag.get_num_mpz_t(),2) + mpz_sizeinbase(p->imag.get_den_mpz_t(),2);
            }
            const auto& a = weights[v][b];
            bits += mpz_sizeinbase(a.get_num_mpz_t(),2) + mpz_sizeinbase(a.get_den_mpz_t(),2);
            if (bits > 4000000) return {};
        }
    }

    std::string info;
    if (full && mode == 1 && opts.finite && n <= 1024) {
        if (auto z = finite_weighted(n,rows,weights,end,info)) {
            route = "weighted-finite " + info;
            return ExactPair{*z,0};
        }
    }
    return {};
} catch (const std::bad_alloc&) {
    return {};
}
} // namespace Structural
