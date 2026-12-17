// SPDX-License-Identifier: MIT
#include "mixed.hpp"
#include "affine/priced.hpp"
#include "finite/weighted.hpp"
#include "binary/solve.hpp"
#include <arjun/arjun.h>
#include <array>
#include <type_traits>
#include "elimination.hpp"
#include "equivalence.hpp"
#include "circuit/witness.hpp"
#include "circuit/priced.hpp"

namespace Structural {
using Pairs = std::vector<std::array<mpq_class,2>>;

namespace {
using namespace elimination;
using Clock = std::chrono::steady_clock;

// Preserve the units themselves. An assigned visible variable is still
// priced, even when no other clause mentions it. A hidden unit has value 1.
void propagate(unsigned n, Clauses& rows, Deadline end) {
    std::vector<std::vector<unsigned>> occur(2*n);
    std::vector<int> assigned(n+1), queue;
    std::vector<unsigned> left(rows.size());
    auto enqueue=[&](int x) {
        auto& p=assigned[std::abs(x)];
        if (p==-x) throw rewrite::Unsat{};
        if (!p) { p=x; queue.push_back(x); }
    };
    for (unsigned i=0;i<rows.size();++i) {
        const auto& c=rows[i];
        if (c.empty()) throw rewrite::Unsat{};
        if (c.size()==1) enqueue(c.front());
        else {
            left[i]=c.size();
            for (int x:c) occur[rewrite::code(x)].push_back(i);
        }
    }
    for (size_t j=0;j<queue.size();++j) {
        if (!(j&511)) require(Clock::now()<end);
        for (auto i:occur[rewrite::code(-queue[j])]) if (--left[i]<=1) {
            if (!left[i]) throw rewrite::Unsat{};
            for (int x:rows[i]) if (assigned[std::abs(x)]!=-x) {
                enqueue(x);
                break;
            }
        }
    }
    if (queue.empty()) return;
    std::erase_if(rows,[&](auto& c) {
        if (std::any_of(c.begin(),c.end(),[&](int x){return assigned[std::abs(x)]==x;}))
            return true;
        std::erase_if(c,[&](int x){return assigned[std::abs(x)]==-x;});
        if (c.empty()) throw rewrite::Unsat{};
        return false;
    });
    for (int x:queue) rows.push_back({x});
}

template<class T>
std::optional<ExactPair> contract(unsigned n, const Clauses& rows,
    const std::vector<bool>& show, const Pairs& real, const Pairs& imag,
    Deadline end, std::string& route) {
    if (n>65536 || rows.size()>300000 || Clock::now()>=end) return {};
    Clauses cs=rows;
    propagate(n,cs,end);
    std::vector<int> map;
    unsigned reduced=n;
    if (rewrite::aliases(reduced,cs,&map)) propagate(reduced,cs,end);
    // Each signed equivalence class represents one observable choice iff
    // it contains at least one requested variable. Only those variables
    // contribute prices. Do not divide by 2 for an existential alias.
    Prices<T> w(reduced,{T(1),T(1)});
    std::vector<bool> hidden(reduced,true);
    mpz_class denominator=1;
    for (unsigned v=0;v<n;++v) {
        if (!(v&255)) require(Clock::now()<end);
        if (!show[v]) continue;
        int y=map.empty() ? int(v+1) : map[v+1];
        const auto target=unsigned(std::abs(y)-1);
        hidden[target]=false;
        if (real.empty()) continue;
        const auto pair=scaled_pair<T>(real[v],imag.empty()?std::array<mpq_class,2>{}:imag[v],denominator);
        for (unsigned b=0;b<2;++b) w[target][b^(y<0)]*=pair[b];
    }
    for (unsigned threshold : {5u,3u,2u}) {
        if (Clock::now()>=end) break;
        try {
            std::string info;
            auto z=Counter<T>(end,reduced,w,hidden).run(cs,threshold,info);
            route=info+" aliases "+std::to_string(n-reduced);
            if constexpr (std::is_same_v<T,Gaussian>)
                return ExactPair{rational(z.r,denominator),rational(z.i,denominator)};
            else return ExactPair{rational(z,denominator),0};
        } catch (const Limit&) {}
    }
    return {};
}
} // namespace

std::optional<ExactPair> mixed(const ArjunNS::SimplifiedCNF& cnf, const RootFormula& input,
                             const Options& opts, int mode, Deadline end, std::string& route, Deadline extended) try {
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
    if (mode!=2 && opts.finite && input.width()<=2 && n<=4096) {
        if (auto z=binary::priced(n,rows,show,weights,end,info,extended)) {
            route=info;
            return ExactPair{*z,0};
        }
    }
    if (full && mode == 1 && opts.finite && n <= 1024) {
        if (auto z = finite_weighted(n,rows,weights,end,info,extended)) {
            route = "weighted-finite " + info;
            return ExactPair{*z,0};
        }
    }
    if (opts.affine && input.width()<=16 && input.literals()<=1000000) {
        if (auto image=affine_image(n,rows,show,end)) {
            auto z=mode==2 ? parity::priced<Gaussian>(*image,show,weights,imag,end,route)
                           : parity::priced<mpz_class>(*image,show,weights,imag,end,route);
            if (z) return z;
        }
    }
    if (mode!=2 && opts.circuit && input.width()<=truth::inputs_per_word+1) {
        if (auto z=circuit::projected(n,rows,show,weights,end,route))
            return ExactPair{*z,0};
    }
    if (full && mode && opts.circuit && input.width()<=truth::inputs_per_word+1) {
        if (auto z=circuit::priced(n,rows,weights,imag,end,route,extended))
            return ExactPair{(*z)[0],(*z)[1]};
    }
    if (!full && mode!=2 && opts.circuit) {
        Clauses reduced=rows;
        propagate(n,reduced,end);
        if (auto z=circuit::witnesses::solve(reduced,show,weights,end,route))
            return ExactPair{*z,0};
    }
    if (!full && mode!=2 && opts.finite && n<=1024 && Clock::now()<end) {
        if (auto z=finite_projected(n,rows,show,weights,end,info,extended)) {
            route="projected-finite "+info;
            return ExactPair{*z,0};
        }
    }
    if (!opts.guarded) return {};
    if (mode==2) return contract<Gaussian>(n,rows,show,weights,imag,end,route);
    return contract<mpz_class>(n,rows,show,weights,imag,end,route);
} catch (const rewrite::Unsat&) {
    route="contradiction";
    return ExactPair{0,0};
} catch (const elimination::Limit&) {
    return {};
} catch (const std::bad_alloc&) {
    return {};
}
} // namespace Structural
