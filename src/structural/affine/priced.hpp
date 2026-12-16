// SPDX-License-Identifier: MIT
#pragma once
#include "image.hpp"
#include "../elimination.hpp"
#include "../mixed.hpp"
#include <map>

namespace Structural::parity {
using namespace elimination;

// Weight on XOR(S) can be encoded directly or by summing a single
// new bit h with prices [w0+w1,w0-w1] and sign (-1)^(h * XOR(S)).
// Divide by two for h. This keeps long parity constraints sparse.
template<class T>
std::optional<ExactPair> priced(const AffineImage& image,
        const std::vector<bool>& show,const Prices<mpq_class>& real,
        const Prices<mpq_class>& imag,Deadline end,std::string& route) {
    auto describe=[&] { return "affine-image rank "+std::to_string(image.rank); };
    if (image.inconsistent) {
        route="affine-image inconsistent";
        return ExactPair{0,0};
    }
    if (real.empty()) {
        route=describe();
        return ExactPair{mpz_class(1)<<image.rank,0};
    }
    mpz_class denominator=1;
    T scalar=1;
    std::map<Scope,std::array<T,2>> factors;
    for (unsigned v=0;v<show.size();++v) if (show[v]) {
        if (!(v&255)) require(std::chrono::steady_clock::now()<end);
        auto w=scaled_pair<T>(real[v],imag.empty()?std::array<mpq_class,2>{}:imag[v],denominator);
        if (image.offset[v]) std::swap(w[0],w[1]);
        const auto& support=image.support[v];
        if (support.empty() || w[0]==w[1]) {
            if (w[0]!=1) scalar*=w[0];
        } else {
            auto [it,inserted]=factors.try_emplace(support,w);
            if (!inserted) for (unsigned b=0;b<2;++b) it->second[b]*=w[b];
        }
    }
    Prices<T> axis(image.rank,{T(1),T(1)});
    std::erase_if(factors,[&](const auto& entry) {
        const auto& [vars,w]=entry;
        if (w[0]==w[1]) scalar*=w[0];
        else if (vars.size()==1)
            for (unsigned b=0;b<2;++b) axis[vars[0]][b]*=w[b];
        else if (w[0]+w[1]==0) {
            scalar*=w[0];
            for (unsigned x:vars) axis[x][1]*=T(-1);
        } else return false;
        return true;
    });
    if (scalar==0) {
        route=describe()+" zero";
        return ExactPair{0,0};
    }
    for (unsigned threshold:{4u,2u,1u}) try {
        require(std::chrono::steady_clock::now()<end);
        Prices<T> prices=axis;
        U storage=0;
        for (const auto& [vars,w]:factors) {
            if (vars.size()>threshold) {
                prices.push_back({w[0]+w[1],w[0]-w[1]});
                storage+=vars.size()*384;
            } else storage+=(1u<<vars.size())*(128+std::max(bits(w[0]),bits(w[1]))/4);
            require(storage<=64000000);
        }
        Counter<T> eval(end,prices.size(),prices);
        unsigned next=image.rank;
        for (const auto& [vars,w]:factors) {
            if (vars.size()>threshold) {
                for (auto v:vars) eval.table({v,next},{T(1),T(1),T(1),T(-1)});
                ++next;
            } else {
                std::vector<T> values;
                for (unsigned i=0;i<(1u<<vars.size());++i)
                    values.push_back(w[std::popcount(i)&1]);
                eval.table(vars,std::move(values));
            }
        }
        std::string info;
        auto answer=eval.run({},2,info);
        answer*=scalar;
        denominator<<=next-image.rank;
        route=describe()+" Walsh "+std::to_string(next-image.rank)+" "+info;
        if constexpr (std::is_same_v<T,Gaussian>)
            return ExactPair{rational(answer.r,denominator),rational(answer.i,denominator)};
        else return ExactPair{rational(answer,denominator),0};
    } catch (const Limit&) {}
    return {};
}
} // namespace Structural::parity
