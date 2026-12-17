// SPDX-License-Identifier: MIT
#pragma once
#include "compact.hpp"
#include "phase.hpp"

// Fully weighted circuits, including signed and complex prices. Each
// counted source tuple selects exactly one value for every recovered gate.
// A zero-price branch can be forbidden before composing any selectors.
namespace Structural::circuit {
inline std::optional<std::array<mpq_class,2>> priced(unsigned n,const Clauses& clauses,
    const WeightTable& weights,const WeightTable& imaginary,Deadline end,std::string& detail,
    Deadline extended={}) try {
    using elimination::Gaussian;
    using ResultPair=std::array<mpq_class,2>;
    need(n && n<=65536 && !clauses.empty() && clauses.size()<=250000 && sizeof(long)>=8);
    need(weights.size()==n && (imaginary.empty() || imaginary.size()==n));
    extended=std::min(extended,std::chrono::steady_clock::now()+std::chrono::seconds(600));
    Budget budget{end};
    budget.check();
    functional::Problem p{int(n),clauses,{},weights,imaginary.empty()?nullptr:&imaginary};
    functional::Net net(p,budget);
    net.peel(true);
    need(net.residual.size()<=net.order.size()*16);
    elimination::Prices<Gaussian> w;
    w.reserve(n);
    mpz_class denominator=1;
    auto zero=[&](){detail="weighted circuit zero";return ResultPair{0,0};};
    const std::array<mpq_class,2> none{};
    size_t bits=0;
    for (unsigned v=0;v<n;++v) {
        if (!(v&255)) budget.check();
        w.push_back(elimination::scaled_pair<Gaussian>(weights[v],
                    imaginary.empty()?none:imaginary[v],denominator));
        auto& pair=w.back();
        bits+=elimination::bits(pair[0])+elimination::bits(pair[1]);
        need(bits<=4000000);
        if (pair[0]==0 && pair[1]==0) return zero();
        if (pair[0]==0) net.pins.push_back(int(v+1));
        if (pair[1]==0) net.pins.push_back(-int(v+1));
    }
    if (!net.split()) return zero();
    Gaussian answer(1);
    auto parts=net.components([&](int v,bool b){answer*=w[v-1][b];},
                              [&](int v){answer*=w[v-1][0]+w[v-1][1];});
    if (answer==0) return zero();
    need(parts.size()*net.gates.size()<=100000000);
    unsigned width=0;
    for (const auto& part:parts) width=std::max(width,unsigned(part.sources.size()));
    unsigned compact=0,phase_count=0;
    for (const auto& part:parts) {
        budget.check();
        bool done=false;
        for (unsigned bound:{4u,2u,6u}) try {
            std::string info;
            answer*=functional::ConeTables(net,part,w,bound).count(info);
            done=true;
            ++compact;
            break;
        } catch (const elimination::Limit&) {
            budget.check();
        } catch (const Miss&) {
            budget.check();
        }
        if (!done) {
            // Reserve any extra time for the final fully certified part.
            auto last=(&part==&parts.back());
            answer*=phase::Sum(net,part,w).run(last?extended:Deadline{});
            ++phase_count;
        }
        if (answer==0) return zero();
    }
    budget.check();
    detail="weighted circuit parts="+std::to_string(parts.size())+
           " width="+std::to_string(width)+" compact="+std::to_string(compact)+
           " phase="+std::to_string(phase_count)+" residual="+std::to_string(net.residual.size());
    return ResultPair{elimination::rational(answer.r,denominator),
                      elimination::rational(answer.i,denominator)};
} catch (const Miss&) {return {};}
  catch (const Limit&) {return {};}
  catch (const elimination::Limit&) {return {};}
  catch (const std::bad_alloc&) {return {};}
} // namespace Structural::circuit
