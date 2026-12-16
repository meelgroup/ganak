// SPDX-License-Identifier: MIT
#pragma once
#include "projected.hpp"
#include "../elimination.hpp"

// Weighted simulation of a certified functional DAG with all variables
// counted. Each source assignment chooses exactly one gate extension.
// Denominators cancel outside the sum and no floating point is involved.
namespace Structural::circuit {
namespace pricing {
using elimination::Gaussian;
using Table=elimination::Prices<Gaussian>;
using Pair=std::array<Gaussian,2>;
using Coefficient=std::array<long,2>;

// For nonzero z, write z = i^k * w with real(w)>0 and imag(w)>=0.
// Branches can therefore share magnitudes up to arbitrary unit rotations.
inline int quadrant(Gaussian& z) {
    need(z!=0);
    int k=0;
    while (z.r<=0 || z.i<0) {
        z.r.swap(z.i);
        z.i=-z.i;
        ++k;
    }
    return k;
}

struct Group {
    V vars;
    std::vector<Gaussian> powers;
    // The local contribution depends only on how many selectors are true.
    void prepare(Gaussian low,Gaussian high,Budget& budget) {
        powers.resize(vars.size()+1);
        Gaussian a(1),b(1);
        for (size_t j=0;j<powers.size();++j) {
            if (!(j&31)) budget.check();
            powers[j]=a;
            a*=high;
        }
        for (size_t j=powers.size();j--;) {
            if (!(j&31)) budget.check();
            powers[j]*=b;
            b*=low;
        }
    }
};

struct Collector {
    Budget& budget;
    Table& table;
    std::vector<std::pair<int,int>> phase;
    std::vector<Group> groups;
    Gaussian constant{1},answer;
    // A dense coefficient array for small products of class cardinalities.
    // For many unrelated weights, sort a bounded batch of sparse tuples.
    // Equal prefixes are factored in the exact sum before multiplication.
    std::vector<Coefficient> dense;
    std::vector<uint16_t> rows;
    std::vector<uint8_t> units;
    std::vector<Word> selectors;
    unsigned batch=0;
    int offset=0;
    explicit Collector(Budget& b,Table& t):budget(b),table(t) {}

    void prepare(const functional::Part& part) {
        std::map<std::array<mpz_class,4>,V> classes;
        auto add=[&](int v) {
            auto& w=table[v-1];
            int a=quadrant(w[0]),b=quadrant(w[1]);
            offset=(offset+a)&3;
            if (a!=b) phase.emplace_back(v,(4+b-a)&3);
            auto first=std::tie(w[0].r,w[0].i),second=std::tie(w[1].r,w[1].i);
            if (first==second) {
                if (w[0]!=1) constant*=w[0];
                return;
            }
            if (first>second) {
                std::swap(w[0],w[1]);
                v=-v;
            }
            classes[{w[0].r,w[0].i,w[1].r,w[1].i}].push_back(v);
        };
        for (int v:part.sources) add(v);
        for (int v:part.observe) add(v);
        need(classes.size()<=512);
        constexpr size_t dense_limit=262144;
        size_t states=1,bits=0;
        for (auto& [key,vars]:classes) {
            Pair z{Gaussian(key[0],key[1]),Gaussian(key[2],key[3])};
            size_t k=vars.size();
            need(k<65536);
            bits+=k*(k+1)*std::max(elimination::bits(z[0]),elimination::bits(z[1]));
            need(bits<=(1ull<<28));
            groups.push_back({std::move(vars),{}});
            groups.back().prepare(z[0],z[1],budget);
            if (states<=dense_limit) states*=k+1;
        }
        selectors.resize(part.sources.size()+part.observe.size());
        if (states<=dense_limit) dense.resize(states);
        else {
            // Keep the most expensive products near the shared prefix.
            std::stable_sort(groups.begin(),groups.end(),[](auto& a,auto& b) {
                return elimination::bits(a.powers.front())>elimination::bits(b.powers.front());
            });
            batch=unsigned(std::min<size_t>(65536,4000000/groups.size()));
            rows.reserve(batch*groups.size());
            units.reserve(batch);
        }
    }

    void include(const Gaussian& value,const Coefficient& coefficient) {
        if (coefficient[0]==0 && coefficient[1]==0) return;
        answer=answer+value*Gaussian(coefficient[0],coefficient[1]);
    }

    Gaussian reduce(const V& order,size_t i,size_t end,size_t depth) {
        if (depth==groups.size()) {
            Coefficient c{};
            for (;i<end;++i) {
                int k=units[order[i]];
                c[k&1]+=k&2?-1:1;
            }
            return {c[0],c[1]};
        }
        if (!(depth&31)) budget.check();
        auto at=[&](size_t k){return rows[order[k]*groups.size()+depth];};
        Gaussian sum;
        while (i<end) {
            size_t j=i+1;
            while (j<end && at(i)==at(j)) ++j;
            auto term=reduce(order,i,j,depth+1);
            if (term!=0) sum=sum+term*groups[depth].powers[at(i)];
            i=j;
        }
        return sum;
    }
    void flush() {
        if (units.empty()) return;
        budget.check();
        V order(units.size());
        std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[&](int a,int b) {
            auto x=rows.data()+a*groups.size(),y=rows.data()+b*groups.size();
            return std::lexicographical_compare(x,x+groups.size(),y,y+groups.size());
        });
        answer=answer+reduce(order,0,order.size(),0);
        rows.clear();
        units.clear();
    }

    template<class Read>
    void emit(Word lanes,Read read) {
        Word low=Word(0)-(offset&1),high=Word(0)-(offset>>1);
        // Sum all conditional unit rotations modulo four on two bit planes.
        for (auto [v,k]:phase) {
            Word x=read(v);
            if (k&1) {
                high^=low&x;
                low^=x;
            }
            if (k&2) high^=x;
        }
        if (groups.empty()) {
            dense[0][0]+=std::popcount(lanes&~low&~high)-std::popcount(lanes&~low&high);
            dense[0][1]+=std::popcount(lanes&low&~high)-std::popcount(lanes&low&high);
            return;
        }
        unsigned j=0;
        for (const auto& g:groups) for (int v:g.vars)
            selectors[j++]=v<0?~read(-v):read(v);
        for (;lanes;lanes&=lanes-1) {
            unsigned bit=std::countr_zero(lanes);
            unsigned k=((low>>bit)&1)+2*((high>>bit)&1);
            unsigned key=0;
            j=0;
            for (const auto& g:groups) {
                unsigned n=0;
                for (auto end=j+g.vars.size();j<end;++j) n+=(selectors[j]>>bit)&1;
                if (dense.empty()) rows.push_back(uint16_t(n));
                else key=key*unsigned(g.powers.size())+n;
            }
            if (!dense.empty()) dense[key][k&1]+=k&2?-1:1;
            else {
                units.push_back(uint8_t(k));
                if (units.size()==batch) flush();
            }
        }
        budget.check();
    }

    Gaussian get() {
        flush();
        for (size_t i=0;i<dense.size();++i) {
            if (!(i&31)) budget.check();
            if (!dense[i][0] && !dense[i][1]) continue;
            size_t j=i;
            Gaussian value(1);
            for (auto g=groups.rbegin();g!=groups.rend();++g) {
                value*=g->powers[j%g->powers.size()];
                j/=g->powers.size();
            }
            include(value,dense[i]);
        }
        return answer*constant;
    }
};
} // namespace pricing

inline std::optional<std::array<mpq_class,2>> priced(unsigned n,const Clauses& clauses,
    const WeightTable& weights,const WeightTable& imaginary,Deadline end,std::string& detail) try {
    using namespace pricing;
    using ResultPair=std::array<mpq_class,2>;
    need(n && n<=65536 && !clauses.empty() && clauses.size()<=250000 && sizeof(long)>=8);
    need(weights.size()==n && (imaginary.empty() || imaginary.size()==n));
    Budget budget{end};
    budget.check();
    functional::Problem p{int(n),clauses,{},weights,imaginary.empty()?nullptr:&imaginary};
    functional::Net net(p,budget);
    net.peel();
    Table w;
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
    need(width<=34);
    for (const auto& part:parts) {
        budget.check();
        Collector sum(budget,w);
        sum.prepare(part);
        functional::Packed(net,part).visit([&](Word bits,auto read){sum.emit(bits,read);});
        answer*=sum.get();
        if (answer==0) return zero();
    }
    budget.check();
    detail="weighted circuit parts="+std::to_string(parts.size())+
           " width="+std::to_string(width);
    return ResultPair{elimination::rational(answer.r,denominator),
                      elimination::rational(answer.i,denominator)};
} catch (const Miss&) {return {};}
  catch (const Limit&) {return {};}
  catch (const elimination::Limit&) {return {};}
  catch (const std::bad_alloc&) {return {};}
} // namespace Structural::circuit
