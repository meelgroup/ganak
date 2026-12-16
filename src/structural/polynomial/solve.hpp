// SPDX-License-Identifier: MIT
#pragma once
#include "lower.hpp"

namespace Structural::polynomial {
// A conjunction of signed literals, or a partial assignment.
struct Bits {
    uint64_t pos=0, neg=0;
    uint64_t vars() const { return pos|neg; }
    Bits flip() const { return {neg,pos}; }
    Bits operator|(Bits b) const { return {pos|b.pos,neg|b.neg}; }
    Bits operator&(Bits b) const { return {pos&b.pos,neg&b.neg}; }
    Bits operator-(Bits b) const { return {pos&~b.pos,neg&~b.neg}; }
    bool conflict() const { return pos&neg; }
    static Bits atom(int lit) {
        uint64_t b=uint64_t(1)<<(lit/2);
        return (lit&1)?Bits{0,b}:Bits{b,0};
    }
    int first() const {
        return pos?2*std::countr_zero(pos):2*std::countr_zero(neg)+1;
    }
};

struct Search {
    Limit& limit;
    unsigned width=0;
    uint64_t nodes=0;
    mpz_class answer=0;
    Bits units;
    std::array<Bits,128> binary{};
    std::vector<std::array<Bits,128>> triple;
    std::vector<std::vector<Bits>> rest;
    std::vector<int> number;

    explicit Search(unsigned n, Limit& budget):limit(budget),triple(128),number(n+1,-1) {}

    int encode(int x) {
        int& i=number[std::abs(x)];
        if (i<0) {
            require(width<64);
            i=int(width++);
        }
        return i*2+(x<0);
    }

    void add(const Sum& s) {
        if (s.size()<=3 && std::all_of(s.begin(),s.end(),[](auto& t){return t.size()==1;})) {
            if (s.empty()) { units={1,1}; return; }
            for (size_t j=0; j<s.size(); ++j) {
                Bits lit=Bits::atom(encode(s[j][0]));
                Bits* row=&units;
                if (s.size()==2) row=&binary[encode(-s[1-j][0])];
                if (s.size()==3) {
                    int a=encode(-s[(j+1)%3][0]), b=encode(-s[(j+2)%3][0]);
                    row=&triple[a][b];
                    triple[b][a]=triple[b][a]|lit;
                }
                *row=*row|lit;
            }
            return;
        }
        auto& terms=rest.emplace_back();
        for (auto& t:s) {
            Bits mask;
            for (int l:t) mask=mask|Bits::atom(encode(l));
            if (!mask.conflict()) terms.push_back(mask);
        }
        std::stable_partition(terms.begin(),terms.end(),[](Bits t){return std::has_single_bit(t.vars());});
    }

    // Propagate flat clauses when a new literal is set, then require
    // every literal common to all surviving products in any sum.
    bool close(Bits& fixed, Bits pending) {
        for (;;) {
            if (pending.conflict() || (fixed|pending).conflict()) return false;
            pending=pending-fixed;
            while (pending.vars()) {
                int i=pending.first();
                Bits forced=binary[i];
                for (Bits old=fixed; old.vars();) {
                    int k=old.first();
                    forced=forced|triple[i][k];
                    old=old-Bits::atom(k);
                }
                fixed=fixed|Bits::atom(i);
                pending=(pending|forced)-fixed;
                if ((pending|fixed).conflict()) return false;
            }
            for (auto& sum:rest) {
                Bits common{~uint64_t(0),~uint64_t(0)};
                for (auto t:sum) {
                    if ((t|fixed).conflict()) continue;
                    common=common&t;
                    if (!(common-fixed).vars()) break;
                }
                if (common.conflict()) return false;
                pending=pending|(common-fixed);
                limit.tick(sum.size()+1);
            }
            if (!pending.vars()) return true;
        }
    }

    // Prefer a variable incident to many currently active ternaries,
    // with an extra preference for binary consequences.
    int choose(Bits fixed) {
        int best=-1,score=-1;
        for (unsigned v=0;v<width;++v) if (!((fixed.vars()>>v)&1)) {
            int cost=0;
            for (int i=2*v;i<=int(2*v+1);++i) {
                for (unsigned k=0;k<2*width;++k) {
                    Bits t=triple[i][k];
                    if (!t.vars()) continue;
                    Bits atom=Bits::atom(k);
                    if ((fixed|atom).conflict()) continue;
                    cost+=std::popcount((t-fixed).vars())*((fixed&atom).vars()?10:1);
                }
            }
            if (cost>score) score=cost,best=2*v;
        }
        return best;
    }

    void count(Bits fixed,Bits pending) {
        require(++nodes<=8000000);
        limit.tick(width*width+1);
        if (!close(fixed,pending)) return;
        int i=choose(fixed);
        if (i<0) { ++answer; return; }
        count(fixed,Bits::atom(i));
        count(fixed,Bits::atom(i^1));
    }
};

inline Result solve(unsigned n,const Clauses& cs,Deadline end,std::string& detail) {
    if (!n || n>100000 || cs.empty() || cs.size()>300000) return {};
    try {
        size_t volume=0, shortRows=0, wide=0;
        for (auto& c:cs) {
            shortRows+=c.size()>=2 && c.size()<=7;
            wide+=c.size()>=4;
            if ((volume+=c.size())>1500000) return {};
        }
        if (n>96 && (!wide || shortRows<n)) return {};
        require(std::chrono::steady_clock::now()<end);
        Limit limit{end};
        Lower lower(n,cs,limit);
        auto sums=lower.compile();
        auto merged=aliases(sums,n,limit);
        Search search(n,limit);
        for (auto& s:sums) {
            search.add(s);
            limit.tick(s.size()+1);
        }
        require(lower.gates+merged+search.width<=n);
        search.count({},search.units);
        require(std::chrono::steady_clock::now()<end);
        detail="tables="+std::to_string(lower.gates)+" aliases="+std::to_string(merged)+
               " roots="+std::to_string(search.width)+" nodes="+std::to_string(search.nodes);
        return mpz_class(search.answer << (n-lower.gates-merged-search.width));
    } catch (const Decline&) {} catch (const std::bad_alloc&) {}
    return {};
}
} // namespace Structural::polynomial
