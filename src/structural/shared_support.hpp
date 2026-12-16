// SPDX-License-Identifier: MIT
#pragma once
#include "rewrite.hpp"
#include "truth_table.hpp"
#include <bit>
#include <map>

namespace Structural::rewrite {
// Substitute several proved Boolean functions on a small common support
// simultaneously. No gate type or clause position is assumed. The caller
// owns a normalized CNF and discards this attempt on any Stop or Unsat.
namespace support_detail {
using Keys = std::vector<unsigned>;
using truth::Word;
struct Wire { unsigned v; Word table; };

// Look only for sufficient evidence of a total, single-valued function.
// Every collected clause is in the input. Additional clauses need not fit
// this small scope because the substitution below rewrites *all* uses.
inline bool certify(const Clauses& cs,const Keys& ids,unsigned v,const Keys& inputs,
                    Word& table,Limit& lim) {
    truth::Cofactors relation(int(v),inputs);
    for (unsigned id:ids) {
        const auto& c=cs[id];
        if (c.size()>inputs.size()+1) continue;
        lim.spend(1+c.size());
        // Other uses are preserved by the simultaneous substitution below.
        relation.include(c);
    }
    table=relation.when_true;
    return relation.functional();
}

// Different definitions can include different redundant control inputs.
// Discard a coordinate only after comparing both cofactors on every row.
inline void minimize(Keys& s,Word& table) {
    for (unsigned i=unsigned(s.size());i--;) {
        unsigned delta=1u<<i;
        if ((table^(table>>delta))&~truth::variable(i)&truth::valid(unsigned(s.size()))) continue;
        s.erase(s.begin()+i);
        Word smaller=0;
        for (unsigned b=0;b<(1u<<s.size());++b) {
            unsigned src=(b&(delta-1))|((b&~(delta-1))<<1);
            smaller|=((table>>src)&1)<<b;
        }
        table=smaller;
    }
}

// Emit G or F by covering the false rows of F with cubes. A cube grows
// only when every newly added assignment still falsifies F. The negated
// cube is a clause, with the original signed guard G appended unchanged.
inline bool emit(const Keys& s,const std::vector<int>& guard,Word good,Clauses& out,
                 size_t& remaining,size_t max_clauses,unsigned width,Limit& lim) {
    Word bad=truth::valid(unsigned(s.size()))&~good;
    while (bad) {
        lim.spend(1+s.size()+guard.size());
        unsigned b=std::countr_zero(bad);
        Word cube=Word(1)<<b;
        std::vector<int> c=guard;
        for (unsigned i=0;i<s.size();++i) {
            unsigned d=1u<<i;
            Word larger=cube|((b&d)?cube>>d:cube<<d);
            if (!(larger&good)) cube=larger;
            else c.push_back((b&d)?-int(s[i]):int(s[i]));
        }
        if (c.empty()) throw Unsat{};
        if (out.size()>=max_clauses || c.size()>width || c.size()>remaining) return false;
        remaining-=c.size();
        std::sort(c.begin(),c.end(),order);
        out.emplace_back(std::move(c));
        bad&=~cube;
    }
    return true;
}
} // namespace support_detail

inline bool shared_support(Formula& f,Limit& lim,unsigned width=256) {
    using namespace support_detail;
    std::vector<unsigned> degree(f.n+1),flags(f.n+1);
    for (const auto& c:f.cs) {
        lim.spend(c.size());
        for (int x:c) {
            unsigned v=unsigned(std::abs(x));
            ++degree[v];
            flags[v]|=x<0?1u:2u;
            if (c.size()>=3 && c.size()<=truth::inputs_per_word+1) flags[v]|=4;
        }
    }
    unsigned candidates=0;
    for (unsigned v=1;v<=f.n;++v) {
        if (flags[v]!=7 || degree[v]>24 ||
            (!f.weights.empty() && f.weights[v-1][0]!=f.weights[v-1][1])) flags[v]=0;
        else ++candidates;
    }
    if (candidates<2) return false;
    std::vector<Keys> occ(f.n+1);
    for (unsigned i=0;i<f.cs.size();++i) {
        lim.spend(f.cs[i].size());
        for (int x:f.cs[i]) if (flags[std::abs(x)]) occ[std::abs(x)].push_back(i);
    }
    std::map<Keys,std::vector<Wire>> groups;
    for (unsigned v=1;v<=f.n;++v) if (flags[v]) {
        std::vector<Keys> tried;
        for (unsigned i:occ[v]) {
            if (f.cs[i].size()<3 || f.cs[i].size()>truth::inputs_per_word+1) continue;
            Keys s;
            for (int x:f.cs[i]) if (unsigned(std::abs(x))!=v) s.push_back(unsigned(std::abs(x)));
            std::sort(s.begin(),s.end());
            if (std::find(tried.begin(),tried.end(),s)!=tried.end()) continue;
            tried.push_back(s);
            Word table;
            if (!certify(f.cs,occ[v],v,s,table,lim)) continue;
            minimize(s,table);
            if (s.empty()) continue;
            auto& g=groups[s];
            if (g.empty() || g.back().v!=v) g.push_back({v,table});
        }
    }
    std::vector<bool> used(f.cs.size()),gone(f.n+1);
    Clauses extra;
    bool changed=false;
    for (const auto& [s,g]:groups) {
        if (g.size()<2 || g.size()>16) continue;
        Keys ids;
        for (const auto& wire:g) ids.insert(ids.end(),occ[wire.v].begin(),occ[wire.v].end());
        if (std::any_of(ids.begin(),ids.end(),[&](unsigned i){return used[i];})) continue;
        std::sort(ids.begin(),ids.end());
        ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
        // (G or P) and (G or Q) equals G or (P and Q). Distinct guards
        // stay distinct, even if they overlap or use opposite literals.
        std::map<std::vector<int>,Word> guards;
        size_t volume=0;
        for (unsigned i:ids) {
            std::vector<int> guard;
            Word good=0;
            volume+=f.cs[i].size();
            lim.spend(1+f.cs[i].size()*(s.size()+g.size()));
            for (int x:f.cs[i]) {
                unsigned u=unsigned(std::abs(x));
                auto p=std::find(s.begin(),s.end(),u);
                Word bit;
                if (p!=s.end()) bit=truth::variable(unsigned(p-s.begin()));
                else {
                    auto w=std::find_if(g.begin(),g.end(),[&](const Wire& a){return a.v==u;});
                    if (w==g.end()) {guard.push_back(x);continue;}
                    bit=w->table;
                }
                good|=x>0?bit:~bit;
            }
            Word full=truth::valid(unsigned(s.size()));
            if ((good&full)==full) continue;
            std::sort(guard.begin(),guard.end(),order);
            guards.try_emplace(std::move(guard),full).first->second&=good;
        }
        Clauses add;
        bool ok=true;
        for (const auto& [guard,good]:guards)
            if (!emit(s,guard,good,add,volume,ids.size(),width,lim)) {ok=false;break;}
        if (!ok) continue;
        for (unsigned i:ids) used[i]=true;
        for (const auto& wire:g) gone[wire.v]=true;
        for (auto& c:add) extra.push_back(std::move(c));
        changed=true;
    }
    if (!changed) return false;
    for (unsigned i=0;i<f.cs.size();++i) if (!used[i]) extra.push_back(std::move(f.cs[i]));
    f.cs.swap(extra);
    f.compact(gone);
    return true;
}
// Shared control clauses can be buried in large binary graphs. Converge
// complementary cofactors on a bounded subformula first. A proof using
// this subset remains valid after conjoining every untouched clause.
inline bool coalesce_guards(Formula& f,Limit& lim) {
    Clauses local;
    for (const auto& c:f.cs) if (c.size()>2) {
        if (local.size()>=4096) return false;
        lim.spend(c.size());
        local.push_back(c);
        std::sort(local.back().begin(),local.back().end(),order);
    }
    unsigned rounds=0;
    while (rounds<5 && coalesce(local,lim)) ++rounds;
    if (!rounds) return false;
    f.strengthened+=rounds;
    std::erase_if(f.cs,[](const auto& c){return c.size()>2;});
    for (auto& c:local) f.cs.push_back(std::move(c));
    return true;
}
} // namespace Structural::rewrite
