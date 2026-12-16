// SPDX-License-Identifier: MIT
#pragma once
#include "equivalence.hpp"
#include "truth_table.hpp"
#include <array>
#include <cstdint>
#include <numeric>

// A bounded, transactional simplifier for exact ordinary and rational
// counting. All callers own a private normalized CNF with 1-based indices.
// A failed certification only skips a rewrite. A deadline abandons the copy.
namespace Structural::rewrite {
using Weights = std::vector<std::array<mpq_class,2>>;
using Clock = std::chrono::steady_clock;
struct Stop {};
struct Limit {
    Deadline end;
    size_t left = 12000000;
    void spend(size_t n=1) {
        if (n>left || ((left>>13)!=((left-n)>>13) && Clock::now()>=end)) throw Stop{};
        left-=n;
    }
};
inline bool order(int a,int b){return code(a)<code(b);}
inline void deduplicate(Clauses& cs) {
    for (auto& c:cs) std::sort(c.begin(),c.end(),order);
    std::sort(cs.begin(),cs.end());
    cs.erase(std::unique(cs.begin(),cs.end()),cs.end());
}

// Merge complementary cofactors (C v x) and (C v -x) into C without
// touching x elsewhere. Group by unsigned scope only as an accelerator.
// Recheck the entire literal vectors and the single differing sign.
// This may expose signed implications even at arbitrarily high fan-out.
inline bool coalesce(Clauses& cs,Limit& lim) {
    std::vector<std::pair<std::uint64_t,unsigned>> order;
    order.reserve(cs.size());
    for (unsigned j=0;j<cs.size();++j) {
        const auto& c=cs[j];
        if (c.size()<2 || c.size()>65) continue;
        lim.spend(c.size());
        std::uint64_t h=c.size();
        for (int x:c) h=h*0x9e3779b185ebca87ULL+unsigned(std::abs(x));
        order.emplace_back(h,j);
    }
    std::sort(order.begin(),order.end());
    bool changed=false;
    for (unsigned lo=0;lo<order.size();) {
        unsigned hi=lo+1;
        while (hi<order.size() && order[hi].first==order[lo].first) ++hi;
        if (hi-lo<=32) for (unsigned i=lo;i+1<hi;++i) {
            auto& a=cs[order[i].second];
            if (a.empty()) continue;
            for (unsigned j=i+1;j<hi;++j) {
                auto& b=cs[order[j].second];
                if (b.size()!=a.size()) continue;
                lim.spend(a.size());
                int diff=-1;
                for (unsigned k=0;k<a.size();++k) if (a[k]!=b[k]) {
                    if (diff!=-1 || a[k]!=-b[k]) {diff=-2;break;}
                    diff=int(k);
                }
                if (diff<0) continue;
                a.erase(a.begin()+diff);
                b.clear();
                changed=true;
                break;
            }
        }
        lo=hi;
    }
    if (changed) {
        std::erase_if(cs,[](const auto& c){return c.empty();});
        deduplicate(cs);
    }
    return changed;
}

// Strengthen C v -x to C when x v D is also present and D is contained
// in C. If C is false both signs of x would be required. This includes
// clauses split on an unrelated guard. Both witnesses must still exist.
inline bool strengthen(unsigned n,Clauses& cs,Limit& lim) {
    std::vector<std::vector<unsigned>> occur(2*n);
    for (unsigned j=0;j<cs.size();++j)
        for (int x:cs[j]) occur[code(x)].push_back(j);
    bool changed=false;
    for (auto& c:cs) {
        if (c.size()<2 || c.size()>32) continue;
        for (unsigned i=0;i<c.size();++i) {
            const int x=c[i];
            const auto& opp=occur[code(-x)];
            if (opp.empty() || opp.size()>24) continue;
            bool found=false;
            for (unsigned j:opp) {
                const auto& d=cs[j];
                lim.spend();
                if (d.size()>c.size() || !std::binary_search(d.begin(),d.end(),-x,order)) continue;
                found=true;
                for (int y:d) if (y!=-x && !std::binary_search(c.begin(),c.end(),y,order)) {
                    found=false; break;
                }
                if (found) {
                    // Same core on both sides: the newly shortened clause
                    // implies the other witness. Its old list entry may
                    // remain, since every use checks current membership.
                    if (d.size()==c.size()) cs[j].clear();
                    break;
                }
            }
            if (found) {
                c.erase(c.begin()+i);
                changed=true;
                break;
            }
        }
    }
    if (changed) {
        std::erase_if(cs,[](const auto& c){return c.empty();});
        deduplicate(cs);
    }
    return changed;
}

struct Formula {
    unsigned n;
    Clauses cs;
    Weights weights; // empty means every literal has weight one
    mpq_class scale=1;
    unsigned merged=0, determined=0, unused=0, strengthened=0;

    // Positive and negative literal weights can be unrelated. Collapse an
    // equivalence class by a product of the correctly oriented entries.
    bool merge() {
        std::vector<int> map;
        unsigned delta=aliases(n,cs,&map);
        if (!delta) return false;
        if (!weights.empty()) {
            Weights w(n,{1,1});
            for (unsigned v=1;v<map.size();++v) {
                const int y=map[v];
                for (int b=0;b<2;++b) w[std::abs(y)-1][b^(y<0)]*=weights[v-1][b];
            }
            weights.swap(w);
        }
        merged+=delta;
        deduplicate(cs);
        return true;
    }

    // Multiply independent choices by their sum. Determined variables were
    // already proved unique and are allowed here only with equal weights.
    bool compact(const std::vector<bool>& removed={}) {
        std::vector<int> map(n+1);
        for (const auto& c:cs) for (int x:c) map[std::abs(x)]=1;
        Weights w;
        unsigned new_n=0,free=0;
        for (unsigned v=1;v<=n;++v) {
            bool fixed=!removed.empty() && removed[v];
            if (map[v]) {
                if (fixed) throw Stop{};
                map[v]=int(++new_n);
                if (!weights.empty()) w.emplace_back(std::move(weights[v-1]));
            } else if (fixed) {
                ++determined;
                if (!weights.empty()) {
                    if (weights[v-1][0]!=weights[v-1][1]) throw Stop{};
                    scale*=weights[v-1][0];
                }
            } else {
                ++free;
                if (!weights.empty()) scale*=weights[v-1][0]+weights[v-1][1];
            }
        }
        if (weights.empty() && free) scale*=mpz_class(1)<<free;
        unused+=free;
        weights.swap(w);
        if (new_n==n) return false;
        for (auto& c:cs) for (int& x:c) x=(x>0?1:-1)*map[std::abs(x)];
        n=new_n;
        return true;
    }

    // For a pivot x, collect every occurrence (x v A_i), (-x v B_j).
    // Both choices of x extend an assignment iff ALL A_i and B_j hold.
    // Prove impossibility by unit propagation or by a small truth table.
    // Skipping an unknown pivot is always sound.
    bool unique(unsigned v,const std::vector<unsigned>& ids,std::vector<int>& assignment,
                std::vector<unsigned>& support,Limit& lim) const {
        support.clear();
        bool changed=true;
        while (changed) {
            changed=false;
            for (unsigned i:ids) {
                lim.spend(cs[i].size());
                int last=0;
                for (int x:cs[i]) {
                    unsigned a=unsigned(std::abs(x));
                    if (a==v || assignment[a]==-x) continue;
                    if (assignment[a]==x || last) { last=0x7fffffff; break; }
                    last=x;
                }
                if (!last) return true;
                if (last!=0x7fffffff) {
                    unsigned a=unsigned(std::abs(last));
                    assignment[a]=last;
                    support.push_back(a);
                    changed=true;
                }
            }
        }
        // Both pivot values are possible only on rows satisfying every
        // remaining disjunction after deleting the pivot. Allocate each
        // other variable a column on first sight. Unseen columns just
        // repeat assignments, so reducing the live table early is safe.
        constexpr unsigned bits=8;
        std::array<unsigned,bits> vars{};
        unsigned k=0;
        std::array<truth::Word,(1u<<bits)/64> both;
        both.fill(~truth::Word(0));
        for (unsigned i:ids) {
            lim.spend(1+cs[i].size());
            decltype(both) sat{};
            for (int x:cs[i]) {
                unsigned a=unsigned(std::abs(x));
                if (a==v || assignment[a]==-x) continue;
                if (assignment[a]==x) {sat.fill(~truth::Word(0));break;}
                unsigned p=0;
                while (p<k && vars[p]!=a) ++p;
                if (p==k) {
                    if (k==vars.size()) return false;
                    vars[k++]=a;
                }
                for (unsigned j=0;j<both.size();++j) {
                    auto w=truth::variable(p,j*64);
                    sat[j]|=x>0 ? w : ~w;
                }
            }
            truth::Word any=0;
            for (unsigned j=0;j<both.size();++j) any|=(both[j]&=sat[j]);
            if (!any) return true;
        }
        return false;
    }

    // Resolve only when the projected CNF does not grow. Simultaneously
    // eliminated pivots never share a clause, so resolvents cannot contain
    // another eliminated pivot. A tautological resolvent imposes no condition.
    bool eliminate(Limit& lim,unsigned width=256) {
        std::vector<std::vector<unsigned>> occ(n+1);
        for (unsigned i=0;i<cs.size();++i) {
            lim.spend(cs[i].size());
            for (int x:cs[i]) occ[std::abs(x)].push_back(i);
        }
        std::vector<bool> used(cs.size()),gone(n+1);
        std::vector<int> assignment(n+1);
        std::vector<unsigned> support;
        Clauses extra;
        unsigned count=0;
        std::vector<unsigned> pos,neg;
        for (unsigned v=1;v<=n;++v) {
            auto& ids=occ[v];
            if (ids.size()<2 || ids.size()>48 ||
                (!weights.empty() && weights[v-1][0]!=weights[v-1][1])) continue;
            if (std::any_of(ids.begin(),ids.end(),[&](unsigned i){return used[i];})) continue;
            pos.clear(); neg.clear();
            size_t volume=0;
            for (unsigned i:ids) {
                volume+=cs[i].size();
                (std::binary_search(cs[i].begin(),cs[i].end(),int(v),order)?pos:neg).push_back(i);
            }
            if (pos.empty() || neg.empty() || pos.size()*neg.size()>72 || volume>512) continue;
            bool determined_ok=unique(v,ids,assignment,support,lim);
            for (auto a:support) assignment[a]=0;
            if (!determined_ok) continue;
            Clauses add;
            size_t size=0;
            bool skip=false;
            for (unsigned i:pos) for (unsigned j:neg) {
                lim.spend(cs[i].size()+cs[j].size());
                if (skip) continue;
                std::vector<int> c;
                c.reserve(cs[i].size()+cs[j].size());
                std::set_union(cs[i].begin(),cs[i].end(),cs[j].begin(),cs[j].end(),
                               std::back_inserter(c),order);
                std::erase_if(c,[&](int x){return unsigned(std::abs(x))==v;});
                if (std::adjacent_find(c.begin(),c.end(),[](int a,int b){return a==-b;})!=c.end()) continue;
                if (c.empty()) throw Unsat{};
                if (c.size()>width || (size+=c.size())>volume || add.size()>=ids.size()) {skip=true;continue;}
                add.push_back(std::move(c));
            }
            if (skip) continue;
            for (unsigned i:ids) used[i]=true;
            for (auto& c:add) extra.push_back(std::move(c));
            gone[v]=true;
            ++count;
        }
        if (!count) return false;
        for (unsigned i=0;i<cs.size();++i) if (!used[i]) extra.push_back(std::move(cs[i]));
        cs.swap(extra);
        compact(gone);
        deduplicate(cs);
        return true;
    }
};
} // namespace Structural::rewrite
