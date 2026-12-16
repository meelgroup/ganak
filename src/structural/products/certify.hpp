// SPDX-License-Identifier: MIT
#pragma once
#include "common.hpp"
#include <bit>
#include <map>
#include <set>
#include <utility>

namespace Structural::products {
// Prove that, up to variable complementation and single-valued gates,
// the formula is exactly a system of minimal hitting set constraints.
struct Certify {
    Limit& limit;
    Clauses cs;
    std::vector<Row> occ, args;
    std::vector<int> sign;
    std::vector<bool> used;
    unsigned gates=0, free=0;

    Certify(unsigned n,const Clauses& clauses,Limit& budget)
        : limit(budget), cs(clauses), occ(2*n+2), args(2*n+2), sign(n+1) {
        for (auto& c:cs) {
            require(!c.empty());
            limit.tick(c.size());
            std::sort(c.begin(),c.end());
        }
        canonical(cs);
        used.resize(cs.size());
        for (int j=0;j<int(cs.size());++j) {
            limit.tick(cs[j].size());
            for (int x:cs[j]) occ[index(x)].push_back(j);
        }
    }

    // Find a signed product from the clauses containing -y. In the
    // common case all are (-y OR -a_i), possibly for many inputs.
    // Small alternate encodings may use longer clauses: with y true,
    // verify they allow exactly one input word by full enumeration.
    Row product(int y,const Row& neg) {
        Row literals;
        bool binary=true;
        for (int j:neg) {
            if (used[j] || cs[j].size()<2 || cs[j].size()>7) return {};
            binary&=cs[j].size()==2;
            if (!binary && neg.size()>64) return {};
            for (int a:cs[j]) if (a!=-y) {
                if (!args[index(a)].empty() || !args[index(-a)].empty()) return {};
                literals.push_back(-a);
            }
        }
        if (binary) return literals;
        for (int& x:literals) x=std::abs(x);
        canonical(literals);
        if (literals.size()>truth::inputs_per_word) return {};
        limit.tick((1u<<literals.size())*neg.size());
        truth::Cofactors relation(y,literals);
        for (int j:neg) if (!relation.include(cs[j])) return {};
        // This direction must identify exactly one allowed input word.
        // The caller independently verifies the reverse implication.
        if (!std::has_single_bit(relation.when_true)) return {};
        const int word=std::countr_zero(relation.when_true);
        for (size_t i=0;i<literals.size();++i) if ((word>>i)&1) literals[i]=-literals[i];
        return literals;
    }

    // Only consume y <=> AND_i !a_i: require (y OR a_1 ... a_k)
    // for the converse. Keep roots and outputs disjoint and allow
    // only positive uses of y. A flat pass tries no gate substitutions.
    void definitions(bool flat) {
        Row candidates;
        for (int v=1;v<int(sign.size());++v) {
            const auto& a=occ[index(v)];
            const auto& b=occ[index(-v)];
            if (a.empty() && b.empty()) { ++free; continue; }
            if (flat) continue;
            for (int y:{v,-v}) if (!occ[index(-y)].empty() && occ[index(y)].size()>=2)
                candidates.push_back(y);
            limit.tick(a.size()+b.size()+1);
        }
        std::sort(candidates.begin(),candidates.end(),[&](int x,int y){
            return occ[index(-x)].size()>occ[index(-y)].size();
        });
        std::vector<bool> root(sign.size());
        for (int y:candidates) {
            if (root[std::abs(y)] || !args[index(-y)].empty()) continue;
            const auto& neg=occ[index(-y)];
            limit.tick(1+neg.size());
            Row def=product(y,neg);
            if (def.empty()) continue;
            def.push_back(y);
            std::sort(def.begin(),def.end());
            auto it=std::lower_bound(cs.begin(),cs.end(),def);
            if (it==cs.end() || *it!=def || used[it-cs.begin()]) continue;
            used[it-cs.begin()]=true;
            for (int j:neg) used[j]=true;
            for (int a:def) if (a!=y) {
                args[index(y)].push_back(a);
                root[std::abs(a)]=true;
            }
            ++gates;
        }
    }

    // Orient roots so that each residual clause is either an edge (all
    // positive) or a minimality condition (all negative after expansion).
    void orient(bool flat) {
        Row queue;
        auto mark=[&](int x){
            int& s=sign[std::abs(x)];
            require(!s || s==x);
            if (!s) { s=x; queue.push_back(x); }
        };
        std::vector<bool> done=used;
        Row todo;
        for (int j=0;j<int(cs.size());++j) if (!used[j]) {
            auto& c=cs[j];
            bool support=false;
            for (int l:c) {
                require(args[index(-l)].empty());
                if (args[index(l)].empty()) continue;
                support=true;
                for (int a:args[index(l)]) mark(a);
                limit.tick(args[index(l)].size());
            }
            if (support) {
                for (int l:c) if (args[index(l)].empty()) mark(-l);
                done[j]=true;
            } else if (flat && c.size()!=2) {
                // In an ordinary graph all edges have size <=2.
                // Larger rows must express a minimality condition.
                for (int l:c) mark(c.size()==1?l:-l);
                done[j]=true;
            } else todo.push_back(j);
            limit.tick(c.size());
        }
        auto propagate=[&](){
            while (!queue.empty()) {
                int x=queue.back();
                queue.pop_back();
                for (int y:{x,-x}) for (int j:occ[index(y)]) if (!done[j]) {
                    for (int z:cs[j]) mark(y==x?z:-z);
                    done[j]=true;
                    limit.tick(cs[j].size());
                }
            }
        };
        propagate();
        std::sort(todo.begin(),todo.end(),[&](int i,int j){return cs[i].size()>cs[j].size();});
        for (int j:todo) if (!done[j]) {
            mark(cs[j][0]);
            propagate();
        }
    }

    Clauses extract(bool flat) {
        definitions(flat);
        orient(flat);
        Clauses edges;
        std::set<Sum> observed;
        size_t volume=0;
        for (int j=0;j<int(cs.size());++j) if (!used[j]) {
            Row edge;
            Sum sum;
            for (int l:cs[j]) {
                const auto& product=args[index(l)];
                if (!product.empty()) {
                    require((volume+=product.size())<=3000000);
                    Row t;
                    for (int a:product) t.push_back(std::abs(a));
                    std::sort(t.begin(),t.end());
                    sum.push_back(std::move(t));
                } else if (sign[std::abs(l)]==l) edge.push_back(std::abs(l));
                else {
                    require(sign[std::abs(l)]==-l);
                    sum.push_back({std::abs(l)});
                }
                limit.tick(product.size()+1);
            }
            if (sum.empty()) {
                std::sort(edge.begin(),edge.end());
                edges.push_back(std::move(edge));
            } else {
                require(edge.empty());
                canonical(sum);
                observed.insert(std::move(sum));
            }
        }
        require(!edges.empty());
        // A selected vertex v is necessary iff some incident edge E
        // has every other vertex unselected. Require the exact multiset
        // of constraints modulo duplicates. A degree-one vertex may
        // instead use separate binary exclusions with all its neighbors.
        std::vector<Row> inc(sign.size());
        for (int j=0;j<int(edges.size());++j) {
            size_t k=edges[j].size();
            require((volume+=k*k)<=5000000);
            for (int v:edges[j]) inc[v].push_back(j);
        }
        std::set<Sum> proved;
        for (int v=1;v<int(sign.size());++v) if (sign[v]) {
            require(!inc[v].empty());
            bool trivial=false;
            Sum s{{v}};
            for (int j:inc[v]) {
                if (edges[j].size()==1) { trivial=true; break; }
                Row t;
                for (int u:edges[j]) if (u!=v) t.push_back(u);
                s.push_back(std::move(t));
                limit.tick(edges[j].size());
            }
            if (trivial) continue;
            canonical(s);
            if (observed.count(s)) proved.insert(std::move(s));
            else {
                require(inc[v].size()==1);
                for (int u:edges[inc[v][0]]) if (u!=v) {
                    Sum pair{{std::min(v,u)},{std::max(v,u)}};
                    require(observed.count(pair));
                    proved.insert(std::move(pair));
                }
            }
        }
        require(proved.size()==observed.size());
        require(std::count(sign.begin(),sign.end(),0)==1+gates+free);
        return edges;
    }
};
} // namespace Structural::products
