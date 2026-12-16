// SPDX-License-Identifier: MIT
#pragma once
#include "api.hpp"
#include <algorithm>
#include <cstdlib>

namespace Structural::rewrite {
inline unsigned code(int x) { return 2u*(unsigned(std::abs(x))-1)+(x<0); }
struct Unsat {};
// SCCs in the binary implication graph certify signed aliases, including
// cycles without a single explicit equality pair. Reverse arcs out of x
// are complements of forward arcs out of ~x. Avoid recursive DFS.
inline unsigned aliases(unsigned& n, Clauses& clauses, std::vector<int>* remap=nullptr) {
    if (std::none_of(clauses.begin(),clauses.end(),[](auto& c){return c.size()==2;})) return 0;
    std::vector<std::vector<unsigned>> arcs(2*n);
    for (auto& c:clauses) if (c.size()==2) {
        auto a=code(c[0]),b=code(c[1]);
        arcs[a^1].push_back(b);
        arcs[b^1].push_back(a);
    }
    std::vector<unsigned> order,st,next(2*n),component(2*n,2*n);
    std::vector<bool> seen(2*n);
    for (unsigned v=0;v<2*n;++v) if (!seen[v]) {
        st.push_back(v);seen[v]=true;
        while (!st.empty()) {
            unsigned x=st.back();
            if (next[x]==arcs[x].size()) {order.push_back(x);st.pop_back();continue;}
            unsigned y=arcs[x][next[x]++];
            if (!seen[y]) {st.push_back(y);seen[y]=true;}
        }
    }
    for (auto it=order.rbegin();it!=order.rend();++it) {
        const auto v=*it;
        if (component[v]!=2*n) continue;
        component[v]=v;
        st.push_back(v);
        while (!st.empty()) {
            unsigned x=st.back();st.pop_back();
            for (auto t:arcs[x^1]) {
                unsigned y=t^1;
                if (component[y]==2*n) {component[y]=v;st.push_back(y);}
            }
        }
    }
    std::vector<int> literal(2*n);
    unsigned reduced=0;
    for (unsigned x=0;x<2*n;x+=2) {
        auto a=component[x],b=component[x^1];
        if (a==b) throw Unsat{};
        if (!literal[a]) {literal[a]=int(++reduced);literal[b]=-int(reduced);}
    }
    const unsigned saved=n-reduced;
    if (!saved) return 0;
    if (remap) {
        remap->resize(n+1);
        for (unsigned v=1;v<=n;++v) (*remap)[v]=literal[component[code(int(v))]];
    }
    n=reduced;
    for (auto& c:clauses) {
        for (int& x:c) x=literal[component[code(x)]];
        std::sort(c.begin(),c.end(),[](int a,int b){return code(a)<code(b);});
        c.erase(std::unique(c.begin(),c.end()),c.end());
    }
    std::erase_if(clauses,[](const auto& c){
        return std::adjacent_find(c.begin(),c.end(),[](int a,int b){return a==-b;})!=c.end();
    });
    return saved;
}

} // namespace Structural::rewrite
