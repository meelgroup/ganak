// SPDX-License-Identifier: MIT
#pragma once
#include "../api.hpp"
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <unordered_map>

namespace Structural::sequence {
struct Decline {};
inline void require(bool test) { if (!test) throw Decline{}; }
using Mask=uint64_t;
inline Mask bit(int i) { return Mask(1)<<i; }
using Row=std::vector<int>;

// Injective sequences over a finite directed relation. Once a choice
// has been made it cannot appear again. A choice unable to reach the
// goal through the remaining choices cannot belong to a continuation.
struct Relation {
    Deadline end;
    int start=-1,goal=-1;
    unsigned free=0;
    std::vector<Mask> before,neighbors;
    std::vector<std::vector<Mask>> after;
    bool timed=false;
    std::vector<std::unordered_map<Mask,mpz_class>> memo;
    uint64_t nodes=0,entries=0;

    explicit Relation(Deadline deadline):end(deadline) {}

    mpz_class count(int current,Mask unused,size_t position) {
        if ((++nodes&4095)==0)
            require(nodes<=20000000 && std::chrono::steady_clock::now()<end);
        if (current==goal) return 1;
        if (position==after.size()) return 0;
        // Every intermediate choice needs two distinct neighbors:
        // its predecessor and its successor. Peel vertices that can
        // never be internal, retaining both possible endpoints.
        Mask pending=unused&~bit(goal);
        while (pending) {
            int v=std::countr_zero(pending);
            pending&=pending-1;
            Mask around=neighbors[v]&(unused|bit(current));
            if ((around&(around-1))==0) {
                unused^=bit(v);
                pending|=around&unused&~bit(goal);
            }
        }
        // The union of all incoming relations is a safe upper bound
        // on reachability even when each step has its own relation.
        Mask live=bit(goal);
        for (Mask q=live;q;) {
            int v=std::countr_zero(q);
            Mask add=before[v]&unused&~live;
            q=((q-1)&q)|add;
            live|=add;
        }
        Mask next=after[position][current]&live;
        if (!next) return 0;
        auto& table=memo[current+(timed?position*before.size():0)];
        auto it=table.find(live);
        if (it!=table.end()) return it->second;
        mpz_class total(0);
        for (;next;next&=next-1) {
            int v=std::countr_zero(next);
            total+=count(v,live^bit(v),position+1);
        }
        if (entries<2000000) {
            table.emplace(live,total);
            ++entries;
        }
        return total;
    }

    mpz_class run() {
        int n=int(before.size());
        // A stationary relation with at least n positions cannot
        // exhaust the horizon early: at most n distinct choices fit.
        neighbors=before;
        for (int v=0;v<n;++v)
            for (int u=0;u<n;++u) if (before[v]&bit(u)) neighbors[u]|=bit(v);
        timed=after.size()+1<before.size();
        for (auto& step:after) if (step!=after.front()) timed=true;
        memo.resize(timed?n*after.size():n);
        Mask all=~Mask(0)>>(64-n);
        return count(start,all^bit(start),0);
    }
};

// Infer one choice dimension and one ordered position dimension of
// pairwise exclusions. Variable IDs, literal signs and order play no
// semantic role. Guesses about orientation or partitions are accepted
// only after checking every clause of the resulting relation.
inline Relation extract(unsigned n,const Clauses& clauses,Deadline end) {
    Relation rel(end);
    Row balance(n+1);
    Clauses cs=clauses;
    for (auto& c:cs) {
        require(!c.empty());
        std::sort(c.begin(),c.end());
    }
    std::sort(cs.begin(),cs.end());
    cs.erase(std::unique(cs.begin(),cs.end()),cs.end());
    for (auto& c:cs) if (c.size()==2)
        for (int l:c) balance[std::abs(l)]+=l>0?1:-1;

    int unit=0;
    Row terminal,variables;
    std::vector<bool> seen(n+1),finish(n+1);
    Clauses exclude(n+1);
    std::vector<Clauses> supports(n+1);
    for (auto& c:cs) {
        int x=0,neg=0;
        for (int& l:c) {
            int v=std::abs(l);
            if (!seen[v]) { seen[v]=true; variables.push_back(v); }
            if (balance[v]>0) l=-l;
            if (l<0) { ++neg; x=-l; }
        }
        if (neg==2 && c.size()==2) {
            exclude[-c[0]].push_back(-c[1]);
            exclude[-c[1]].push_back(-c[0]);
        } else if (neg==1 && c.size()>=2) {
            auto& prev=supports[x].emplace_back();
            for (int v:c) if (v>0) prev.push_back(v);
        } else if (!neg && c.size()==1) {
            require(!unit);
            unit=c[0];
        } else {
            require(!neg && terminal.empty());
            terminal=c;
            for (int v:c) finish[v]=true;
        }
    }
    require(unit && !finish[unit] && terminal.size()>=2 && terminal.size()<=128);
    rel.free=n-unsigned(variables.size());
    const int length=int(terminal.size());
    const int choices=int(variables.size())/length;
    require(choices>=2 && choices<=64 && length*choices==int(variables.size()));
    require(std::chrono::steady_clock::now()<end);

    // Every position excludes the terminal choice at the same position.
    // A terminal predecessor may also have an explicit exclusion.
    Row col(n+1),pred(n+1),succ(n+1),pos(n+1,-1);
    for (int x:variables) {
        if (finish[x]) { col[x]=x; continue; }
        Row labels;
        for (int v:exclude[x]) if (finish[v]) labels.push_back(v);
        require(labels.size()==1 || labels.size()==2);
        if (labels.size()==2) {
            int p=0;
            for (auto& s:supports[x]) for (int v:s) if (finish[v]) {
                require(!p || p==v);
                p=v;
            }
            require(p==labels[0] || p==labels[1]);
            col[x]=p==labels[0]?labels[1]:labels[0];
        } else col[x]=labels.front();
    }
    // A chain of positions follows from the backward supports.
    for (int x:variables) for (auto& s:supports[x]) for (int y:s) {
        int a=col[y],b=col[x];
        require((!pred[b] || pred[b]==a) && (!succ[a] || succ[a]==b));
        pred[b]=a;
        succ[a]=b;
    }
    int first=col[unit],p=first;
    require(!pred[first]);
    for (int i=0;i<length;++i) {
        require(p && pos[p]<0);
        pos[p]=i;
        p=succ[p];
    }
    require(!p);

    // Label each choice by its cell in the first position. Require one
    // cell per pair, then certify both complete families of exclusions.
    Row id(n+1,-1),value(n+1,-1);
    int assigned=0;
    for (int x:variables) if (col[x]==first) id[x]=assigned++;
    require(assigned==choices);
    rel.start=id[unit];
    rel.goal=id[first];
    std::vector<Row> cell(length,Row(choices));
    for (int x:variables) {
        int v=finish[x]?first:col[x]==first?x:0;
        if (!v) for (int y:exclude[x]) if (!finish[y] && col[y]==first) {
            require(!v);
            v=y;
        }
        require(v && id[v]>=0);
        value[x]=id[v];
        int& item=cell[pos[col[x]]][value[x]];
        require(!item);
        item=x;
    }
    std::vector<bool> blocked(n+1);
    for (int x:variables) {
        int covered=0;
        for (int y:exclude[x]) {
            if (value[x]==value[y] || col[x]==col[y]) ++covered;
            else {
                int a=finish[x]?x:y,b=a==x?y:x;
                require(finish[a] && succ[a]==col[b]);
                blocked[b]=true;
            }
        }
        require(covered==length+choices-2);
    }
    // A positive unit forces all other cells of its row and column
    // false, so their backward supports are vacuous. Every other
    // occupied cell must have an occupied predecessor. Exactly one
    // predecessor can be present, hence intersect repeated supports.
    rel.before.resize(choices);
    rel.after.assign(length-1,std::vector<Mask>(choices));
    require(supports[unit].empty());
    for (int v=0;v<choices;++v) if (v!=rel.start) {
        for (int t=1;t<length;++t) {
            int x=cell[t][v];
            require(!supports[x].empty());
            Mask allowed=~Mask(0);
            for (auto& s:supports[x]) {
                Mask mask=0;
                for (int y:s) mask|=bit(value[y]);
                allowed&=mask;
            }
            if (blocked[x]) allowed&=~bit(rel.goal);
            allowed&=~bit(v);
            require(!(allowed&bit(rel.goal)));
            rel.before[v]|=allowed;
            for (int u=0;u<choices;++u) if (allowed&bit(u)) rel.after[t-1][u]|=bit(v);
        }
    }
    return rel;
}

inline Result solve(unsigned n,const Clauses& cs,Deadline end,std::string& detail) {
    if (!n || n>100000 || cs.empty() || cs.size()>500000) return {};
    try {
        size_t volume=0,binary=0,units=0;
        for (auto& c:cs) {
            binary+=c.size()==2;
            units+=c.size()==1;
            if ((volume+=c.size())>1500000) return {};
        }
        if (!units || !binary || std::chrono::steady_clock::now()>=end) return {};
        auto rel=extract(n,cs,end);
        auto answer=rel.run();
        require(std::chrono::steady_clock::now()<end);
        detail="choices="+std::to_string(rel.before.size())+" timed="+std::to_string(rel.timed)+" nodes="+std::to_string(rel.nodes)+
               " cached="+std::to_string(rel.entries);
        return mpz_class(answer<<rel.free);
    } catch (const Decline&) {} catch (const std::bad_alloc&) {}
    return {};
}
} // namespace Structural::sequence
