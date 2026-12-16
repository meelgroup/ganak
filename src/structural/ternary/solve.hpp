// SPDX-License-Identifier: MIT
#pragma once
#include "../api.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <numeric>

namespace Structural::ternary {
#if defined(__SIZEOF_INT128__)
using Word = std::uint64_t;
using Mask = __uint128_t;
inline int size(Mask m) { return std::popcount(Word(m))+std::popcount(Word(m>>64)); }
inline int first(Mask m) {
    return Word(m) ? std::countr_zero(Word(m)) : 64+std::countr_zero(Word(m>>64));
}
inline Mask bit(int i) { return Mask(1)<<i; }
struct Decline {};

// Words index clauses. At a search node each live clause has either
// two or three unassigned literals. The original signed supports remain
// immutable. A falsified second literal queues the remaining unit.
template<int Words>
struct Counter {
    struct Row { Mask vars=0, negative=0; };
    using List=std::array<Word, Words>;
    struct State {
        Mask free=0;
        List live{}, binary{};
    };
    Deadline end;
    std::array<Row,64*Words> rows{};
    std::array<List,254> occurs{};
    std::uint64_t nodes=0;
    // A residual is determined by the unsatisfied clause identities
    // and their unassigned support. All other literals in live clauses
    // must be false. Exclude free variables from the stored multiplicity.
    struct Entry {
        List live{};
        Mask support=0, value=0;
    };
    std::vector<Entry> memo;
    std::uint64_t hits=0, probes=0;
    size_t entries;
    explicit Counter(Deadline stop, size_t capacity=size_t(1)<<19)
        :end(stop), entries(capacity) {}

    bool propagate(State& s, Mask pos, Mask neg) const {
        while (pos|neg) {
            if (pos&neg) return false;
            const int v=first(pos|neg);
            Mask b=bit(v);
            int lit=v*2+bool(neg&b);
            pos&=~b;
            neg&=~b;
            s.free&=~b;
            for (int j=0;j<Words;++j) {
                s.live[j]&=~occurs[lit][j];
                Word shortened=s.live[j]&occurs[lit^1][j];
                Word units=shortened&s.binary[j];
                s.binary[j]|=shortened;
                while (units) {
                    const auto& row=rows[64*j+std::countr_zero(units)];
                    Mask m=row.vars&s.free;
                    if (!m) return false;
                    pos|=m&~row.negative;
                    neg|=m&row.negative;
                    units&=units-1;
                }
            }
        }
        return true;
    }

    Mask branch(const State& s, int& pairs, int& triples, Mask& support) const {
        // Saturating word-parallel degrees. Prefer several active binary
        // constraints to the same number of ternaries.
        Mask one=0,two=0,three=0,four=0;
        for (int j=0;j<Words;++j) {
            Word w=s.live[j]&s.binary[j];
            pairs+=std::popcount(w);
            while (w) {
                Mask m=rows[64*j+std::countr_zero(w)].vars&s.free;
                four|=three&m;
                three|=two&m;
                two|=one&m;
                one|=m;
                w&=w-1;
            }
        }
        if (four) return four;
        if (three) return three;
        Mask twice=two;
        three=two;
        two=one;
        Mask shared=twice;
        for (int j=0;j<Words;++j) {
            Word w=s.live[j]&~s.binary[j];
            triples+=std::popcount(w);
            while (w) {
                Mask m=rows[64*j+std::countr_zero(w)].vars&s.free;
                four|=three&m;
                three|=two&m;
                two|=one&m;
                shared|=one&m;
                one|=m;
                w&=w-1;
            }
        }
        support=one;
        if (four&twice) return four&twice;
        if (twice) return twice;
        if (four) return four;
        if (three) return three;
        return shared;
    }

    Mask count(const State& s) {
        if ((++nodes&4095)==0 && std::chrono::steady_clock::now()>=end) throw Decline{};
        int pairs=0,triples=0;
        Mask support=0;
        Mask choices=branch(s,pairs,triples,support);
        if (!choices) {
            // Disjoint residual clauses each exclude exactly one local word.
            Mask value=bit(size(s.free)-2*pairs-3*triples);
            for (int i=0;i<pairs;++i) value*=3;
            for (int i=0;i<triples;++i) value*=7;
            return value;
        }
        Entry* slot=nullptr;
        int skip=0;
        if (!memo.empty() && support && pairs+triples<=22) {
            Word h=Word(support)^std::rotl(Word(support>>64),27);
            for (int j=0;j<Words;++j) h=std::rotl(h,11)^s.live[j];
            h*=0x9e3779b97f4a7c15ULL;
            slot=&memo[(h^(h>>32))&(memo.size()-1)];
            skip=size(s.free&~support);
            ++probes;
            if (slot->support==support && slot->live==s.live) {
                ++hits;
                return slot->value<<skip;
            }
        }
        Mask b=bit(first(choices));
        Mask answer=0;
        State t=s;
        if (propagate(t,b,0)) answer=count(t);
        t=s;
        if (propagate(t,0,b)) answer+=count(t);
        if (slot) *slot={s.live,support,answer>>skip};
        return answer;
    }

    Mask run(unsigned n,const Clauses& clauses) {
        if (n>127 || clauses.size()>rows.size()) throw Decline{};
        rows={};
        occurs={};
        memo.clear();
        nodes=hits=probes=0;
        State state;
        state.free=bit(n)-1;
        std::vector<int> order(n),degree(n),index(n);
        std::iota(order.begin(),order.end(),0);
        for (const auto& c:clauses) {
            if (c.empty() || c.size()>3) throw Decline{};
            for (int l:c) {
                if (!l || l < -int(n) || l > int(n)) throw Decline{};
                ++degree[std::abs(l)-1];
            }
        }
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){return degree[a]>degree[b];});
        for (unsigned i=0;i<n;++i) index[order[i]]=i;
        Mask pos=0,neg=0;
        for (size_t j=0;j<clauses.size();++j) {
            const auto& c=clauses[j];
            auto& row=rows[j];
            Word flag=Word(1)<<(j%64);
            for (int l:c) {
                int i=index[std::abs(l)-1];
                if (row.vars&bit(i)) throw Decline{};
                row.vars|=bit(i);
                if (l<0) row.negative|=bit(i);
                occurs[2*i+(l<0)][j/64]|=flag;
            }
            if (c.size()==1) {
                pos|=row.vars&~row.negative;
                neg|=row.negative;
            } else {
                state.live[j/64]|=flag;
                if (c.size()==2) state.binary[j/64]|=flag;
            }
        }
        if (!propagate(state,pos,neg)) return 0;
        auto remaining=end-std::chrono::steady_clock::now();
        if (remaining<=decltype(remaining)::zero()) throw Decline{};
        if (n>=50 || entries<=256) {
            size_t cap=entries;
            if (remaining<std::chrono::seconds(1)) cap=std::min(cap,size_t(65536));
            if (remaining<std::chrono::milliseconds(100)) cap=std::min(cap,size_t(4096));
            memo.resize(cap);
        }
        return count(state);
    }
};
// Full ordinary count. Every branch fixes another unassigned variable.
// All intermediate values count disjoint sets of Boolean assignments,
// hence are bounded by 2^n, which fits for n <= 127.
template<int Words>
inline Result search(unsigned n, const Clauses& clauses, Deadline end, std::string& detail) {
    Counter<Words> solver(end);
    Mask value=solver.run(n,clauses);
    if (std::chrono::steady_clock::now()>=end) return {};
    detail="nodes "+std::to_string(solver.nodes)+" hits "+std::to_string(solver.hits);
    mpz_class answer;
    mpz_import(answer.get_mpz_t(),1,1,sizeof(value),0,0,&value);
    return answer;
}
#endif

inline Result solve(unsigned n, const Clauses& clauses, Deadline end, std::string& detail) {
#if defined(__SIZEOF_INT128__)
    if (!n || n>127 || clauses.empty() || clauses.size()>320 ||
        std::chrono::steady_clock::now()>=end) return {};
    try {
        if (clauses.size()<=256) return search<4>(n,clauses,end,detail);
        return search<5>(n,clauses,end,detail);
    } catch (const Decline&) {} catch (const std::bad_alloc&) {}
#else
    (void)n; (void)clauses; (void)end; (void)detail;
#endif
    return {};
}
} // namespace Structural::ternary
