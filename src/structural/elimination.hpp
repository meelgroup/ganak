// SPDX-License-Identifier: MIT
#pragma once
#include "api.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <queue>
#include <set>
#include <span>
#include <type_traits>

namespace Structural::elimination {
// Bucket elimination over integers or Gaussian integers. Existential
// variables always have Boolean factors. A counted variable is eligible
// only after all of its current factors have become free of witnesses.
// Thus summing an eligible variable can never count witness multiplicity
// or put an arithmetic factor in a witness bucket.
struct Limit {};
inline void require(bool test) { if (!test) throw Limit{}; }
using Scope = std::vector<unsigned>;
using U = uint64_t;

struct Gaussian {
    mpz_class r, i;
    Gaussian(int x=0):r(x) {}
    Gaussian(mpz_class a,mpz_class b):r(std::move(a)),i(std::move(b)) {}
    bool operator==(const Gaussian&) const = default;
    bool operator==(int x) const { return i==0 && r==x; }
    Gaussian& operator*=(const Gaussian& b) {
        if (b.i==0) { r*=b.r; i*=b.r; }
        else {
            mpz_class real = r*b.r - i*b.i;
            i = i*b.r + r*b.i;
            r.swap(real);
        }
        return *this;
    }
    friend Gaussian operator*(Gaussian a,const Gaussian& b) { return a*=b; }
    friend Gaussian operator+(const Gaussian& a,const Gaussian& b) { return {a.r+b.r,a.i+b.i}; }
    friend Gaussian operator-(const Gaussian& a,const Gaussian& b) { return {a.r-b.r,a.i-b.i}; }
};

// A common denominator per variable can be factored out once because
// each counted assignment chooses exactly one polarity, even for zero
// or signed prices. Denominators are shared by both complex coordinates.
template<class T>
std::array<T,2> scaled_pair(const std::array<mpq_class,2>& real,
                            const std::array<mpq_class,2>& imag,mpz_class& denominator) {
    mpz_class d=1;
    auto include=[&](const mpq_class& a) {
        require(a.get_den()>0);
        mpz_lcm(d.get_mpz_t(),d.get_mpz_t(),a.get_den_mpz_t());
    };
    for (const auto& a:real) include(a);
    if constexpr (std::is_same_v<T,Gaussian>) for (const auto& a:imag) include(a);
    auto scaled=[&](const mpq_class& a)->mpz_class { return a.get_num()*(d/a.get_den()); };
    std::array<T,2> w;
    for (unsigned b=0;b<2;++b) {
        if constexpr (std::is_same_v<T,Gaussian>)
            w[b]=Gaussian(scaled(real[b]),scaled(imag[b]));
        else w[b]=scaled(real[b]);
    }
    if (d!=1) denominator*=d;
    return w;
}
inline mpq_class rational(const mpz_class& a,const mpz_class& denominator) {
    mpq_class q(a,denominator);
    q.canonicalize();
    return q;
}

inline size_t bits(const mpz_class& x) { return mpz_sizeinbase(x.get_mpz_t(),2); }
inline size_t bits(const Gaussian& x) { return 1+std::max(bits(x.r),bits(x.i)); }

struct Budget {
    unsigned width=21;
    U cells=48000000, work=550000000, bytes=256ull<<20;
};

template<class T> using Prices = std::vector<std::array<T,2>>;
template<class T> class Counter {
    struct Factor {
        Scope vars;
        // A clause stores a single forbidden tuple. A derived factor is
        // indexed by the assignment with vars[j] at bit position j.
        unsigned forbidden=0;
        std::vector<T> values;
    };
    Deadline end;
    const unsigned original;
    const Prices<T>& prices;
    std::vector<bool> hidden;
    std::vector<std::set<unsigned>> adj;
    std::vector<Factor> initial;
    Scope order,rank;
    unsigned width=0;
    Budget budget;

    void poll() const { require(std::chrono::steady_clock::now()<end); }
    void add(std::span<const int> row) {
        if (!(initial.size()&1023)) poll();
        Factor f;
        for (int x:row) {
            if (x<0) f.forbidden|=1u<<f.vars.size();
            f.vars.push_back(unsigned(std::abs(x))-1);
        }
        for (auto x:f.vars) for (auto y:f.vars) if (x!=y) adj[x].insert(y);
        initial.push_back(std::move(f));
    }
    int fresh(bool witness) {
        require(adj.size()<600000);
        adj.emplace_back();
        hidden.push_back(witness);
        return int(adj.size());
    }
    void encode(const Clauses& clauses,unsigned threshold) {
        for (const auto& c:clauses) {
            if (c.size()<=threshold) { add(c); continue; }
            if (std::none_of(c.begin(),c.end(),[&](int x){return hidden[std::abs(x)-1];})) {
                // A private [1,-1] indicator cancels exactly the forbidden
                // assignment. Never move this subtraction through OR.
                int t=fresh(false);
                for (int x:c) add(std::array<int,2>{-t,-x});
            } else {
                // A chain of existential auxiliaries need only be
                // satisfiable. Do not assign a multiplicity to its paths.
                int a=c[0];
                for (unsigned j=1;j+2<c.size();++j) {
                    int t=fresh(true);
                    add(std::array<int,3>{a,c[j],t});
                    a=-t;
                }
                add(std::array<int,3>{a,c[c.size()-2],c.back()});
            }
        }
    }
    void plan() {
        using Entry=std::pair<unsigned,unsigned>;
        std::priority_queue<Entry,std::vector<Entry>,std::greater<Entry>> heap;
        unsigned n=adj.size();
        rank.assign(n,n);
        for (unsigned i=0;i<n;++i) heap.emplace(adj[i].size(),i);
        U cells=0;
        while (!heap.empty()) {
            auto [d,v]=heap.top(); heap.pop();
            if (rank[v]!=n || adj[v].size()!=d) continue;
            if (!(order.size()&127)) poll();
            // The final hidden neighbour will enqueue this vertex again.
            if (!hidden[v] && std::any_of(adj[v].begin(),adj[v].end(),[&](auto x){return hidden[x];}))
                continue;
            require(d<=budget.width);
            cells+=1u<<d;
            require(cells<=budget.cells);
            width=std::max(width,d);
            rank[v]=order.size();
            order.push_back(v);
            for (unsigned x:adj[v]) {
                adj[x].erase(v);
                for (unsigned y:adj[v]) if (x!=y) adj[x].insert(y);
                heap.emplace(adj[x].size(),x);
            }
        }
        require(order.size()==n);
    }
    unsigned first(const auto& vars) const {
        return *std::min_element(vars.begin(),vars.end(),[&](auto x,auto y){return rank[x]<rank[y];});
    }
    void estimate(const std::vector<std::vector<Factor>>& bucket) const {
        Scope arriving(adj.size());
        std::vector<U> length(adj.size(),0), storage(adj.size(),0);
        U work=0,live=0;
        for (unsigned v:order) {
            for (const auto& factor:bucket[v]) if (!factor.values.empty()) {
                U extra=0;
                for (const auto& x:factor.values) extra=std::max<U>(extra,bits(x));
                length[v]+=extra;
            }
            U cells=1u<<adj[v].size();
            work+=2*cells*(1+bucket[v].size()+arriving[v]);
            require(work<=budget.work);
            // Intermediate entries use each eliminated price exactly
            // once. Track the bits reaching THIS bucket, not the global
            // denominator. Retire a table when its parent consumes it.
            U size=1;
            if (!hidden[v]) {
                size=length[v]+2;
                if (v<original && !prices.empty())
                    size+=std::max(bits(prices[v][0]),bits(prices[v][1]));
            }
            U bytes=cells*(64+sizeof(T)+(sizeof(T)/sizeof(mpz_class))*((size+7)/8));
            require(live+3*bytes<=budget.bytes);
            live-=storage[v];
            if (!adj[v].empty()) {
                auto p=first(adj[v]);
                ++arriving[p];
                length[p]+=size;
                storage[p]+=bytes;
                live+=bytes;
            }
        }
    }
    T evaluate() {
        std::vector<std::vector<Factor>> bucket(adj.size());
        for (auto& f:initial) bucket[first(f.vars)].push_back(std::move(f));
        estimate(bucket);
        T result=1;
        Scope slot(adj.size());
        for (unsigned v:order) {
            poll();
            Factor next;
            next.vars.assign(adj[v].begin(),adj[v].end());
            slot[v]=0;
            for (unsigned i=0;i<next.vars.size();++i) slot[next.vars[i]]=i+1;
            const unsigned size=2u<<next.vars.size();
            std::vector<T> product;
            product.reserve(size);
            for (unsigned i=0;i<size;i+=8192) {
                product.resize(std::min(i+8192,size),T(1));
                poll();
            }
            Scope index(size);
            for (const auto& f:bucket[v]) {
                if (f.values.empty()) {
                    unsigned bad=0,free=size-1;
                    for (unsigned i=0;i<f.vars.size();++i) {
                        unsigned bit=1u<<slot[f.vars[i]];
                        free&=~bit;
                        if (f.forbidden&(1u<<i)) bad|=bit;
                    }
                    unsigned ticks=0;
                    for (unsigned t=free;;t=(t-1)&free) {
                        if (!(ticks++&4095)) poll();
                        product[t|bad]=0;
                        if (!t) break;
                    }
                } else {
                    std::array<unsigned,22> step{};
                    for (unsigned i=0;i<f.vars.size();++i) step[slot[f.vars[i]]]=1u<<i;
                    for (unsigned t=0;t<size;++t) {
                        if (!(t&4095)) poll();
                        if (t) index[t]=index[t&(t-1)]|step[std::countr_zero(t)];
                        const auto& b=f.values[index[t]];
                        if (b!=1 && product[t]!=0) product[t]*=b;
                    }
                }
            }
            bucket[v].clear();
            next.values.reserve(size/2);
            for (unsigned t=0;t<size;t+=2) {
                if (!(t&2047)) poll();
                const T& a=product[t];
                const T& b=product[t+1];
                auto& z=next.values.emplace_back();
                if (hidden[v]) z=(a!=0 || b!=0) ? 1 : 0;
                else if (v>=original) z=a-b;
                else if (prices.empty()) z=a+b;
                else z=a*prices[v][0]+b*prices[v][1];
            }
            if (next.vars.empty()) result*=next.values.front();
            else bucket[first(next.vars)].push_back(std::move(next));
        }
        return result;
    }
public:
    Counter(Deadline d,unsigned n,const Prices<T>& w,const std::vector<bool>& hide={},Budget limits={})
        :end(d),original(n),prices(w),hidden(hide),adj(n),budget(limits) {
        if (hidden.empty()) hidden.resize(n,false);
        require(hidden.size()==n && (prices.empty() || prices.size()==n) && budget.width<=21);
    }
    // A small truth table over priced axes. Used for direct parity
    // prices and signed pair interactions after a Walsh transform.
    void table(const Scope& vars,std::vector<T> values) {
        require(!vars.empty() && vars.size()<=8 && values.size()==(1u<<vars.size()));
        for (unsigned x:vars) {
            require(x<original && !hidden[x]);
            for (unsigned y:vars) if (x!=y) adj[x].insert(y);
        }
        initial.push_back({vars,0,std::move(values)});
    }
    // Input is normalized, with distinct in-range variables in each row.
    T run(const Clauses& clauses,unsigned threshold,std::string& detail) {
        require(threshold>=2 && threshold<=16);
        encode(clauses,threshold);
        poll();
        plan();
        auto result=evaluate();
        poll();
        detail="incidence-elimination rows "+std::to_string(adj.size()-original)
            +" width "+std::to_string(width);
        return result;
    }
};
} // namespace Structural::elimination
