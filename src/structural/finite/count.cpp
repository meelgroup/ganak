// SPDX-License-Identifier: MIT
// Recover binary finite-domain constraints by certifying the mapping from
// assignments of a block of CNF variables to the values of one CSP variable.
#include "../api.hpp"
#include "relation.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <numeric>
#include <utility>
#include <vector>
#if defined(__x86_64__) && defined(__GNUC__) && !defined(GANAK_DOMAIN_SCALAR) && \
    ((__GNUC__>=11) || (defined(__clang_major__) && __clang_major__>=14))
#include <immintrin.h>
#define GANAK_DOMAIN_AVX512
#endif

namespace Structural {
namespace {
using Word = uint64_t;
constexpr int limit = 256;
using Domains = std::array<Word, limit>;
using Set = std::bitset<limit>;
struct Miss {};
struct Stop {};
void require(bool ok) { if (!ok) throw Miss{}; }
Word bit(int i) { return Word(1) << i; }
Word low(int n) { return n == 64 ? ~Word(0) : bit(n)-1; }
int take(Word& b) { int i=std::countr_zero(b); b&=b-1; return i; }
int slot(int x) { return 2*std::abs(x)+(x<0); }

struct Clock {
    Deadline end;
    unsigned work=0;
    void check() const {
        if (std::chrono::steady_clock::now() >= end) throw Stop{};
    }
    void tick(unsigned n=1) {
        work+=n;
        if (work>=8192) { work=0; check(); }
    }
};

// Rows store forbidden labels, one mask per possible source value.
struct Graph {
    int n=0, free_vars=0;
    Domains domain{};
    std::vector<std::vector<std::vector<Word>>> row;
    std::vector<std::vector<int>> adj;
    void init(int size) {
        require(size>0 && size<=limit);
        n=size;
        row.assign(n,std::vector<std::vector<Word>>(n));
        adj.resize(n);
    }
    void exclude(int u, Word a, int v, Word b) {
        if (u==v) { domain[u]&=~(a&b); return; }
        if (!a || !b) return;
        auto& f=row[u][v]; auto& r=row[v][u];
        if (f.empty()) {
            f.resize(64); r.resize(64);
            adj[u].push_back(v); adj[v].push_back(u);
        }
        for (Word s=a; s; ) f[take(s)]|=b;
        for (Word s=b; s; ) r[take(s)]|=a;
    }
};

#include "lift.hpp"

// Contiguous table rows for small, densely connected CSPs. Restrict
// propagation to assignments and small domains, the cases where it can
// discard values most cheaply. Full propagation is just a pruning choice.
struct Large {};
template<class Mask=Word>
struct Small {
    const Graph& g;
    Clock& clock;
    uint64_t nodes=0;
    using D=std::array<Mask,64>;
    std::array<Word,64> adj{};
    std::vector<std::vector<D>> forb;
    explicit Small(const Graph& graph, Clock& c):g(graph),clock(c),forb(g.n) {
        for(int i=0;i<g.n;++i) {
            forb[i].resize(64);
            for (int j:g.adj[i]) {
                adj[i]|=bit(j);
                for (int a=0;a<64;++a) forb[i][a][j]=Mask(g.row[i][j][a]);
            }
        }
    }

#ifdef GANAK_DOMAIN_AVX512
    // Each lane stores the live values of a different neighbor. A label
    // is removed iff every remaining value of u excludes it. The CPU
    // guard and storage-width test run once before entering this search.
    __attribute__((target("avx512f,avx512vpopcntdq,popcnt")))
    bool packed(D& d,Word& active,Word pending) {
        while (pending) {
            int u=take(pending);
            const auto& f=forb[u];
            Word s=d[u];
            int a=take(s);
            if (!s) active&=~bit(u);
            Word next=0;
            for (int j=0;j<g.n;j+=16) {
                auto before=_mm512_loadu_si512(d.data()+j);
                auto cut=_mm512_loadu_si512(f[a].data()+j);
                for (Word z=s;z;) cut=_mm512_and_si512(cut,
                    _mm512_loadu_si512(f[take(z)].data()+j));
                __mmask16 changed=__mmask16(active>>j)&_mm512_test_epi32_mask(before,cut);
                auto after=_mm512_maskz_andnot_epi32(0xffff,cut,before);
                if (changed&_mm512_testn_epi32_mask(after,after)) return false;
                _mm512_mask_storeu_epi32(d.data()+j,changed,after);
                auto small=_mm512_cmple_epi32_mask(_mm512_popcnt_epi32(after),_mm512_set1_epi32(3));
                next|=Word(changed&small)<<j;
            }
            pending|=next;
        }
        return true;
    }
#endif
    bool propagate(D& d, Word& active, Word pending) {
#ifdef GANAK_DOMAIN_AVX512
        if constexpr (sizeof(Mask)==4) return packed(d,active,pending);
#endif
        while (pending) {
            const int u=take(pending);
            Word vs=adj[u]&active;
            Word s=d[u];
            const D& first=forb[u][take(s)];
            if (!s) active&=~bit(u);
            while(vs) {
                int v=take(vs);
                Word cut=d[v]&first[v];
                for (Word z=s;cut && z;) cut&=forb[u][take(z)][v];
                if (!cut) continue;
                if (!(d[v]^=cut)) return false;
                if (std::popcount(d[v])<=3) pending|=bit(v);
            }
        }
        return true;
    }

    // Overflow abandons this optimization and replays the general GMP path.
    Word product(Word a,Word b) {
        if (b && a>~Word(0)/b) throw Large{};
        return a*b;
    }
    Word solve(D& d, Word active, Word pending) {
        if ((++nodes&1023)==0) clock.check();
        if (!propagate(d,active,pending)) return 0;
        Word factor=1;
        int best=-1, degree=0, size=1;
        for (Word left=active;left;) {
            int u=take(left);
            int k=std::popcount(d[u]);
            int e=std::popcount(adj[u]&active);
            if (!e) {
                factor=product(factor,k);
                active^=bit(u);
            } else if (e*size>degree*k) {
                best=u; degree=e; size=k;
            }
        }
        if (best<0) return factor;
        if (std::popcount(active)<=16) {
            Word comp=0, todo=bit(best);
            while (todo) {
                int u=take(todo);
                comp|=bit(u);
                todo|=active&adj[u]&~comp;
            }
            if (comp!=active) {
                Word other=solve(d,active^comp,0);
                if (!other) return 0;
                factor=product(factor,other);
                active=comp;
            }
        }
        Word sum=0;
        for (Word lab=d[best];lab;) {
            int a=take(lab);
            D sub;
            if constexpr (sizeof(Mask)==4) sub=d;
            else std::copy_n(d.begin(),g.n,sub.begin());
            sub[best]=bit(a);
            Word val=solve(sub,active,bit(best));
            if ((sum+=val)<val) throw Large{};
        }
        return product(sum,factor);
    }
    Word run() {
        D d{};
        std::copy_n(g.domain.begin(),g.n,d.begin());
        for (int u=0;u<g.n;++u) if(!d[u]) return 0;
        return solve(d,low(g.n),low(g.n));
    }
};

struct Search {
    const Graph& g;
    Clock& clock;
    uint64_t nodes=0;
    // Domains are copied along the recursion. Active excludes propagated
    // singletons, which have one extension. A missing support prunes a value.
    bool propagate(Domains& d,Set& active,int seed) {
        std::array<int,limit> todo{};
        Set pending;
        int count=0;
        auto push=[&](int u) { if (!pending[u]) { pending.set(u); todo[count++]=u; } };
        if (seed>=0) push(seed);
        else for (int u=0;u<g.n;++u) if (active[u]) push(u);
        while (count) {
            int u=todo[--count];
            pending.reset(u);
            if (!d[u]) return false;
            if (std::has_single_bit(d[u])) active.reset(u);
            clock.tick(unsigned(g.adj[u].size()+1));
            for (int v:g.adj[u]) if (active[v]) {
                Word cut=d[v], s=d[u];
                const auto& f=g.row[u][v];
                do { cut&=f[take(s)]; } while (cut && s);
                if (cut) {
                    if (!(d[v]&=~cut)) return false;
                    push(v);
                }
            }
        }
        return true;
    }

    // Exact sum-product on a tree. A child's message gives the number of
    // assignments below that edge for each possible parent value.
    mpz_class tree(const Domains& d, const std::vector<int>& order,
                   const std::array<int,limit>& parent) {
        int root=order.front();
        if (order.size()==1) return std::popcount(d[root]);
        std::vector<std::vector<mpz_class>> values(g.n);
        for (int v:order) values[v].assign(64,1);
        for (auto it=order.rbegin();it!=order.rend() && *it!=root;++it) {
            int v=*it, u=parent[v];
            for (Word as=d[u];as;) {
                int a=take(as);
                Word possible=d[v]&~g.row[u][v][a];
                clock.tick(64);
                mpz_class subtotal=0;
                while (possible) subtotal+=values[v][take(possible)];
                values[u][a]*=subtotal;
            }
        }
        mpz_class total=0;
        for (Word as=d[root];as;) total+=values[root][take(as)];
        return total;
    }

    mpz_class solve(Domains d, Set active, int seed) {
        if ((++nodes&255)==0) clock.check();
        if (!propagate(d,active,seed)) return 0;
        if (active.none()) return 1;
        std::array<int,limit> parent;
        Set rest=active;
        mpz_class answer=1;
        for (int root=0;root<g.n;++root) if (rest[root]) {
            std::vector<int> order{root};
            rest.reset(root);
            int edges=0, best=-1, score=0, divisor=1;
            for (size_t i=0;i<order.size();++i) {
                int u=order[i], degree=0;
                clock.tick(unsigned(g.adj[u].size()+1));
                for (int v:g.adj[u]) if (active[v]) {
                    Word as=d[u];
                    bool interacts=false;
                    while (as) if (g.row[u][v][take(as)]&d[v]) { interacts=true; break; }
                    if (!interacts) continue;
                    ++degree;
                    if (rest[v]) {
                        rest.reset(v);
                        order.push_back(v);
                        parent[v]=u;
                    }
                }
                edges+=degree;
                int width=std::popcount(d[u]);
                if (degree*divisor>score*width) { best=u; score=degree; divisor=width; }
            }
            if (edges==2*int(order.size()-1)) answer*=tree(d,order,parent);
            else {
                Set block;
                for (int u:order) block.set(u);
                // Equal complete effects over the surviving neighbor domains
                // can be counted once with the number of original labels.
                Word labels=d[best];
                mpz_class subtotal=0;
                while (labels) {
                    int a=take(labels);
                    unsigned mult=1;
                    for (Word test=labels;test;) {
                        int b=take(test);
                        bool same=true;
                        for (int v:g.adj[best]) if (block[v]) {
                            const auto& f=g.row[best][v];
                            if ((f[a]^f[b])&d[v]) { same=false; break; }
                        }
                        if (same) { ++mult; labels^=bit(b); }
                    }
                    d[best]=bit(a);
                    subtotal+=mult*solve(d,block,best);
                }
                answer*=subtotal;
            }
            if (answer==0) break;
        }
        return answer;
    }
};
}

Result finite(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail) {
    detail.clear();
    Clock clock{deadline};
    if (!nv || nv>32768 || clauses.empty() || clauses.size()>1000000) return {};
    try {
        clock.check();
        bool long_clause=false;
        size_t used=0;
        for (const auto& c:clauses) {
            clock.tick();
            if (c.empty() || c.size()>128 || (used+=c.size())>3000000) return {};
            long_clause|=c.size()>2;
            for (int x:c) require(x && x>=-int(nv) && x<=int(nv));
        }
        if (!long_clause && (nv>4096 || clauses.size()>60000)) return {};
        Graph g=lift(int(nv),clauses,clock,detail);
        mpz_class multiplicity=order_orbits(g,clock,detail);
        size_t edges=0;
        for (const auto& neighbors:g.adj) edges+=neighbors.size();
        if (edges>=size_t(g.n*2) && std::all_of(g.domain.begin(),g.domain.begin()+g.n,
                [](Word d){return std::popcount(d)<=8;})) {
            std::string info;
            if (auto z=relation_count(g.n,g.domain,g.row,g.adj,clock.end,info)) {
                detail+=" "+info;
                *z*=multiplicity;
                *z<<=g.free_vars;
                clock.check();
                return z;
            }
            if (!info.empty()) detail+=" "+info;
            clock.check();
        }
        if (g.n<=64 && edges>=size_t(g.n*4)) {
            try {
                auto count=[&](auto mask) {
                    Small<decltype(mask)> fast(g,clock);
                    Word raw=fast.run();
                    detail+=" dense nodes="+std::to_string(fast.nodes);
                    return raw;
                };
                Word raw;
#ifdef GANAK_DOMAIN_AVX512
                if (g.n>=16 && __builtin_cpu_supports("avx512f") &&
                    __builtin_cpu_supports("avx512vpopcntdq") && __builtin_cpu_supports("popcnt") &&
                    std::all_of(g.domain.begin(),g.domain.begin()+g.n,
                                [](Word d){return d<=UINT32_MAX;})) {
                    detail+=" packed";
                    raw=count(uint32_t{});
                } else
#endif
                    raw=count(Word{});
                mpz_class answer;
                mpz_import(answer.get_mpz_t(),1,1,sizeof(raw),0,0,&raw);
                answer*=multiplicity;
                answer<<=g.free_vars;
                clock.check();
                return answer;
            } catch (const Large&) {}
        }
        Set all;
        for (int i=0;i<g.n;++i) all.set(i);
        Search s{g,clock};
        mpz_class answer=s.solve(g.domain,all,-1);
        answer*=multiplicity;
        answer<<=g.free_vars;
        clock.check();
        detail+=" nodes="+std::to_string(s.nodes);
        return answer;
    } catch (const Stop&) {
        if (!detail.empty()) detail+=" deadline";
    } catch (const Miss&) {}
      catch (const std::bad_alloc&) {}
    return {};
}
} // namespace Structural
