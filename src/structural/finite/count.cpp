// SPDX-License-Identifier: MIT
// Recover binary finite-domain constraints by certifying the mapping from
// assignments of a block of CNF variables to the values of one CSP variable.
#include "weighted.hpp"
#include "obligations.hpp"
#include "positions.hpp"
#include "relation.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cmath>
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

// This profile controls the time allowance only. The log estimate treats
// different edges as independent, and is never used for counting or pruning.
struct Profile {
    int width=0,large=0,fixed=0,arcs=0;
    double estimate=0;
    bool bijective=true;
    bool extended(int n) const {
        return n>=60 && width>=3 && width<=5 && 10*large>=9*n &&
            large+fixed==n && bijective && arcs>=n*(2*width-2) && estimate<=40;
    }
    Profile(const Graph& g,Clock& clock) {
        for (int u=0;u<g.n;++u) {
            const int size=std::popcount(g.domain[u]);
            width=std::max(width,size);
            fixed+=size==1;
            arcs+=int(g.adj[u].size());
        }
        for (int u=0;u<g.n;++u) {
            const int a=std::popcount(g.domain[u]);
            large+=a>=3;
            if (a!=1 && a!=width) bijective=false;
            if (!a) { bijective=false; continue; }
            estimate+=std::log2(double(a));
            for (int v:g.adj[u]) if (v<u) {
                clock.tick(a);
                const int b=std::popcount(g.domain[v]);
                int allowed=0;
                Word used=0;
                for (Word labels=g.domain[u];labels;) {
                    Word banned=g.domain[v]&g.row[u][v][take(labels)];
                    allowed+=b-std::popcount(banned);
                    if (a==width && b==width &&
                        (!std::has_single_bit(banned) || (used&banned))) bijective=false;
                    used|=banned;
                }
                if (!allowed) { bijective=false; continue; }
                estimate+=std::log2(double(allowed)/(a*b));
            }
        }
        clock.check();
    }
};


// Contiguous table rows for small, densely connected CSPs. Restrict
// propagation to assignments and small domains, the cases where it can
// discard values most cheaply. Full propagation is just a pruning choice.
using relations::Count;
template<class Mask=Word>
struct Small {
    const Graph& g;
    Clock& clock;
    uint64_t nodes=0;
    using D=std::array<Mask,64>;
    std::array<Word,64> adj{};
    std::vector<std::vector<D>> forb;
    const relations::LabelWeights* weights;
    relations::Projection* output;
    Word weighted=0,visible=0;
    explicit Small(const Graph& graph, Clock& c, const relations::LabelWeights* costs,
                   relations::Projection* emit)
        :g(graph),clock(c),forb(g.n),weights(costs),output(emit) {
        for(int i=0;i<g.n;++i) {
            if (output && output->visible[i]) visible|=bit(i);
            if (weights) for (Word labels=g.domain[i];labels;)
                if ((*weights)[i][take(labels)]!=1) { weighted|=bit(i); break; }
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

    Count solve(D& d, Word active, Word pending) {
        if ((++nodes&1023)==0) clock.check();
        Word fixed=active&weighted;
        if (!propagate(d,active,pending)) return 0;
        // A variable leaves active during propagation only as a singleton.
        // Multiply its unique weight once, after all descendant conflicts.
        fixed&=~active;
        auto finish=[&](Count z) {
            if (!z.zero()) for (Word w=fixed;w;) {
                int i=take(w);
                z.weight((*weights)[i][std::countr_zero(d[i])]);
            }
            return z;
        };
        Count factor=1;
        int best=-1, degree=0, size=1;
        for (Word left=active;left;) {
            int u=take(left);
            int k=std::popcount(d[u]);
            int e=std::popcount(adj[u]&active);
            // Isolated visible rows must still enumerate their signatures.
            if (!e && (visible&bit(u))) e=1;
            if (!e) {
                if (weighted&bit(u)) {
                    mpz_class row=0;
                    for (Word labels=d[u];labels;) row+=(*weights)[u][take(labels)];
                    if (row==0) return 0;
                    factor.weight(row);
                } else factor.multiply(k);
                active^=bit(u);
            } else if (e*size>degree*k) {
                best=u; degree=e; size=k;
            }
        }
        if (best<0) {
            if (output) {
                relations::Choice chosen{};
                for (Word vars=visible;vars;) {
                    int u=take(vars);
                    require(std::has_single_bit(d[u]));
                    chosen[u]=std::countr_zero(d[u]);
                }
                output->emit(chosen);
                return 1;
            }
            return finish(std::move(factor));
        }
        // Separate components would require a Cartesian product of keys.
        if (!output && std::popcount(active)<=16) {
            Word comp=0, todo=bit(best);
            while (todo) {
                int u=take(todo);
                comp|=bit(u);
                todo|=active&adj[u]&~comp;
            }
            if (comp!=active) {
                Count other=solve(d,active^comp,0);
                if (other.zero()) return 0;
                factor.multiply(other);
                active=comp;
            }
        }
        Count sum;
        for (Word lab=d[best];lab;) {
            int a=take(lab);
            D sub;
            if constexpr (sizeof(Mask)==4) sub=d;
            else std::copy_n(d.begin(),g.n,sub.begin());
            sub[best]=bit(a);
            sum.add(solve(sub,active,bit(best)));
            if (output && !(active&visible) && !sum.zero()) return 1;
        }
        sum.multiply(factor);
        return finish(std::move(sum));
    }
    Count run() {
        D d{};
        std::copy_n(g.domain.begin(),g.n,d.begin());
        for (int u=0;u<g.n;++u) if(!d[u]) return 0;
        return solve(d,low(g.n),low(g.n));
    }
};

mpz_class dense(const Graph& g,Clock& clock,std::string& detail,
                const relations::LabelWeights* weights,
                relations::Projection* output=nullptr) {
    auto count=[&](auto mask) {
        Small<decltype(mask)> fast(g,clock,weights,output);
        Count raw=fast.run();
        detail+=" dense nodes="+std::to_string(fast.nodes);
        return raw;
    };
    Count raw;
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
    return raw.integer();
}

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

Graph prepare(unsigned nv,const Clauses& clauses,Clock& clock,
              std::string& detail,AssignmentMap* map=nullptr) {
    clock.check();
    require(nv && nv<=32768 && !clauses.empty() && clauses.size()<=1000000);
    bool long_clause=false;
    size_t used=0;
    for (const auto& c:clauses) {
        clock.tick();
        require(!c.empty() && c.size()<=128 && (used+=c.size())<=3000000);
        long_clause|=c.size()>2;
        for (int x:c) require(x && x>=-int(nv) && x<=int(nv));
    }
    require(long_clause || (nv<=4096 && clauses.size()<=60000));
    return lift(int(nv),clauses,clock,detail,map);
}
}

Result finite(unsigned nv, const Clauses& clauses, Deadline deadline, std::string& detail,
              Deadline extended) {
    detail.clear();
    if (auto z=positions::Assignment::solve(nv,clauses,nullptr,deadline,detail)) return z->get_num();
    if (auto z=obligations::solve(nv,clauses,nullptr,deadline,detail)) return z->get_num();
    Clock clock{deadline};
    try {
        Graph g=prepare(nv,clauses,clock,detail);
        if (extended>deadline && g.n>=60 && Profile(g,clock).extended(g.n)) {
            clock.end=extended;
            detail+=" extended";
        }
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
            mpz_class answer=dense(g,clock,detail,nullptr);
            answer*=multiplicity;
            answer<<=g.free_vars;
            clock.check();
            return answer;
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

// Each original Boolean variable belongs to exactly one label table, or
// is free. Helpers added by Factor have a unique value for each satisfying
// tuple and never acquire a literal weight. For each table, take the LCM
// of its rational denominators, remove the integer gcd and keep one global
// rational scale. No division by a literal weight is required.
static std::optional<mpq_class> price(
    unsigned nv, const Clauses& clauses,const std::vector<bool>* show,
    const std::vector<std::array<mpq_class,2>>& weights,
    Deadline end,std::string& detail,Deadline extended) {
    detail.clear();
    Clock clock{end};
    if (weights.size()!=nv && !(show && weights.empty())) return {};
    if (!show) {
        if (auto z=positions::Assignment::solve(nv,clauses,&weights,end,detail)) return z;
        if (auto z=obligations::solve(nv,clauses,&weights,end,detail)) return z;
    }
    if (show) {
        if (show->size()!=nv || nv>1024) return {};
        const auto count=std::count(show->begin(),show->end(),true);
        if (count<16 || count>256 || count==nv) return {};
    }
    const std::array<mpq_class,2> one{1,1};
    try {
        AssignmentMap map;
        Graph g=prepare(nv,clauses,clock,detail,&map);
        std::vector<Row> members(g.n);
        mpq_class scale=1;
        size_t volume=0;
        auto bits=[](const mpz_class& v){return mpz_sizeinbase(v.get_mpz_t(),2);};
        for (unsigned v=1;v<=nv;++v) {
            clock.tick();
            if (show && !(*show)[v-1]) continue;
            const auto& w=weights.empty()?one:weights[v-1];
            for (const auto& a:w) {
                require(a.get_den()>0);
                volume+=bits(a.get_num())+bits(a.get_den());
                require(volume<=262144);
            }
            int u=map.at[v];
            if (u<0) scale*=w[0]+w[1];
            else members[u].push_back(v);
        }
        if (!scale) return mpq_class(0);
        const bool small=std::all_of(g.domain.begin(),g.domain.begin()+g.n,
            [](Word d){return std::popcount(d)<=8;});
        if (!small || show || extended>end) {
            const Profile profile(g,clock);
            if (!small) require(g.n<=64 && profile.arcs>=g.n*4);
            if (show) {
                int observed=0;
                for (const auto& member:members) observed+=!member.empty();
                require(2*profile.large>=g.n && observed>=8 &&
                        profile.arcs>=g.n*4 && profile.estimate<=40);
            }
            if (extended>end && profile.extended(g.n)) {
                clock.end=extended;
                detail+=" extended";
            }
        }
        relations::LabelWeights costs(g.n);
        bool weighted=false;
        size_t total_bits=0;
        for (int u=0;u<g.n;++u) {
            if (!g.domain[u]) return mpq_class(0);
            std::array<mpq_class,64> row;
            mpz_class denominator=1,common=0;
            for (Word labels=g.domain[u];labels;) {
                int a=take(labels);
                row[a]=1;
                for (int v:members[u]) {
                    clock.tick();
                    if (!weights.empty()) row[a]*=weights[v-1][bool(map.positive[v]&bit(a))];
                }
                if (!row[a]) { g.domain[u]&=~bit(a); continue; }
                mpz_lcm(denominator.get_mpz_t(),denominator.get_mpz_t(),row[a].get_den_mpz_t());
            }
            if (!g.domain[u]) return mpq_class(0);
            for (Word labels=g.domain[u];labels;) {
                int a=take(labels);
                auto& w=costs[u][a];
                w=row[a].get_num()*(denominator/row[a].get_den());
                mpz_gcd(common.get_mpz_t(),common.get_mpz_t(),w.get_mpz_t());
            }
            size_t width=0;
            for (Word labels=g.domain[u];labels;) {
                auto& w=costs[u][take(labels)];
                w/=common;
                weighted|=w!=1;
                width=std::max(width,bits(w));
            }
            total_bits+=width;
            require(total_bits<=24576);
            mpq_class factor(common,denominator);
            factor.canonicalize();
            scale*=factor;
            clock.check();
        }
        std::string info;
        std::optional<relations::Projection> keys;
        if (show) {
            keys.emplace(costs,clock.end);
            for (int u=0;u<g.n;++u)
                for (int v:members[u]) keys->add(u,map.positive[v]);
        }
        auto* output=keys?&*keys:nullptr;
        const auto* labels=weighted && !show?&costs:nullptr;
        if (small) {
            auto z=relation_count(g.n,g.domain,g.row,g.adj,clock.end,info,labels,output);
            if (!z) return {};
            if (!show) scale*=*z;
        } else {
            auto z=dense(g,clock,info,labels,output);
            if (!show) scale*=z;
        }
        if (keys) {
            scale*=keys->answer;
            info+=" projections="+std::to_string(keys->seen.size());
        }
        detail+=" "+info+" bits="+std::to_string(total_bits);
        clock.check();
        return scale;
    } catch (const Stop&) {} catch (const Miss&) {} catch (const relations::Miss&) {}
      catch (const std::bad_alloc&) {}
    return {};
}

std::optional<mpq_class> finite_weighted(
    unsigned nv,const Clauses& clauses,const std::vector<std::array<mpq_class,2>>& weights,
    Deadline end,std::string& detail,Deadline extended) {
    return price(nv,clauses,nullptr,weights,end,detail,extended);
}
std::optional<mpq_class> finite_projected(
    unsigned nv,const Clauses& clauses,const std::vector<bool>& show,
    const std::vector<std::array<mpq_class,2>>& weights,Deadline end,std::string& detail,Deadline extended) {
    return price(nv,clauses,&show,weights,end,detail,extended);
}
} // namespace Structural
