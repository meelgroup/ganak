// SPDX-License-Identifier: MIT
#pragma once
#include "../bit_sets.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <map>
#include <random>
#include <utility>

namespace Structural::binary {
using bits::Word;
using bits::Set;
using bits::bit;
using bits::Stop;
using bits::Budget;
struct Unsat {};

// Literal 2*v is the positive literal. Every implication also contributes
// its contrapositive, so a failed branch implies the opposite literal.
struct Formula {
    int n = 0, unused = 0;
    std::vector<std::vector<int>> edges, reach;
    // A caller can request a support map for signed literal prices.
    // Other nonnegative indices refer to the residual formula.
    static constexpr int free_bit=-1,forced_false=-2,forced_true=-3;
    Formula(int vars, const Clauses& clauses, Budget time,
            std::vector<int>* map=nullptr,const std::vector<bool>* show=nullptr) {
        if (map) map->assign(vars,free_bit);
        std::vector<std::vector<int>> arcs(2*vars);
        std::vector<int> units;
        auto encode=[&](int x) {
            if (x==0 || x < -vars || x>vars) throw Stop{};
            return 2*(std::abs(x)-1)+(x<0);
        };
        for (const auto& c:clauses) {
            if (c.empty()) throw Unsat{};
            if (c.size()>2) throw Stop{};
            const int a=encode(c[0]), b=encode(c.back());
            if (a==b) units.push_back(a);
            else if ((a^1)!=b) {
                arcs[a^1].push_back(b);
                arcs[b^1].push_back(a);
            }
        }
        // Unit propagation precedes closure computation. Drop assigned
        // variables from the graph and retain every free variable as a factor.
        std::vector<bool> fixed(2*vars);
        for (size_t i=0;i<units.size();++i) {
            int v=units[i];
            if (fixed[v^1]) throw Unsat{};
            if (fixed[v]) continue;
            fixed[v]=true;
            for (int x:arcs[v]) units.push_back(x);
        }
        if (map) for (int v=0;v<vars;++v) {
            if (fixed[2*v]) (*map)[v]=forced_true;
            if (fixed[2*v+1]) (*map)[v]=forced_false;
        }
        std::vector<int> live;
        for (int v=0;v<2*vars;v+=2) if (!fixed[v] && !fixed[v+1]) {
            bool used=false;
            for (int x:{v,v+1}) for (int y:arcs[x]) used |= !fixed[y];
            if (used) live.push_back(v);
            else ++unused;
        }
        if (live.size()>768) throw Stop{};
        // A literal reaching its negation can never hold. Record transitive
        // implications before removing all such forced choices.
        std::vector<std::vector<int>> paths(2*vars);
        std::vector<int> seen(2*vars,-1);
        for (int v:live) for (int x:{v,v+1}) {
            time.check();
            auto& path=paths[x];
            seen[x]=x;
            path.push_back(x);
            for (size_t j=0;j<path.size();++j)
                for (int y:arcs[path[j]]) if (!fixed[y] && seen[y]!=x) {
                    seen[y]=x;
                    path.push_back(y);
                }
        }
        std::vector<int> index(2*vars,-1);
        auto fails=[&](int x) {
            return std::find(paths[x].begin(),paths[x].end(),x^1)!=paths[x].end();
        };
        for (int v:live) {
            if (fails(v) && fails(v+1)) throw Unsat{};
            if (fails(v) || fails(v+1)) {
                if (map) (*map)[v/2]=fails(v)?forced_false:forced_true;
                continue;
            }
            if (show && !(*show)[v/2]) continue;
            if (map) (*map)[v/2]=n;
            index[v]=2*n;
            index[v+1]=2*n+1;
            ++n;
        }
        if (n>512) throw Stop{};
        edges.resize(n*2);
        reach.resize(n*2);
        for (int v:live) if (index[v]>=0) for (int x:{v,v+1}) {
            // Resolution of hidden variables in a 2-CNF yields exactly
            // the implications on visible endpoints connected by paths.
            const auto& adjacent=show?paths[x]:arcs[x];
            for (int y:adjacent) if (index[y]>=0 && x!=y) edges[index[x]].push_back(index[y]);
            for (int y:paths[x]) if (index[y]>=0) reach[index[x]].push_back(index[y]);
        }
    }
};

// For any satisfying reference assignment, each model is a set of flips.
// A flip forces other flips and excludes incompatible flips. The minimal
// generators are pairwise incomparable under implication, and mutually
// compatible. Conversely every such set gives exactly one model by closure.
// For mutually implying flips, retain a single representative.
struct Independent {
    using Mask=Set<8>;
    Mask all;
    std::array<Mask,512> allowed{};
    int vertices=0, degreeSum=0;
    Budget time;
    Word visits=0;
    Independent(const Formula& f,Budget t):time(t) {
        std::vector<int> base(f.n,-1);
        for (int i=0;i<f.n;++i) if (base[i]<0) {
            int x=2*i+(f.reach[2*i+1].size()<f.reach[2*i].size());
            for (int y:f.reach[x]) {
                if (base[y/2]==(y^1)) throw Stop{};
                base[y/2]=y;
            }
        }
        std::vector<Mask> forces(f.n), conflict(f.n);
        for (int i=0;i<f.n;++i) for (int y:f.reach[base[i]^1]) {
            int j=y/2;
            if (base[j]!=y) forces[i].add(j);
            conflict[i].add(j);
            conflict[j].add(i);
        }
        for (int i=0;i<f.n;++i) {
            bool representative=true;
            for (int j=0;j<i;++j)
                if (forces[i].has(j) && forces[j].has(i)) representative=false;
            if (representative) all.add(i);
        }
        vertices=all.size();
        for (int i=0;i<f.n;++i) if (all.has(i)) {
            allowed[i]=all-conflict[i];
            degreeSum+=vertices-1-allowed[i].size();
        }
    }
    // Count by first chosen vertex. Once the candidate set is small,
    // compress its induced graph into one machine word per row.
    Word small(Word s,const Word* rows,const uint16_t* table,unsigned limit) {
        if ((++visits & 65535)==0) time.check();
        Word total=table[s&(limit-1)];
        while (s>=limit) {
            int v=63-std::countl_zero(s);
            s^=bit(v);
            Word next=s&rows[v];
            if (next==s && next>=limit) {
                auto suffix=small(next,rows,table,limit);
                bits::checked_add(total,suffix);
                bits::checked_add(total,suffix-table[s&(limit-1)]);
                break;
            }
            bits::checked_add(total,next<limit ? table[next] : small(next,rows,table,limit));
        }
        return total;
    }
    Word count(Mask s) {
        if ((++visits & 1023)==0) time.check();
        Word total=1;
        while (s.any()) {
            int k=s.size();
            if (k<=64) {
                int ids[64];
                Word rows[64]{};
                for (int i=0;i<k;++i) ids[i]=s.take();
                for (int i=0;i<k;++i) for (int j=0;j<i;++j)
                    rows[i] |= Word(allowed[ids[i]].has(ids[j]))<<j;
                // Tabulate the count on every subset of a small tail.
                // All other choices repeatedly restrict that same tail.
                uint16_t table[1024];
                unsigned limit=1u<<std::min(10,k/5);
                table[0]=1;
                for (unsigned base=1,i=0;base<limit;base*=2,++i)
                    for (unsigned t=0;t<base;++t)
                        table[base+t]=table[t]+table[t&rows[i]];
                Word mask=k==64 ? ~Word(0) : bit(k)-1;
                bits::checked_add(total,small(mask,rows,table,limit)-1);
                break;
            }
            const int i=s.take();
            auto next=s&allowed[i];
            auto suffix=count(next);
            bits::checked_add(total,suffix);
            if (next==s) {
                bits::checked_add(total,suffix-1);
                break;
            }
        }
        return total;
    }
};

// For small sparse graphs, explicit enumeration of independent sets can
// dwarf the number of residual graphs. Cache by live mask, factor isolated
// vertices and components, then branch on a maximum-degree vertex. Both
// branches fit in a double word since the initial graph has <128 vertices.
class Compact {
    using Bits=__uint128_t;
    struct Slot {
        Bits mask,value;
    };
    Budget time;
    std::vector<Slot> memo;
    Bits full=0, edges[128]{};
    Word visits=0;
    static Bits singleton(int v) { return Bits(1)<<v; }
    static int first(Bits s) {
        return Word(s) ? std::countr_zero(Word(s)) : 64+std::countr_zero(Word(s>>64));
    }
    static int size(Bits s) {
        return std::popcount(Word(s))+std::popcount(Word(s>>64));
    }
    static Word hash(Bits s) {
        Word h=Word(s)*0x9e3779b97f4a7c15ULL+Word(s>>64)*0xd6e8feb86659fd93ULL;
        h^=h>>29;
        h*=0xd6e8feb86659fd93ULL;
        return h^(h>>32);
    }
    Bits count(Bits s) {
        if ((++visits&4095)==0) time.check();
        if (!(s&(s-1))) return 1+(s!=0);
        Slot& slot=memo[hash(s)&(memo.size()-1)];
        if (slot.mask==s) return slot.value;
        int pivot=0,degree=0,free=0;
        Bits live=s;
        for (Bits q=s;q;q&=q-1) {
            int v=first(q);
            int d=size(edges[v]&s);
            if (!d) { ++free; live^=singleton(v); }
            else if (d>degree) { degree=d; pivot=v; }
        }
        Bits result=1;
        if (degree==1) result=count(live&~(edges[pivot]|singleton(pivot)))*3;
        else if (degree>=2) {
            // Connectivity tests pay off mainly after some neighbors
            // have disappeared. Skipping one can only lose a factorization.
            Bits part=live;
            if (degree<=4) {
                part=singleton(pivot);
                Bits todo=part;
                while (todo) {
                    int i=first(todo);
                    todo&=todo-1;
                    Bits fresh=edges[i]&live&~part;
                    todo|=fresh;
                    part|=fresh;
                }
            }
            if (part!=live) result=count(part)*count(live^part);
            else {
                Bits rest=live^singleton(pivot);
                result=count(rest)+count(rest&~edges[pivot]);
            }
        }
        result<<=free;
        slot={s,result};
        return result;
    }
public:
    explicit Compact(const Independent& g):time(g.time) {
        auto remaining=g.all;
        int n=g.vertices;
        if (n>=128) throw Stop{};
        int ids[128];
        for (int i=0;i<n;++i) {
            ids[i]=remaining.take();
            full|=singleton(i);
        }
        for (int i=0;i<n;++i) for (int j=0;j<n;++j)
            if (i!=j && !g.allowed[ids[i]].has(ids[j])) edges[i]|=singleton(j);
    }
    mpz_class run(std::string& detail) {
        using namespace std::chrono;
        auto left=time.end-steady_clock::now();
        int bits=left<100ms?12:left<1s?16:left<5s?18:20;
        bits=std::min(bits,std::max(4,size(full)-1));
        time.check();
        memo.resize(size_t(1)<<bits);
        time.check();
        auto z=count(full);
        detail+=" calls "+std::to_string(visits);
        return bits::as_integer(z);
    }
};

// Construct a static elimination tree. At each node only exterior vertices
// adjacent to its subtree can constrain the subtree. We estimate the
// number of distinct restrictions, discounting identical singleton effects
// and pairwise dependencies. Scores affect only search order and cache size.
template<int W> class Schedule {
    using Mask=Set<W>;
    using Order=std::vector<int>;
    const int n;
    Budget time;
    std::mt19937 random{977};
    std::vector<Mask> neighbor, dependent, positive;
    std::vector<Order> adj;
    Mask full;
    std::vector<int> parent;
    std::vector<Mask> component, boundary;
    struct Estimate { Word tag=0; double value=0; };
    std::vector<Estimate> memo;

    double uniform() { return double(random())/4294967296.; }
    int root(int v) {
        while (parent[v]!=v) {
            parent[v]=parent[parent[v]];
            v=parent[v];
        }
        return v;
    }
    Order greedy(double noise) {
        auto graph=neighbor;
        Mask remaining=full;
        Order order;
        while (remaining.any()) {
            time.check();
            int winner=-1;
            double low=1e30;
            for (auto iter=remaining;iter.any();) {
                int i=iter.take();
                int fill=0;
                for (auto q=graph[i];q.any();) fill+=(graph[i]-graph[q.take()]).size()-1;
                double cost=(1+fill+1.5*graph[i].size())*(1+noise*uniform());
                if (cost<low) { low=cost; winner=i; }
            }
            order.push_back(winner);
            remaining.erase(winner);
            for (auto q=graph[winner];q.any();) {
                int j=q.take();
                graph[j]|=graph[winner];
                graph[j].erase(winner);
                graph[j].erase(j);
            }
        }
        return order;
    }
    double weight(Mask inside,Mask outside) {
        const int size=inside.size();
        if (size<=8) return double(1u<<std::min(size,outside.size()));
        Word hash=0;
        for (auto v:inside.data) hash=(hash^v)*0x9e3779b97f4a7c15ULL;
        hash^=hash>>31;
        Estimate& slot=memo[hash&(memo.size()-1)];
        if (slot.tag==hash && hash) return slot.value;
        Mask hit[2], distinct=outside;
        for (auto q=outside;q.any();) {
            int v=q.take();
            auto targets=neighbor[v]&inside;
            if (targets.size()!=1) continue;
            auto& seen=hit[(positive[v]&inside).any()];
            if ((seen&targets).any()) distinct.erase(v);
            else seen|=targets;
        }
        double width=distinct.size();
        while (distinct.any()) {
            int v=distinct.take();
            auto coupled=distinct&dependent[v];
            if (coupled.any()) {
                distinct.erase(coupled.first());
                width-=0.415;
            }
        }
        slot={hash,std::exp2(std::min(double(size),width))};
        return slot.value;
    }
    double score(const Order& order) {
        Mask processed;
        double total=0;
        for (int i:order) {
            parent[i]=i;
            Mask inside,outside=neighbor[i];
            inside.add(i);
            for (int j:adj[i]) if (processed.has(j)) {
                int r=root(j);
                if (r==i) continue;
                parent[r]=i;
                inside|=component[r];
                outside|=boundary[r];
            }
            processed.add(i);
            component[i]=inside;
            boundary[i]=outside-processed;
            total+=weight(inside,boundary[i]);
        }
        return std::log2(total);
    }
public:
    Schedule(const Formula& f,Budget t):n(f.n),time(t),neighbor(n),dependent(n),positive(n),
        adj(n),parent(n),component(n),boundary(n),memo(n>=64 ? 1<<16 : 256) {
        for (int i=0;i<n;++i) {
            full.add(i);
            for (int x:{2*i,2*i+1}) {
                for (int y:f.edges[x]) {
                    neighbor[i].add(y/2);
                    if (y%2==0) positive[i].add(y/2);
                }
                for (int y:f.reach[x]) dependent[i].add(y/2);
            }
            for (auto q=neighbor[i];q.any();) adj[i].push_back(q.take());
        }
    }
    std::pair<Order,double> optimize() {
        auto best=greedy(0);
        double value=score(best);
        if (n<64 || value<=22) return {best,value};
        using Clock=std::chrono::steady_clock;
        auto start=Clock::now();
        auto stop=std::min(start+(time.end-start)/6,start+std::chrono::seconds(9));
        constexpr int rounds=15000;
        for (int trial=0; trial<10 && value>22; ++trial) {
            auto cur=trial%3==2 ? best : greedy(0.7*uniform());
            double current=score(cur);
            for (int k=0;k<rounds;++k) {
                if ((k&127)==0 && Clock::now()>=stop) return {best,value};
                int a=random()%n, b=random()%n;
                if (random()%5<3) b=std::clamp(a+int(random()%51)-25,0,n-1);
                if (a==b) continue;
                auto next=cur;
                if (random()%4==0) std::swap(next[a],next[b]);
                else if (a<b) std::rotate(next.begin()+a,next.begin()+a+1,next.begin()+b+1);
                else std::rotate(next.begin()+b,next.begin()+a,next.begin()+a+1);
                double delta=score(next);
                double heat=std::exp2(-0.2-6.*k/rounds);
                if (delta<=current || uniform()<std::exp((current-delta)/heat)) {
                    cur.swap(next);
                    current=delta;
                    if (current<value) { std::copy(cur.begin(),cur.end(),best.begin()); value=current; }
                }
            }
        }
        return {best,value};
    }
};

// A remaining variable cannot force the opposite of any prior assignment:
// contraposition would already have forced that variable too. Thus after
// propagation each subproblem is the original CNF induced on the live mask.
// Static suffix components are supersets of the actual live components.
template<int W> class Counter {
    using Mask=Set<W>;
    using Wide=__uint128_t;
    struct Slot {
        Mask key;
        Word lo,hi;
    };
    struct Step {
        Mask neighbor,closure[2],block;
    };
    Budget time;
    std::vector<Step> steps;
    std::vector<Slot> memo;
    Mask full;
    Word calls=0;
    // Large counts are rare near narrow leaves. Store only their indices
    // in the fixed-size cache, and limit additional GMP storage separately.
    static constexpr Wide tag=Wide(1)<<127;
    std::vector<mpz_class> large;
    mpz_class unpack(Wide z) const {
        if (z>=tag) return large[size_t(z-tag)];
        return bits::as_integer(z);
    }
    Wide pack(mpz_class z) {
        if (large.size()>=262144) throw Stop{};
        large.emplace_back(std::move(z));
        return tag+(large.size()-1);
    }
    Wide add(Wide x,Wide y) {
        if ((x|y)<tag && x+y<tag) return x+y;
        return pack(unpack(x)+unpack(y));
    }
    Wide multiply(Wide x,Wide y) {
        Wide z;
        if ((x|y)<tag && !__builtin_mul_overflow(x,y,&z) && z<tag) return z;
        return pack(unpack(x)*unpack(y));
    }
    static Word hash(const Mask& key) {
        Word h=0;
        for (int i=0;i<W;++i)
            h+=key.data[i]*(0x9e3779b97f4a7c15ULL+Word(i)*0xd6e8feb86659fd92ULL);
        h^=h>>29;
        h*=0xd6e8feb86659fd93ULL;
        return h^(h>>32);
    }
    Wide count(Mask live) {
        if ((++calls&16383)==0) time.check();
        if (!live.any()) return 1;
        const int v=live.first();
        const auto& step=steps[v];
        if (!(step.neighbor&live).any()) {
            live.erase(v);
            Wide child=count(live);
            return add(child,child);
        }
        auto part=live&step.block;
        if (part!=live) {
            Wide left=count(part);
            return multiply(left,count(live-part));
        }
        Slot& slot=memo[hash(live)&(memo.size()-1)];
        if (slot.key==live) return (Wide(slot.hi)<<64)|slot.lo;
        Wide lo=count(live-step.closure[0]);
        Wide sum=add(lo,count(live-step.closure[1]));
        slot={live,Word(sum),Word(sum>>64)};
        return sum;
    }
public:
    Counter(const Formula& f,Budget t,const std::vector<int>& order):time(t),steps(f.n) {
        std::vector<int> index(f.n);
        for (int i=0;i<f.n;++i) {
            index[order[i]]=i;
            full.add(i);
        }
        for (int i=0;i<f.n;++i) for (int side:{0,1}) {
            int x=2*order[i]+side;
            for (int y:f.edges[x]) steps[i].neighbor.add(index[y/2]);
            for (int y:f.reach[x]) steps[i].closure[side].add(index[y/2]);
        }
        auto suffix=full;
        for (int i=0;i<f.n;++i) {
            Mask todo;
            todo.add(i);
            Mask remaining=suffix-todo;
            while (todo.any()) {
                const auto& adjacent=steps[todo.take()].neighbor;
                todo|=remaining&adjacent;
                remaining=remaining-adjacent;
            }
            steps[i].block=suffix-remaining;
            suffix.erase(i);
        }
    }
    void prepare(double score) {
        int bits=std::clamp(int(std::ceil(score)),8,W<=4 ? 24 : 23);
        using namespace std::chrono;
        auto left=time.end-steady_clock::now();
        int cap=left<100ms?12:left<1s?16:left<5s?19:left<30s?22:24;
        bits=std::min(bits,cap);
        time.check();
        memo.resize(size_t(1)<<bits);
        time.check();
    }
    mpz_class run(double score,std::string& detail) {
        prepare(score);
        auto z=unpack(count(full));
        detail+=" calls "+std::to_string(calls);
        return z;
    }

    using Price=std::pair<int,std::array<mpq_class,2>>;
    mpq_class conditioned(const Formula& f,const std::vector<int>& order,
        const std::vector<Price>& prices,double score,std::string& detail) {
        // Condition only the few nonconstant prices. Propagation includes
        // their forced signs, so contradictory assignments are discarded
        // before any coefficient is combined. Once all prices are fixed,
        // identical residual masks really are the same unweighted problem.
        std::vector<int> idx(f.n);
        for (int i=0;i<f.n;++i) idx[order[i]]=i;
        std::map<std::array<Word,W>,mpq_class> roots;
        auto images=[&](auto& self,unsigned pos,Mask live,Mask yes,mpq_class factor)->void {
            if (!factor) return;
            time.check();
            if (pos==prices.size()) {
                roots[live.data]+=factor;
                return;
            }
            const auto& [v,pair]=prices[pos];
            for (int side:{0,1}) {
                Mask rest=live,positive=yes;
                bool ok=true;
                for (int literal:f.reach[2*v+side]) {
                    const int u=idx[literal/2];
                    const bool value=!(literal&1);
                    if (!rest.has(u) && positive.has(u)!=value) {ok=false;break;}
                    rest.erase(u);
                    if (value) positive.add(u);
                }
                if (ok) self(self,pos+1,rest,positive,factor*pair[1-side]);
            }
        };
        images(images,0,full,{},1);
        detail+=" roots "+std::to_string(roots.size());
        prepare(score);
        mpq_class sum;
        for (const auto& [words,coefficient]:roots) if (coefficient!=0)
            sum+=coefficient*unpack(count(Mask{words}));
        detail+=" calls "+std::to_string(calls);
        return sum;
    }
};

template<int W> mpz_class sparse(const Formula& f,Budget time,std::string& detail) {
    auto [order,score]=Schedule<W>(f,time).optimize();
    std::reverse(order.begin(),order.end());
    detail="closure "+std::to_string(f.n)+" score "+std::to_string(score);
    return Counter<W>(f,time,order).run(score,detail);
}

// Exact sparse pricing and projection over arbitrary binary clauses.
// A price pair is indexed by Boolean value, with false in position zero.
inline std::optional<mpq_class> priced(unsigned n,const Clauses& cs,
        const std::vector<bool>& show,const std::vector<std::array<mpq_class,2>>& weights,
        Deadline end,std::string& detail,Deadline extended={}) {
    if (!n || n>4096 || cs.size()>200000 || (!weights.empty() && weights.size()!=n) ||
        (!show.empty() && show.size()!=n)) return {};
    try {
        Budget time{end};
        time.check();
        std::vector<int> map;
        const bool projected=!show.empty() && std::find(show.begin(),show.end(),false)!=show.end();
        Formula f(n,cs,time,&map,projected?&show:nullptr);
        if (f.n>256) return {};
        std::vector<Counter<4>::Price> active;
        const std::array<mpq_class,2> one{1,1};
        mpq_class scale=1;
        size_t volume=0;
        for (unsigned v=0;v<n;++v) {
            if (projected && !show[v]) continue;
            const auto& w=weights.empty()?one:weights[v];
            for (const auto& value:w) {
                if (value.get_den()<=0) return {};
                volume+=mpz_sizeinbase(value.get_num_mpz_t(),2)+mpz_sizeinbase(value.get_den_mpz_t(),2);
                if (volume>131072) return {};
            }
            const int id=map[v];
            if (id==Formula::free_bit) scale*=w[0]+w[1];
            else if (id<0) scale*=w[id==Formula::forced_true];
            else if (w[0]==w[1]) scale*=w[0];
            else active.emplace_back(id,w);
            if (!scale) return mpq_class(0);
        }
        if (active.size()>8) return {};
        if (!f.n) return scale;
        auto [order,score]=Schedule<4>(f,time).optimize();
        time.check();
        std::reverse(order.begin(),order.end());
        detail="binary priced "+std::to_string(f.n)+" score "+std::to_string(score)
            +" prices "+std::to_string(active.size());
        if (extended>end && f.n>=96 && active.size()<=6 && score>=24 && score<=35) {
            time.end=extended;
            detail+=" extended";
        }
        auto z=Counter<4>(f,time,order).conditioned(f,order,active,score,detail);
        time.check();
        return mpq_class(scale*z);
    } catch (const Stop&) {return {};}
      catch (const Unsat&) {detail="contradiction"; return mpq_class(0);}
      catch (const std::bad_alloc&) {return {};}
}

inline Result solve(unsigned n,const Clauses& cs,Deadline end,std::string& detail) {
    if (n>4096 || cs.size()>200000) return {};
    try {
        Budget time{end};
        time.check();
        Formula f(n,cs,time);
        Independent graph(f,time);
        mpz_class answer;
        if (!f.n) answer=1;
        else if (graph.degreeSum*4>graph.vertices*graph.vertices) {
            detail="independent "+std::to_string(graph.vertices);
            Word a=graph.count(graph.all);
            detail+=" visits "+std::to_string(graph.visits);
            answer=bits::as_integer(a);
        } else if (graph.vertices<=96 && graph.degreeSum>=graph.vertices*3) {
            detail="independent residual "+std::to_string(graph.vertices);
            answer=Compact(graph).run(detail);
        } else if (f.n<=256) answer=sparse<4>(f,time,detail);
        else answer=sparse<8>(f,time,detail);
        time.check();
        return mpz_class(answer<<f.unused);
    } catch (const Stop&) {return {};}
      catch (const Unsat&) {detail="contradiction"; return mpz_class(0);}
      catch (const std::bad_alloc&) {return {};}
}
} // namespace Structural::binary
