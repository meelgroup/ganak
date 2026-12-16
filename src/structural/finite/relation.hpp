// SPDX-License-Identifier: MIT
// A bit-sliced binary CSP engine. Compile every local value to its full effect
// on every neighbouring domain. A shared column number is a choice of storage,
// never a claim that two distinct local values are interchangeable.
#pragma once
#include "../api.hpp"
#include "../bit_sets.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <numeric>
#include <string>
#include <vector>
#include <variant>
#include <unordered_map>
#include <unordered_set>

namespace Structural::relations {
using bits::Word;
using Mask=bits::Set<4>;
using Domains=std::array<Word,256>;
using Tables=std::vector<std::vector<std::vector<Word>>>;
using Neighbors=std::vector<std::vector<int>>;
struct Miss {};
// Exact subtotals. Keep a single machine word on the ordinary nonnegative
// path and widen only the subtotal whose next operation would overflow.
// A wide child or cache entry never forces the rest of the search to replay.
class Count {
    std::variant<Word, mpz_class> value;
public:
    Count(Word v=0) : value(v) {}

    mpz_class integer() const {
        if (const auto* v=std::get_if<Word>(&value)) return bits::as_integer(*v);
        return std::get<mpz_class>(value);
    }

    bool zero() const {
        if (const auto* v=std::get_if<Word>(&value)) return !*v;
        return std::get<mpz_class>(value)==0;
    }

    void add(const Count& term, unsigned copies=1) {
        if (!copies) return;
        const auto* part=std::get_if<Word>(&term.value);
        if (auto* small=std::get_if<Word>(&value); small && part) {
            const Word room=~Word(0)-*small;
            if (copies==1 ? *part<=room : *part<=room/copies) {
                *small+=*part*copies;
                return;
            }
        }
        // Materialize the GMP expression before replacing either operand.
        value=mpz_class(integer()+term.integer()*copies);
    }

    void weight(const mpz_class& w) {
        if (w==1 || zero()) return;
        if (auto* large=std::get_if<mpz_class>(&value)) *large*=w;
        else value=mpz_class(integer()*w);
    }

    void multiply(const Count& factor) {
        const auto* b=std::get_if<Word>(&factor.value);
        if (auto* a=std::get_if<Word>(&value); a && b && (!*b || *a<=~Word(0)/ *b)) {
            *a*=*b;
            return;
        }
        value=mpz_class(integer()*factor.integer());
    }
};
inline void require(bool b) { if (!b) throw Miss{}; }
inline int take(Word& b) { int i=std::countr_zero(b); b&=b-1; return i; }
inline Word bit(int i) { return Word(1)<<i; }
struct Record {
    Deadline end;
    Word nodes=0;
    void check() const {
        if (std::chrono::steady_clock::now()>=end) throw Miss{};
    }
};
using Labels=std::array<int,8>;
using LabelWeights=std::vector<std::array<mpz_class,64>>;

#include "projection.hpp"

struct Layer {
    Mask adjacent;
    // row[a][b] contains the variables losing value b when this one takes a.
    std::array<std::array<Mask,8>,8> row{};
    std::array<unsigned char,8> targets{};
};
struct Program {
    int width=0;
    std::array<Mask,8> initial{}, exception[8]{};
    Mask active{};
    bool aligned=true;
    std::vector<std::array<mpz_class,8>> cost;
    // If every global label permutation preserves the unweighted tables,
    // a clique of k mutually incompatible equal-label choices can be fixed
    // to labels 0,...,k-1. Retain one permutation per ordered image of those
    // k labels. Each labelled solution has exactly one inverse image with
    // the prescribed clique, even if some other labels are never used.
    std::array<unsigned char,256> priced{};
    std::vector<int> special;
    bool symmetric=true,all_images=false;
    Projection* projection;
    std::vector<Action> actions;
    void condition(Record& tick) {
        if ((!projection && (cost.empty() || special.size()>10)) || !symmetric ||
            width<3 || width>5 || special.empty() || layer.size()<12) return;
        for (int a=0;a<width;++a) if (!(initial[a]==active)) return;
        // The size affects only work. Every selected pair has been checked.
        std::vector<int> best;
        unsigned best_score=0;
        for (int u=0;u<int(layer.size());++u) {
            tick.check();
            std::vector<int> clique{u};
            auto choices=layer[u].row[0][0];
            unsigned score=choices.size();
            while (choices && int(clique.size())<width-1) {
                int next=-1,high=-1;
                for (Mask c=choices;c;) {
                    int v=c.first();c=c-flag[v];
                    const auto& row=layer[v].row[0][0];
                    int value=257*(row&choices).size()+row.size();
                    if (value>high) { high=value; next=v; }
                }
                clique.push_back(next);
                choices=choices&layer[next].row[0][0];
                score+=layer[next].adjacent.size();
            }
            if (clique.size()>best.size() ||
                (clique.size()==best.size() && score>best_score)) {
                best=std::move(clique);best_score=score;
            }
        }
        if (best.size()<2) return;
        all_images=(int(best.size())==width-1);
        Action perm{};
        auto images=[&](auto& self,unsigned pos,Word free)->void {
            if (pos==best.size()) {
                // The image of the clique is fixed. Complete the bijection
                // deterministically to avoid counting the same image twice.
                while (free) perm[pos++]=take(free);
                actions.push_back(perm);
                return;
            }
            for (Word labels=free;labels;) {
                int a=take(labels);
                perm[pos]=a;
                self(self,pos+1,free^bit(a));
            }
        };
        images(images,0,bit(width)-1);
        for (int j=0;j<int(best.size());++j)
            for (int a=0;a<width;++a) if (a!=j) initial[a]=initial[a]-flag[best[j]];
        // An apparent local symmetry may change a price under a different
        // global image. Wait until all priced domains have been fixed.
        for (int a=0;a<width;++a) for(int b=a+1;b<width;++b)
            for (int u:special) exception[a][b]=exception[a][b]|flag[u];
    }

    std::vector<Layer> layer;
    std::array<Mask,256> flag{};
    // Contract a variable if every compatible assignment to its remaining
    // neighbours has exactly the same number of extensions. No equality of
    // local labels or completeness of a neighbourhood is assumed.
    int constant_extensions(int u,Mask boundary) const {
        int extensions=-1;
        auto visit=[&](auto& self,Mask left, const std::array<Mask,8>& domains)->bool {
            if(!left) {
                int count=0;
                for(int a=0;a<width;++a) count+=bool(domains[a]&flag[u]);
                if(extensions<0) extensions=count;
                return extensions==count;
            }
            const int v=left.first();
            left=left-flag[v];
            for(int a=0;a<width;++a) if(domains[a]&flag[v]) {
                auto child=domains;
                for(Word cols=layer[v].targets[a];cols;) {
                    int b=take(cols);
                    child[b]=child[b]-layer[v].row[a][b];
                }
                if(!self(self,left,child))return false;
            }
            return true;
        };
        // If the boundary is inconsistent there are no global solutions.
        return visit(visit,boundary,initial)?std::max(extensions,0):-1;
    }
    mpz_class contract(Record& tick) {
        mpz_class multiplier=1;
        Mask pending=active;
        while(pending) {
            const int u=pending.first();
            pending=pending-flag[u];
            const auto boundary=layer[u].adjacent&active;
            if(boundary.size()>3)continue;
            tick.check();
            const int factor=constant_extensions(u,boundary);
            if(factor<0)continue;
            if(!factor)return 0;
            multiplier*=factor;
            active=active-flag[u];
            for(auto& col:initial)col=col-flag[u];
            pending=pending|boundary;
        }
        return multiplier;
    }
    Program(int n, const Domains& live, const Tables& tab,
            const Neighbors& adj, Record& tick, const LabelWeights* labels=nullptr,
            Projection* output=nullptr) : projection(output),layer(n) {
        require(!projection || (!labels && projection->original.size()==size_t(n)));
        if (labels) {
            require(int(labels->size())==n);
            cost.resize(n);
        }
        std::vector<Labels> values(n), index(n);
        std::vector<int> sizes(n);
        for (int u=0;u<n;++u) {
            require(live[u] && std::popcount(live[u])<=8);
            for (Word x=live[u];x;) values[u][sizes[u]++]=take(x);
            width=std::max(width,sizes[u]);
            flag[u].add(u);
            active=active|flag[u];
        }
        // A missing reverse arc would invalidate order-independent search.
        // Validate incidence even when called outside the usual compiler.
        std::vector<Mask> arcs(n);
        for (int u=0;u<n;++u) {
            require(int(tab[u].size())==n);
            for (int v:adj[u]) {
                require(v>=0 && v<n && u!=v);
                arcs[u]=arcs[u]|flag[v];
            }
        }
        for (int u=0;u<n;++u) for (int v:adj[u]) require(bool(arcs[v]&flag[u]));
        // Traverse a spanning forest. Align as many forbidden pairs as
        // possible. Unmatched and conflicting pairs remain explicit.
        std::vector<unsigned char> seen(n);
        for(int pass=width;pass>=1;--pass)for(int root=0;root<n;++root) {
            if(seen[root] || sizes[root]!=pass)continue;
            std::iota(index[root].begin(),index[root].end(),0);
            std::vector<int> q{root};seen[root]=1;
            for(size_t j=0;j<q.size();++j) {
                int u=q[j];
                tick.check();
                require(int(tab[u].size())==n);
                for(int v:adj[u]) {
                    require(v>=0 && v<n && u!=v);
                    require(tab[u][v].size()>=size_t(std::bit_width(live[u])));
                    if(seen[v])continue;
                    seen[v]=1;q.push_back(v);
                    unsigned avail=(1u<<width)-1;
                    index[v].fill(-1);
                    for(int i=0;i<sizes[u];++i) {
                        auto ban=tab[u][v][values[u][i]]&live[v];
                        if(!std::has_single_bit(ban))continue;
                        int k=std::popcount(live[v]&(ban-1));
                        int a=index[u][i];
                        if(index[v][k]>=0)continue;
                        index[v][k]=a;avail&=~(1u<<a);
                    }
                    for(int k=0;k<sizes[v];++k)if(index[v][k]<0) {
                        index[v][k]=std::countr_zero(avail);avail&=avail-1;
                    }
                }
            }
        }
        for(int u=0;u<n;++u) {
            tick.check();
            auto& L=layer[u];
            for(int i=0;i<sizes[u];++i) {
                int a=index[u][i];initial[a]=initial[a]|flag[u];
                if (projection) {
                    projection->original[u][a]=values[u][i];
                    priced[u]=projection->visible[u];
                }
                if (labels) {
                    cost[u][a]=(*labels)[u][values[u][i]];
                    if (cost[u][a]!=1) priced[u]=1;
                }
            }
            if (priced[u]) special.push_back(u);
            for(int v:adj[u]) {
                require(tab[v][u].size()>=size_t(std::bit_width(live[v])));
                for(int i=0;i<sizes[u];++i) {
                    int a=index[u][i];
                    Word ban=tab[u][v][values[u][i]]&live[v];
                    for(int j=0;j<sizes[v];++j) {
                        int b=index[v][j];
                        bool forward=ban&bit(values[v][j]);
                        bool reverse=tab[v][u][values[v][j]]&bit(values[u][i]);
                        require(forward==reverse);
                        if(!forward)continue;
                        L.adjacent=L.adjacent|flag[v];
                        L.row[a][b]=L.row[a][b]|flag[v];
                        L.targets[a]|=uint8_t(1u<<b);
                        if(a!=b)aligned=false;
                    }
                }
            }
        }
        // A transposition can be used only where both transposed columns
        // agree and the binary tables are unchanged by that permutation.
        for(int u=0;u<n;++u) {
            auto& L=layer[u];
            for(int a=0;a<width;a++)for(int b=a+1;b<width;b++) {
                bool mismatch=!(L.row[a][a]==L.row[b][b]);
                if(!aligned){
                    mismatch|=!(L.row[a][b]==L.row[b][a]);
                    for(int i=0;i<width && !mismatch;++i) if(i!=a && i!=b)
                        mismatch=!(L.row[i][a]==L.row[i][b] && L.row[a][i]==L.row[b][i]);
                }
                // Test global structural symmetry before considering prices.
                if (mismatch) symmetric=false;
                // A permutation must preserve the weights of every still
                // active label, including the value now being branched on.
                if (labels && cost[u][a]!=cost[u][b]) mismatch=true;
                if (projection && priced[u]) mismatch=true;
                if(mismatch)exception[a][b]=exception[a][b]|flag[u];
            }
        }
    }
};

// Delay products until the child is known to be nonzero. A search path
// fixes at most 256 distinct variables. Each recursive call uses its own
// contiguous part of the trail, addressed by the caller's end position.
struct WeightTrail {
    const Program& p;
    std::array<const mpz_class*,256> items{};
    Choice chosen{};
    std::unordered_map<unsigned,mpz_class> totals;
    explicit WeightTrail(const Program& program):p(program) {}

    void bind(int u,int a,unsigned& used) {
        if (!p.projection && p.actions.empty()) items[used]=&p.cost[u][a];
        else chosen[u]=a;
        ++used;
    }
    // With orbit sums, an unfinished product depends on upstream labels.
    // Once completed it multiplies the unpriced remainder outside the cache.
    bool cacheable(unsigned used) const {
        if (p.projection) return used==p.special.size();
        return p.actions.empty() || !used || used==p.special.size();
    }
    bool hidden(unsigned used) const {
        return p.projection && used==p.special.size();
    }
    mpz_class coefficient() {
        unsigned key=0;
        if (p.all_images) {
            // Summing a full permutation group depends only on equality
            // of the selected labels. Partial images keep the actual labels.
            unsigned next=0,renamed[5]{};
            for (int u:p.special) {
                unsigned& id=renamed[chosen[u]];
                if (!id) id=++next;
                key=(key<<3)|id;
            }
        } else {
            for (int u:p.special) key=(key<<3)|chosen[u];
        }
        auto it=totals.find(key);
        if (it!=totals.end()) return it->second;
        mpz_class total;
        for (const auto& perm:p.actions) {
            mpz_class prod=1;
            for (int u:p.special) prod*=p.cost[u][perm[chosen[u]]];
            total+=prod;
        }
        if (totals.size()<16384) totals.emplace(key,total);
        return total;
    }
    Count finish(Count z,unsigned start,unsigned stop) {
        if (stop==start || z.zero()) return z;
        if (p.projection) {
            if (stop==p.special.size()) {
                if (p.actions.empty()) p.projection->emit(chosen);
                else for (const auto& action:p.actions) p.projection->emit(chosen,&action);
            }
            return 1;
        }
        if (p.actions.empty()) {
            for (unsigned i=start;i<stop;++i) z.weight(*items[i]);
        } else if (stop==p.special.size()) z.weight(coefficient());
        return z;
    }
};

// Once enough satisfying leaves have been seen, test whether recursive
// subproblems recur. A fixed solver call owns the table. After propagation
// the union of live columns is the active set and the compiled relations
// are immutable. Column order is retained, even for asymmetric relations.
template<int K> struct DomainMemo {
    using Key = std::array<Word,4*K>;
    static constexpr unsigned slot_bits = 15;
    struct Entry { Key key{}; Count count{}; };
    std::vector<Entry> table;
    unsigned leaves = 0;
    Word queries = 0, hits = 0;
    bool enabled = false;

    unsigned leaf() {
        if(leaves<64 && ++leaves==64) enabled=true;
        return 1;
    }
    template<class State, class Compute> Count evaluate(const State& d, Compute compute) {
        if(table.empty()) table.resize(1u<<slot_bits);
        const auto key=std::bit_cast<Key>(d);
        Word h=0;
        for(Word v:key) h=std::rotl(h^v,25)*0x9e3779b97f4a7c15ULL;
        auto& e=table[h>>(64-slot_bits)];
        if(++queries==16384 && hits<queries/100) enabled=false;
        // An empty slot has an all-zero key. Empty states return at leaf().
        if(e.key==key) { ++hits; return e.count; }
        Count value=compute();
        // Descendants may have reused this slot. Replace the entire entry.
        e={key,value};
        return value;
    }
};

template<int K, bool Diagonal>
struct Run {
    using State=std::array<Mask,K>;
    const Program& p;
    Record& tick;
    static void classify(const State& d, Mask& any, Mask& two, Mask& three) {
        if constexpr(K==3) {
            Mask x=d[0]|d[1],y=d[0]&d[1];
            any=x|d[2];two=y|(x&d[2]);three=y&d[2];
        } else if constexpr(K==4) {
            Mask t=d[0]|d[1],a=d[0]&d[1],s=d[2]|d[3],b=d[2]&d[3];
            any=t|s;two=a|b|(t&s);three=(a&s)|(b&t);
        } else {
            any=two=three=Mask{};
            for(auto col:d) {
                three=three|(two&col);two=two|(any&col);any=any|col;
            }
        }
    }
    static void apply(State& d,const Layer& l,int a) {
        if constexpr(Diagonal) d[a]=d[a]-l.row[a][a];
        else for(Word cols=l.targets[a];cols;) {
            int b=take(cols);d[b]=d[b]-l.row[a][b];
        }
    }
    static Mask fewest(const State& d,Mask active) {
        if constexpr(K<=3)return active;
        if constexpr(K==4) {
            Mask x=active-(d[0]&d[1]&d[2]&d[3]);
            return x?x:active;
        }
        std::array<Mask,K> levels{};
        for(int i=0;i<K;++i) {
            for(int j=i;j;--j)levels[j]=levels[j]|(levels[j-1]&d[i]);
            levels[0]=levels[0]|d[i];
        }
        for(int i=3;i<K;++i)if(auto x=active-levels[i])return x;
        return active;
    }
    int choose(const State& d,Mask active,Mask tight) const {
        const auto candidate=tight?tight:fewest(d,active);
        int score=-1,answer=-1;
        for(int w=0;w<4;++w)for(Word avail=candidate.data[w];avail;) {
            int u=64*w+take(avail);
            const Layer& l=p.layer[u];
            int value=(l.adjacent&active).size();
            if(tight && (l.adjacent&tight)) {
                int total=0,peak=0;
                for(int a=0;a<K;++a)if(d[a]&p.flag[u]) {
                    int hits=0;
                    if constexpr(Diagonal)hits=(l.row[a][a]&tight&d[a]).size();
                    else for(Word cols=l.targets[a];cols;) {
                        int b=take(cols);hits+=(l.row[a][b]&tight&d[b]).size();
                    }
                    total+=hits;peak=std::max(peak,hits);
                }
                value+=6*total-4*peak;
            }
            if(value>score){answer=u;score=value;}
        }
        return answer;
    }
    DomainMemo<K> memo{};
    WeightTrail trail{p};
    Count count(State d,Mask active,unsigned mark=0) {
        unsigned used=mark;
        if(!(tick.nodes++&1023))tick.check();
        Mask tight;
        for(;;) {
            if(!active)return trail.finish(memo.leaf(),mark,used);
            Mask any,two,three;
            classify(d,any,two,three);
            if(!(any==active))return 0;
            Mask forced=active-two;
            if(!forced){tight=active-three;break;}
            int v=forced.first();
            Mask f=p.flag[v];
            int a=0;
            while(!(d[a]&f))++a;
            if (p.priced[v]) trail.bind(v,a,used);
            d[a]=d[a]-f;active=active-f;
            apply(d,p.layer[v],a);
        }
        // The key describes only the surviving domains. Factors from
        // assigned variables always belong outside the shared result.
        auto compute=[&]{return branch(d,active,tight,used);};
        const bool cache=memo.enabled && trail.cacheable(used) && (!p.cost.empty() || active.size()<=64);
        Count z=cache?memo.evaluate(d,compute):compute();
        return trail.finish(std::move(z),mark,used);
    }
    Count branch(State d,Mask active,Mask tight,unsigned used) {
        int v=choose(d,active,tight);
        Mask f=p.flag[v];
        active=active-f;
        int idx[K],mult[K],num=0;
        for(int a=0;a<K;++a)if(d[a]&f) {
            d[a]=d[a]-f;
            int k=0;
            for(;k<num;++k) {
                int b=idx[k];
                if(d[a]==d[b] && !(p.exception[b][a] & (active|f)))break;
                // Even when a global transposition fails, equal projected
                // children represent identical remaining assignments.
                if constexpr(!Diagonal) {
                    bool eq=!p.projection && p.actions.empty() && (p.cost.empty() || p.cost[v][a]==p.cost[v][b]);
                    for(int j=0;j<K && eq;++j)
                        eq=(d[j]-p.layer[v].row[a][j])==(d[j]-p.layer[v].row[b][j]);
                    if(eq)break;
                }
            }
            if(k==num){idx[k]=a;mult[k]=0;++num;}
            ++mult[k];
        }
        Count total;
        for(int k=0;k<num;++k) {
            auto next=d;apply(next,p.layer[v],idx[k]);
            unsigned stop=used;
            if (p.priced[v]) trail.bind(v,idx[k],stop);
            Count part=count(next,active,stop);
            if (stop!=used) part=trail.finish(std::move(part),used,stop);
            if (trail.hidden(used) && !part.zero()) return 1;
            total.add(part,mult[k]);
        }
        return total;
    }
    Count start() {
        State d;
        std::copy_n(p.initial.begin(),K,d.begin());
        return count(d,p.active);
    }
};
} // namespace Structural::relations
#include "packed.hpp"
namespace Structural::relations {
template<int K>
inline mpz_class execute(const Program& p, Record& tick) {
#ifdef GANAK_RELATION_PACKED
    if constexpr(K<=5) {
        if(p.aligned && can_pack()) return Packed<K>{p,tick,{}}.start().integer();
    }
#endif
    if(p.aligned) return Run<K,true>{p,tick}.start().integer();
    return Run<K,false>{p,tick}.start().integer();
}
} // namespace Structural::relations
namespace Structural {
inline Result relation_count(int n, const std::array<uint64_t,256>& active,
    const relations::Tables& t, const relations::Neighbors& adj,
    Deadline end,std::string& detail,const relations::LabelWeights* weights=nullptr,
    relations::Projection* projection=nullptr) {
    using namespace relations;
    if(n<=0 || n>256 || int(t.size())!=n || int(adj.size())!=n)return {};
    try {
        if(std::chrono::steady_clock::now()>=end)return {};
        for(int u=0;u<n;++u) {
            if(!active[u])return mpz_class(0);
            if(std::popcount(active[u])>8)return {};
        }
        Record tick{end};
        Program p(n,active,t,adj,tick,weights,projection);
        // Equal numbers of extensions may have different weight sums.
        const auto factor=(weights || projection)?mpz_class(1):p.contract(tick);
        p.condition(tick);
        // Keep a small number of compile-time layouts.
        detail="relations width="+std::to_string(p.width)+(p.aligned?" aligned":" full");
#ifdef GANAK_RELATION_PACKED
        if(p.width<=5 && p.aligned && can_pack()) detail+=" packed";
#endif
        detail+=" contracted="+std::to_string(n-p.active.size());
        if (!p.actions.empty()) detail+=" images="+std::to_string(p.actions.size());
        if(!factor || !p.active)return factor;
        mpz_class z;
        if(p.width<=3) z=execute<3>(p,tick);
        else if(p.width==4)z=execute<4>(p,tick);
        else if(p.width==5)z=execute<5>(p,tick);
        else z=execute<8>(p,tick);
        tick.check();
        detail+=" nodes="+std::to_string(tick.nodes);
        return z*factor;
    }catch(const Miss&){return {};}
     catch(const std::bad_alloc&){return {};}
}
}
