// SPDX-License-Identifier: MIT
// Recover binary finite-domain constraints by certifying the mapping from
// assignments of a block of CNF variables to the values of one CSP variable.
#include "../api.hpp"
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

// All long clauses must be pairwise disjoint indicator blocks, modulo
// repetitions. Their signs specify the positive polarity of each indicator.
// A local binary implication proof under each positive indicator must either
// conflict or force every variable in its block, with just this indicator
// true. This covers complete pairwise AMO and sequential AMO, including
// auxiliary bits, without existentially dropping any extension multiplicity.
Graph indicators(int nv, const Clauses& clauses, Clock& clock, std::string& kind) {
    std::vector<std::vector<int>> blocks;
    std::vector<int> owner(nv+1,-1);
    std::vector<Word> label(nv+1);
    for (const auto& c:clauses) {
        clock.tick();
        if (c.size()<=2) continue;
        require(c.size()<=64);
        std::vector<int> key=c;
        std::sort(key.begin(),key.end());
        int u=owner[std::abs(key[0])];
        if (u>=0) { require(key==blocks[u]); continue; }
        u=int(blocks.size());
        require(u<limit);
        for (int j=0;j<int(key.size());++j) {
            int v=std::abs(key[j]);
            require(owner[v]<0);
            owner[v]=u; label[v]=bit(j);
        }
        blocks.push_back(std::move(key));
    }
    Graph g;
    g.init(int(blocks.size()));
    std::vector<std::vector<int>> implications(2*nv+2);
    std::vector<std::vector<int>> graph(nv+1), units(g.n);
    std::vector<bool> used(nv+1);
    for (const auto& c:clauses) if (c.size()<=2) {
        clock.tick();
        int a=std::abs(c.front()), b=std::abs(c.back());
        used[a]=used[b]=true;
        if (!label[a] || !label[b]) {
            graph[a].push_back(b); graph[b].push_back(a);
        }
    }
    bool auxiliary=false;
    for (int i=1;i<=nv;++i) if (owner[i]<0) {
        if (!used[i]) { ++g.free_vars; continue; }
        std::vector<int> connected{i};
        owner[i]=-2;
        int target=-1;
        for (size_t j=0;j<connected.size();++j) for (int v:graph[connected[j]]) {
            clock.tick();
            if (label[v]) {
                require(target<0 || owner[v]==target);
                target=owner[v];
            } else if (owner[v]==-1) {
                owner[v]=-2; connected.push_back(v);
            }
        }
        require(target>=0);
        for (int x:connected) owner[x]=target;
        auxiliary=true;
    }
    std::vector<int> width(g.n);
    for (int i=1;i<=nv;++i) if (owner[i]>=0) ++width[owner[i]];
    for (int u=0;u<g.n;++u) g.domain[u]=low(int(blocks[u].size()));
    auto falsity=[&](int lit) {
        int x=std::abs(lit);
        require(label[x]!=0);
        int u=owner[x];
        return blocks[u][std::countr_zero(label[x])]==lit ? g.domain[u]^label[x] : label[x];
    };
    for (const auto& c:clauses) if (c.size()<=2) {
        clock.tick();
        int a=c.front(), b=c.back();
        int u=owner[std::abs(a)], v=owner[std::abs(b)];
        if (u!=v) g.exclude(u,falsity(a),v,falsity(b));
        else if (c.size()==1) units[u].push_back(a);
        else {
            implications[slot(-a)].push_back(b);
            implications[slot(-b)].push_back(a);
        }
    }
    std::vector<int> value(nv+1), queue;
    for (int u=0;u<g.n;++u) for (int h:blocks[u]) {
        queue.clear();
        bool conflict=false;
        auto force=[&](int lit) {
            int& fixed=value[std::abs(lit)];
            if (!fixed) { fixed=lit; queue.push_back(lit); }
            else if (fixed!=lit) conflict=true;
        };
        force(h);
        for (int x:units[u]) force(x);
        for (size_t j=0;j<queue.size() && !conflict;++j) {
            const auto& next=implications[slot(queue[j])];
            clock.tick(unsigned(next.size()+1));
            for (int x:next) force(x);
        }
        if (conflict) g.domain[u]&=~label[std::abs(h)];
        else {
            require(int(queue.size())==width[u]);
            for (int x:blocks[u]) if (x!=h) require(value[std::abs(x)]==-x);
        }
        for (int x:queue) value[std::abs(x)]=0;
    }
    kind=auxiliary ? "indicator-aux" : "indicator";
    return g;
}

// A clause over at most two blocks is false on the Cartesian product
// of their local falsifying values. Unary restrictions only shrink domains,
// so a value eliminated by an earlier clause never needs a later edge.
void project(Graph& g, const Clauses& clauses, const std::vector<int>& at,
             const std::vector<Word>& positive, Clock& clock) {
    for (const auto& c:clauses) {
        clock.tick();
        int u=at[std::abs(c.front())],v=-1;
        Word a=g.domain[u], b=0;
        for (int x:c) {
            int i=std::abs(x), w=at[i];
            Word fail=x<0 ? positive[i] : ~positive[i];
            if (w==u) a&=fail;
            else {
                if (v<0) { v=w; b=g.domain[v]; }
                require(v==w); b&=fail;
            }
        }
        if (v<0) g.domain[u]&=~a;
        else g.exclude(u,a,v,b);
    }
}

// A support clause such as (-x_i OR y_2 OR y_4) can overlap the
// at-least-one clauses and use either polarity. Find disjoint exactly-one
// witnesses instead of assuming every long clause defines a domain. A
// witness needs its own clause AND every pairwise exclusion. Greedy choice
// can only cost recognition: every clause is then independently projected,
// and every used variable must belong to a certified domain.
Graph support(int nv, const Clauses& clauses, Clock& clock) {
    require(nv<=64*limit);
    std::array<std::vector<const std::vector<int>*>,65> candidates;
    std::vector<std::vector<int>> excludes(2*nv+2);
    std::vector<bool> active(nv+1);
    for (const auto& c:clauses) {
        clock.tick();
        if (c.size()==2) {
            excludes[slot(-c[0])].push_back(-c[1]);
            excludes[slot(-c[1])].push_back(-c[0]);
        } else if (c.size()>=3 && c.size()<=64) candidates[c.size()].push_back(&c);
        for (int x:c) active[std::abs(x)]=true;
    }
    for (auto& row:excludes) {
        clock.tick(unsigned(row.size()+1));
        std::sort(row.begin(),row.end());
    }
    Graph g;
    std::vector<int> at(nv+1,-1);
    std::vector<Word> positive(nv+1);
    unsigned checks=0;
    auto witness=[&](const std::vector<int>& c) {
        for (int x:c) if (at[std::abs(x)]>=0 || excludes[slot(x)].size()+1<c.size())
            return false;
        for (size_t i=0;i<c.size();++i) {
            const auto& row=excludes[slot(c[i])];
            for (size_t j=0;j<i;++j) {
                clock.tick();
                require(++checks<=2000000);
                if (std::abs(c[i])==std::abs(c[j]) ||
                    !std::binary_search(row.begin(),row.end(),c[j])) return false;
            }
        }
        return true;
    };
    int n=0;
    for (int k=64;k>=3;--k) for (const auto* c:candidates[k]) {
        clock.tick(k);
        if (!witness(*c)) continue;
        require(n<limit);
        g.domain[n]=low(k);
        for (int j=0;j<k;++j) {
            int x=(*c)[j], i=std::abs(x);
            at[i]=n;
            positive[i]=x>0 ? bit(j) : g.domain[n]^bit(j);
        }
        ++n;
    }
    for (int i=1;i<=nv;++i) if (at[i]<0) {
        require(!active[i]);
        ++g.free_vars;
    }
    g.init(n);
    project(g,clauses,at,positive,clock);
    return g;
}

// Bit-blasted tables are a second encoding. Bits occurring together in
// exactly the same long clauses suggest a word. Accept a partition only
// when EVERY clause projects onto one or two such words. Enumerating all
// bit patterns keeps unused codes unless the CNF itself excludes them.
Graph with_words(int nv, const Clauses& clauses, Clock& clock, Graph g,
                 std::vector<int>& at, std::vector<Word>& positive) {
    const int first=g.n;
    std::vector<std::vector<int>> incidence(nv+1);
    std::vector<bool> active(nv+1);
    // When a clause already touches an indicator domain, every remaining
    // bit in that clause must belong to a single word. Merge these bits
    // even if they occur separately in other clauses. Keep the minimum
    // index at the root so its word is assigned before its other bits.
    std::vector<int> parent(first ? nv+1 : 0);
    std::iota(parent.begin(),parent.end(),0);
    auto root=[&](int i) {
        while (parent[i]!=i) { parent[i]=parent[parent[i]]; i=parent[i]; }
        return i;
    };
    int id=0;
    for (const auto& c:clauses) {
        clock.tick();
        if (!first) require(c.size()<=12);
        bool anchored=first && c.size()>2 && std::any_of(c.begin(),c.end(),
            [&](int x){return at[std::abs(x)]>=0;});
        int leader=0;
        for (int x:c) if (at[std::abs(x)]<0) {
            int i=std::abs(x);
            active[i]=true;
            if (c.size()>2) incidence[i].push_back(id);
            if (anchored) {
                int j=root(i);
                if (!leader) leader=j;
                else {
                    if (j<leader) std::swap(j,leader);
                    parent[j]=leader;
                }
            }
        }
        ++id;
    }
    std::map<std::vector<int>,int> groups;
    std::vector<int> widths(limit);
    int n=first, grouped=0;
    for (int i=1;i<=nv;++i) if (at[i]<0) {
        clock.tick(unsigned(incidence[i].size()+1));
        if (!active[i]) { ++g.free_vars; continue; }
        if (first && parent[i]!=i) at[i]=at[root(i)];
        else if (incidence[i].empty()) at[i]=n++;
        else {
            auto [it,created]=groups.try_emplace(std::move(incidence[i]),n);
            if (created) ++n;
            at[i]=it->second;
        }
        require(n<=limit);
        int j=widths[at[i]]++;
        require(j<6);
        grouped+=(j>0);
        for (int k=0;k<64;++k) if (k&(1<<j)) positive[i]|=bit(k);
    }
    require(first || grouped>0);
    g.init(n);
    for (int u=first;u<n;++u) g.domain[u]=low(1<<widths[u]);
    project(g,clauses,at,positive,clock);
    // A small number of indicators can coexist with a hard, mostly
    // Boolean residual. Limit speculation on these weaker matches.
    if (first && n>first)
        clock.end=std::min(clock.end,std::chrono::steady_clock::now()+std::chrono::milliseconds(250));
    return g;
}

Graph bitwords(int nv, const Clauses& clauses, Clock& clock) {
    require(nv<=6*limit);
    std::vector<int> at(nv+1,-1);
    std::vector<Word> positive(nv+1);
    return with_words(nv,clauses,clock,Graph{},at,positive);
}

// A long clause proves that some literal holds. Use the full binary
// implication graph to prove each possible choice rules out all others.
// The proof can cross block boundaries: it only needs to be necessary for
// every model. We project every original clause again to ensure sufficiency.
Graph implied(int nv, const Clauses& clauses, Clock& clock) {
    std::array<std::vector<const std::vector<int>*>,65> candidates;
    std::vector<std::vector<int>> next(2*nv+2);
    for (const auto& c:clauses) {
        clock.tick();
        if (c.size()==2) {
            next[slot(-c[0])].push_back(c[1]);
            next[slot(-c[1])].push_back(c[0]);
        } else if (c.size()>=3 && c.size()<=64) candidates[c.size()].push_back(&c);
    }
    Graph g;
    std::vector<int> at(nv+1,-1), inferred(nv+1,-1), seen(nv+1), queue, touched;
    std::vector<Word> positive(nv+1), fixed(nv+1), truth(nv+1);
    unsigned work=0;
    for (int k=64;k>=3;--k) for (const auto* c:candidates[k]) {
        clock.tick(k);
        if (std::any_of(c->begin(),c->end(),[&](int x){
            return at[std::abs(x)]>=0 || next[slot(x)].empty();
        })) continue;
        Word live=low(k);
        bool valid=true;
        touched.clear();
        for (int j=0;j<k && valid;++j) {
            queue.clear();
            bool conflict=false;
            auto force=[&](int x) {
                int& s=seen[std::abs(x)];
                if (!s) { s=x; queue.push_back(x); }
                else if (s!=x) conflict=true;
            };
            force((*c)[j]);
            for (size_t t=0;t<queue.size() && !conflict;++t) {
                const auto& row=next[slot(queue[t])];
                unsigned step=unsigned(row.size()+1);
                require((work+=step)<=4000000);
                clock.tick(step);
                for (int x:row) force(x);
            }
            if (conflict) live&=~bit(j);
            else for (int i=0;i<k;++i) if (i!=j) {
                int x=(*c)[i];
                if (seen[std::abs(x)]!=-x) { valid=false; break; }
            }
            for (int x:queue) {
                int v=std::abs(x);
                seen[v]=0;
                if (!fixed[v]) touched.push_back(v);
                fixed[v]|=bit(j);
                if (x>0) truth[v]|=bit(j);
            }
        }
        if (valid) {
            require(g.n<limit);
            g.domain[g.n]=live;
            // Reserve the indicators. A variable determined by another
            // group may still be needed later as a separate indicator.
            for (int x:*c) {
                int v=std::abs(x);
                require(at[v]<0);
                at[v]=g.n;
                positive[v]=truth[v]&live;
            }
            for (int v:touched) if (at[v]<0 && inferred[v]<0 && (fixed[v]&live)==live) {
                inferred[v]=g.n;
                positive[v]=truth[v]&live;
            }
            ++g.n;
        }
        for (int v:touched) fixed[v]=truth[v]=0;
    }
    require(g.n>0);
    for (int i=1;i<=nv;++i) if (at[i]<0) at[i]=inferred[i];
    // Partially constrained auxiliaries are still counted variables. A
    // complete binary word (possibly a singleton) keeps every extension.
    return with_words(nv,clauses,clock,std::move(g),at,positive);
}

// Contiguous table rows for small, densely connected CSPs. Restrict
// propagation to assignments and small domains, the cases where it can
// discard values most cheaply. Full propagation is just a pruning choice.
struct Small {
    const Graph& g;
    Clock& clock;
    uint64_t nodes=0;
    using D=std::array<Word,64>;
    D adj{};
    std::vector<std::vector<D>> forb;
    explicit Small(const Graph& graph, Clock& c):g(graph),clock(c),forb(g.n) {
        for(int i=0;i<g.n;++i) {
            forb[i].resize(64);
            for (int j:g.adj[i]) {
                adj[i]|=bit(j);
                for (int a=0;a<64;++a) forb[i][a][j]=g.row[i][j][a];
            }
        }
    }

    bool propagate(D& d, Word& active, Word pending) {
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
    struct Large {};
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
            std::copy_n(d.begin(),g.n,sub.begin());
            sub[best]=bit(a);
            Word val=solve(sub,active,bit(best));
            if ((sum+=val)<val) throw Large{};
        }
        return product(sum,factor);
    }
    Word run() {
        D d;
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
        if (!long_clause) return {};
        Graph g;
        try { g=indicators(int(nv),clauses,clock,detail); }
        catch (Miss&) {
            try {
                g=bitwords(int(nv),clauses,clock);
                detail="bit-words";
            } catch (Miss&) {
                try {
                    g=support(int(nv),clauses,clock);
                    detail="indicator-support";
                } catch (Miss&) {
                    g=implied(int(nv),clauses,clock);
                    detail="implied-domains";
                }
            }
        }
        detail+=" domains="+std::to_string(g.n);
        size_t edges=0;
        for (const auto& neighbors:g.adj) edges+=neighbors.size();
        if (g.n<=64 && edges>=size_t(g.n*4)) {
            Small fast(g,clock);
            try {
                Word raw=fast.run();
                mpz_class answer;
                mpz_import(answer.get_mpz_t(),1,1,sizeof(raw),0,0,&raw);
                answer<<=g.free_vars;
                clock.check();
                detail+=" dense nodes="+std::to_string(fast.nodes);
                return answer;
            } catch (const Small::Large&) {}
        }
        Set all;
        for (int i=0;i<g.n;++i) all.set(i);
        Search s{g,clock};
        mpz_class answer=s.solve(g.domain,all,-1);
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
