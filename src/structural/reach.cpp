// SPDX-License-Identifier: MIT
// A recursive monotone Boolean network with a progress certificate. The
// certificate is proved by logical equivalence on each vertex and each arc.
// A structural guess alone (including any guessed bit order) is never enough.
#include "reach.hpp"
#include "circuit/cut_bdd.hpp"
#include <arjun/arjun.h>
#include <unordered_set>
#include <type_traits>

namespace Structural::reach {
namespace {
using circuit::Budget;
using circuit::need;
using circuit::V;
using circuit::cut::Diagram;
struct Gate {
    int out=0; // signed output = conjunction of in, 0 for primary input
    V in;
};
struct Vertex {
    int reach,base;
    V bits,neighbours;
    std::vector<const V*> local;
};
struct Arc { int from,to,control; }; // vertex zero denotes true, control zero is unconditional

struct Network {
    int n;
    Budget& time;
    std::vector<Gate> gates;
    std::vector<const V*> residual;
    std::vector<Vertex> nodes{{0,0,{},{},{}}};
    V forced;
    V vertex,bit_owner,bit_pos,pin,owner,arm,order;
    std::vector<Arc> edges;
    DisjointSets components;
    int target=0;
    bool positive=false;
    explicit Network(int count,Budget& t)
        : n(count),time(t),gates(n+1),vertex(n+1),bit_owner(n+1),bit_pos(n+1),
          pin(n+1),owner(n+1),arm(n+1),components(n+1) {}

    static uint64_t key(int a,int b) {
        return (uint64_t(uint32_t(a))<<32) | uint32_t(b);
    }
    static uint64_t pair(int a,int b) {
        return key(std::min(a,b),std::max(a,b));
    }
    void parse(const Clauses& clauses) {
        // Extract only full biconditionals. All other clauses must remain
        // in the proof, including redundant-looking extra constraints.
        std::unordered_set<uint64_t> binary,used;
        for(auto& c:clauses) if(c.size()==2) binary.insert(pair(c[0],c[1]));
        auto has=[&](int a,int b){return binary.count(pair(a,b));};
        std::map<std::pair<int,int>,V> groups;
        for(auto& c:clauses) if(c.size()>2) {
            time.add(c.size()*c.size());
            int out=0;
            for(int x:c) if(std::all_of(c.begin(),c.end(),[&](int y){return x==y||has(-x,-y);})){
                need(!out);out=x;
            }
            if(out) {
                auto& g=gates[abs(out)];
                need(!g.out);
                g.out=out;
                for(int y:c) if(y!=out) {
                    used.insert(pair(-out,-y));
                    g.in.push_back(-y);
                }
            } else {
                residual.push_back(&c);
                // Bit -> reached, and reached & base -> not bit.
                if(c.size()==3) for(int x:c) for(int y:c) if(x!=y && has(x,-y))
                    groups[{-y,x+y-c[0]-c[1]-c[2]}].push_back(-x);
            }
        }
        std::map<int,size_t> width;
        for(auto& [p,b]:groups) {
            std::sort(b.begin(),b.end());
            b.erase(std::unique(b.begin(),b.end()),b.end());
            width[p.first]=std::max(width[p.first],b.size());
        }
        for(const auto& [p,b]:groups) {
            if(b.size()!=width[p.first])continue;
            need(b.size()<=16);
            const auto [r,q]=p;
            need(!vertex[abs(r)]);
            vertex[abs(r)]=int(nodes.size());
            for(int x:b) {
                need(!bit_owner[abs(x)]);bit_owner[abs(x)]=int(nodes.size());
            }
            nodes.push_back({r,q,b,{},{}});
        }
        need(nodes.size()>=3 && nodes.size()<=2049);

        // Orient copy wires away from any gate output. Keep intermediate
        // vertices separate, even when a fixed edge makes two reach bits equal.
        Clauses copies(n+1);
        for(auto& c:clauses) if(c.size()==2) {
            int x=c[0],y=c[1];
            if(has(-x,-y)) {
                if (abs(x) > abs(y)) std::swap(x,y);
                if(x>0) {
                    copies[x].push_back(-y);
                    copies[abs(y)].push_back(y>0?-x:x);
                }
            } else if(!used.count(pair(x,y)))residual.push_back(&c);
        }
        V root(n+1),queue;
        auto fill=[&](int v) {
            if(root[v])return;
            root[v]=v;
            queue.clear();queue.push_back(v);
            for(size_t j=0;j<queue.size();++j) {
                int a=queue[j];
                for(int y:copies[a]) {
                    int z=abs(y),literal=y>0?root[a]:-root[a];
                    if(root[z]) {need(root[z]==literal);continue;}
                    need(!gates[z].out);
                    root[z]=literal;
                    gates[z]={z,{y>0?a:-a}};
                    queue.push_back(z);
                }
            }
        };
        for(int v=1;v<=n;++v)if(gates[v].out)fill(v);
        // Preserve the proposed rank bits as cone inputs. Choosing an
        // arbitrary copy by variable number loses signed permutations.
        for(int v=1;v<=n;++v)if(bit_owner[v])fill(v);
        for(int v=1;v<=n;++v)fill(v);
        for(int v=1;v<=n;++v) {
            if(vertex[v]) need(gates[v].out);
            if(bit_owner[v])need(!gates[v].out && !vertex[v]);
        }
        for(auto& c:clauses)if(c.size()==1) {
            int x=c.front(),v=abs(x);
            if(vertex[v]) {
                need(!target || (target==vertex[v] && positive==(nodes[target].reach==x)));
                target=vertex[v];positive=(x==nodes[target].reach);
            } else {
                need(!gates[v].out && !bit_owner[v] && (!pin[v] || pin[v]==x));
                pin[v]=x;
            }
        }
        need(target);
    }

    // Orient the feedback equations at the proposed reach variables.
    // Outside those cuts every internal wire must have a unique value.
    void check_dag() {
        V state(n+1),height(n+1);
        std::vector<V> support(n+1);
        V score(n+1);
        auto visit=[&](auto& self,int v,int depth)->void {
            if(state[v]==2)return;
            need(state[v]==0 && depth<256);state[v]=1;
            if(bit_owner[v])support[v].push_back(v);
            if(!vertex[v]) for(int x:gates[v].in) {
                self(self,abs(x),depth+1);
                // A node visited earlier can hide a deep path from DFS.
                // Bound the actual DAG depth before recursive evaluation.
                height[v]=std::max(height[v],1+height[abs(x)]);
                need(height[v]<256);
                auto& src=support[abs(x)];
                time.add(1+src.size());
                support[v].insert(support[v].end(),src.begin(),src.end());
            }
            auto& s=support[v];
            std::sort(s.begin(),s.end());
            s.erase(std::unique(s.begin(),s.end()),s.end());
            for(int i:s)++score[i];
            order.push_back(v);
            state[v]=2;
        };
        for(int v=1;v<=n;++v)visit(visit,v,0);
        // Influence suggests significance. Equivalence checks below prove it.
        for(auto& row:nodes) {
            std::sort(row.bits.begin(),row.bits.end(),[&](int a,int b){return score[abs(a)]>score[abs(b)];});
            for(int j=0;j<int(row.bits.size());++j)bit_pos[abs(row.bits[j])]=j;
        }
    }

    int follow(int x, V* path=nullptr) const {
        for(int depth=0;;++depth) {
            need(depth<256);
            auto& g=gates[abs(x)];
            if(vertex[abs(x)] || g.in.size()!=1) return x;
            if(path) path->push_back(x);
            x=(x==g.out?g.in[0]:-g.in[0]);
        }
    }
    V disjunction(int x) const {
        auto& g=gates[abs(x)];
        need(g.out && (g.out==-x || g.in.size()==1));
        V args;
        args.reserve(g.in.size());
        for(int a:g.in)args.push_back(g.out==-x?-a:a);
        return args;
    }
    int input(int x) const {
        need(!gates[abs(x)].out && !bit_owner[abs(x)] && !pin[abs(x)]);
        return x;
    }
    void graph() {
        std::set<std::tuple<int,int,int>> directed;
        std::set<int> labels;
        for(int i=1;i<int(nodes.size());++i) {
            auto& row=nodes[i];
            int r=row.reach,q=row.base;
            V external;
            for(int arg:disjunction(r)) {
                V path;
                int x=follow(arg,&path),y=x,label=0;
                if(!gates[abs(x)].out) {external.push_back(input(x));continue;}
                if(!vertex[abs(x)]) {
                    auto& g=gates[abs(x)];
                    need(g.out==x && g.in.size()==2);
                    y=follow(g.in[0]);label=follow(g.in[1]);
                    if(!vertex[abs(y)]) std::swap(y,label);
                    input(label);
                    path.push_back(x);
                }
                int j=vertex[abs(y)];
                need(j && nodes[j].reach==y && i!=j);
                need(row.bits.size()==nodes[j].bits.size());
                need(directed.emplace(i,j,label).second);
                components.join(i,j);
                row.neighbours.push_back(j);
                // Each marked wire equals the positive edge activation
                // (or its complement). The proof treats it as independent.
                need(!path.empty());
                for(int z:path) {
                    need(!arm[abs(z)] && !owner[abs(z)]);
                    owner[abs(z)]=i;
                    arm[abs(z)]=int(row.neighbours.size())*(z>0?1:-1);
                }
            }
            V seed;
            if(external.empty())need(pin[abs(q)]==-q);
            else {
                if(external.size()==1)seed.push_back(input(follow(q)));
                else for(int x:disjunction(q))seed.push_back(input(follow(x)));
                std::sort(seed.begin(),seed.end());
                std::sort(external.begin(),external.end());
                need(seed==external);
            }
            for(int x:seed) {
                need(labels.insert(abs(x)).second);
                edges.push_back({0,i,x});
            }
            need(!vertex[abs(q)] && !bit_owner[abs(q)] && !arm[abs(q)]);
            need(!owner[abs(q)]);owner[abs(q)]=i;
            owner[abs(r)]=i;
        }
        for(auto [i,j,x]:directed) {
            need(directed.count({j,i,x}));
            if(i<j) {
                if(x)need(labels.insert(abs(x)).second);
                edges.push_back({i,j,x});
            }
        }
        // Identify the receiving vertex of each remaining constraint.
        for(int v:order) if(!owner[v])for(int x:gates[v].in) {
            int j=owner[abs(x)];
            if(j) { need(!owner[v] || owner[v]==j);owner[v]=j; }
        }
        for(auto c:residual) {
            int i=0;
            for(int x:*c)if(int j=owner[abs(x)]){need(!i || i==j);i=j;}
            if(!i) {
                // A local rank bound can consist solely of bits and
                // auxiliary gates. Trace one such bit to propose an owner.
                int v=abs(c->front());
                while(!gates[v].in.empty())v=abs(gates[v].in.front());
                i=bit_owner[v];
            }
            need(i);nodes[i].local.push_back(c);
        }
    }
};


// Two BDDs prove each local equation. One handles a pair of adjacent
// ranks, interleaving their bits. Another handles arbitrarily many
// neighbours via independent logical ports for the proved comparisons.
// Abstracting the ports independently is sound because the identity
// must hold for every assignment, even combinations not attainable.
struct Proof {
    Network& net;
    struct Value { int pair=-1,row=-1,arc=0,other=0; };
    std::vector<Value> memo;
    V stamp;
    explicit Proof(Network& n):net(n),memo(n.n+1),stamp(n.n+1) {}

    void verify(int i) {
        auto& row=net.nodes[i];
        int bits=int(row.bits.size()),degree=int(row.neighbours.size());
        int count=net.components.size(i);
        need(count<=(1<<bits));
        Diagram d(net.time,1+bits*2),a(net.time,2+bits+degree*2);
        auto level=[&](int arc){return 2+bits+2*(arc-1);};
        auto less=[&](int arc){return a.variable(level(arc));};
        auto next=[&](int arc){return bits==1?less(arc):a.variable(level(arc)+1);};
        // x and y are the receiving and sending ranks, read MSB first.
        int guard=d.variable(0),gt=0,succ=0,same=guard;
        int zero=1,small=0;
        for(int p=0;p<bits;++p) {
            int x=d.variable(1+2*p),y=d.variable(2+2*p);
            int rise=d.land(x,y^1),fall=d.land(x^1,y);
            int eq=d.combine(x,y,true)^1;
            succ=d.land(d.land(same,rise)^1,d.land(succ,fall)^1)^1;
            same=d.land(same,eq);
        }
        // Highest differing bit wins. Build the comparison from low up.
        gt=0;
        for(int p=bits;p-->0;) {
            int x=d.variable(1+2*p),y=d.variable(2+2*p);
            int eq=d.combine(x,y,true)^1;
            gt=d.land(d.land(x,y^1)^1,d.land(eq,gt)^1)^1;
            int local=a.variable(2+p);
            zero=a.land(zero,local^1);
            small=((count>> (bits-p-1))&1) ? (a.land(local,small^1)^1) : a.land(local^1,small);
        }
        if(count==(1<<bits))small=1;
        gt=d.land(gt,guard);
        int r=a.variable(0),q=a.variable(1);
        V candidates;
        auto evaluate=[&](auto& self,int v)->Value {
            if(stamp[v]==i)return memo[v];
            Value f;
            if(v==abs(row.reach))f.row=r^(row.reach<0);
            else if(v==abs(row.base))f.row=q^(row.base<0);
            else if(int j=net.bit_owner[v]) {
                int p=net.bit_pos[v];
                int sign=net.nodes[j].bits[p]<0;
                if(j==i) {
                    f.pair=d.variable(1+2*p)^sign;
                    f.row=a.variable(2+p)^sign;
                } else {
                    need(int(net.nodes[j].bits.size())==bits);
                    f.pair=d.variable(2+2*p)^sign;f.other=j;
                }
            } else if(int link=net.arm[v]) {
                need(net.owner[v]==i);
                f.pair=guard^(link<0);
                f.arc=abs(link);
                f.other=row.neighbours[f.arc-1];
            } else {
                const auto& g=net.gates[v];
                need(g.out && !net.vertex[v]);
                f.pair=f.row=1;
                for(int lit:g.in) {
                    Value arg=self(self,abs(lit));
                    if(arg.row<0)f.row=-1;
                    if(f.row>=0) f.row=a.land(f.row,arg.row^(lit<0));
                    if(arg.pair<0 || (arg.arc && f.arc && arg.arc!=f.arc) ||
                       (arg.other && f.other && arg.other!=f.other)) f.pair=-1;
                    if(f.pair>=0) {
                        if(arg.arc)f.arc=arg.arc;
                        if(arg.other)f.other=arg.other;
                        f.pair=d.land(f.pair,arg.pair^(lit<0));
                    }
                }
                if(g.out<0) {
                    if(f.row>=0)f.row^=1;
                    if(f.pair>=0)f.pair^=1;
                }
                if(f.pair>=0 && f.arc) {
                    if(f.pair==gt || f.pair==(gt^1))f.row=less(f.arc)^(f.pair!=gt);
                    if(f.pair==succ || f.pair==(succ^1))f.row=next(f.arc)^(f.pair!=succ);
                }
            }
            if(!net.forced.empty() && f.row>=0 && net.owner[v]==i && net.gates[v].out)
                candidates.push_back(v);
            stamp[v]=i;return memo[v]=f;
        };
        int actual=1;
        for(auto c:row.local) {
            int unsat=1;
            for(int lit:*c) {
                int y=evaluate(evaluate,abs(lit)).row;
                need(y>=0);
                unsat=a.land(unsat,y^(lit>0));
            }
            actual=a.land(actual,unsat^1);
        }

        // Every reached non-seed has an active lower predecessor.
        // Every active lower predecessor is exactly one step away.
        // Unreached vertices and seeds must have rank zero.
        int any=0,expected=1;
        for(int j=degree;j>=1;--j) {
            int low=less(j);
            any=a.land(any^1,low^1)^1;
            expected=a.land(expected,a.land(low,next(j)^1)^1);
        }
        int inner=a.land(r,q^1);
        expected=a.land(expected,a.land(inner,any^1)^1);
        expected=a.land(expected,a.land(inner^1,zero^1)^1);
        // Additional range constraints are admissible if they cannot
        // remove any shortest distance within this connected component.
        need(a.land(actual,expected^1)==0 && a.land(a.land(expected,small),actual^1)==0);

        // A guarded successor is lower. A lower neighbour implies a
        // positive local rank, hence reached and not a seed. Use these
        // necessary conditions only after the universal proof above.
        // This collapses priced gates that otherwise span several arcs.
        if(!candidates.empty()) {
            int premise=a.land(actual,a.land(any,inner^1)^1);
            for(int j=degree;j>=1;--j)premise=a.land(premise,a.land(next(j),less(j)^1)^1);
            for(int v:candidates) {
                int diff=a.combine(memo[v].row,inner,true);
                if(!a.land(premise,diff))net.forced[v]=i;
                else if(!a.land(premise,diff^1))net.forced[v]=-i;
            }
        }
    }
};


// A factor records the distribution of connectivity partitions induced
// by its private edges on a (small) set of live vertices. The names of
// representatives are the least indices in their classes. Joins take
// the transitive closure, projection merely drops forgotten vertices.
struct Factor {
    V scope;
    std::unordered_map<uint64_t,mpz_class> count;
    V mapping(const V& to) const {
        V map;
        for(int v:scope)
            map.push_back(int(std::lower_bound(to.begin(),to.end(),v)-to.begin()));
        return map;
    }
    struct Partition {
        std::array<int,16> parent;
        Partition(){std::iota(parent.begin(),parent.end(),0);}
        int find(int a) const {
            while(parent[a]!=a)a=parent[a];
            return a;
        }
        void join(const V& map,uint64_t key) {
            for(int i:map) {
                int a=find(i),b=find(map[key&15]);
                parent[std::max(a,b)]=std::min(a,b);
                key>>=4;
            }
        }
        uint64_t pack(int size,int skip) const {
            std::array<int,16> label;
            label.fill(-1);
            uint64_t key=0;
            for(int i=0,j=0;i<size;++i)if(i!=skip) {
                int& rep=label[find(i)];
                if(rep==-1)rep=j;
                key|=uint64_t(rep)<<(4*j++);
            }
            return key;
        }
    };
    void multiply(const Factor& other,Budget& time,int forget=-1) {
        V full;
        std::set_union(scope.begin(),scope.end(),other.scope.begin(),other.scope.end(),std::back_inserter(full));
        need(full.size()<=16);
        auto p=mapping(full),q=other.mapping(full);
        auto it=std::find(full.begin(),full.end(),forget);
        int skip=int(it-full.begin());
        std::unordered_map<uint64_t,mpz_class> next;
        for(const auto& [x,m]:count) {
            Partition left;
            left.join(p,x);
            time.add(1+other.count.size());
            for(const auto& [y,w]:other.count) {
                Partition out=left;
                out.join(q,y);
                next[out.pack(int(full.size()),skip)]+=m*w;
                need(next.size()<=100000);
            }
        }
        if(it!=full.end())full.erase(it);
        scope=std::move(full);
        count=std::move(next);
    }
};
using Weights=std::array<mpz_class,2>;
inline mpz_class count(Network& net,const std::vector<Weights>& weights) {
    auto n=net.nodes.size();
    DisjointSets fixed(unsigned(n)+1);
    for(auto e:net.edges)if(!e.control)fixed.join(e.from,e.to);
    int s=fixed.root(0),t=fixed.root(net.target);
    std::vector<Factor> tables;
    std::set<int> active;
    V incident(net.n+1);
    for(auto e:net.edges) if(e.control) {
        int u=fixed.root(e.from),v=fixed.root(e.to);
        if(u==v)continue;
        int x=abs(e.control);
        incident[x]=1;
        active.insert(u);active.insert(v);
        if(u>v)std::swap(u,v);
        tables.push_back({{u,v},{{0,weights[x][e.control>0]},{16,weights[x][e.control<0]}}});
    }
    mpz_class scalar=1;
    for(int v=1;v<=net.n;++v)if(!incident[v] && !net.gates[v].out && !net.bit_owner[v] && !net.pin[v])
        scalar*=weights[v][0]+weights[v][1];

    active.erase(s);active.erase(t);
    while(!active.empty()) {
        // Min-degree order on the current interaction graph. The query
        // endpoints are retained to decide the final connectivity event.
        std::vector<std::set<int>> adj(n);
        for(auto& f:tables) {
            net.time.add(1+f.scope.size()*f.scope.size());
            for(int v:f.scope)adj[v].insert(f.scope.begin(),f.scope.end());
        }
        int v=*std::min_element(active.begin(),active.end(),[&](int a,int b){return adj[a].size()<adj[b].size();});
        active.erase(v);
        Factor product{{},{{0,1}}};
        auto start=std::partition(tables.begin(),tables.end(),[&](const Factor& f) {
            return !std::binary_search(f.scope.begin(),f.scope.end(),v);
        });
        // A previous elimination may already have turned the final
        // incident factor of a disconnected vertex into a scalar.
        if(start==tables.end())continue;
        for(auto it=start;it!=tables.end();++it)product.multiply(*it,net.time,(it+1==tables.end()?v:-1));
        tables.erase(start,tables.end());
        if(product.scope.size()<=1)scalar*=product.count.at(0);
        else tables.push_back(std::move(product));
    }
    Factor product{{},{{0,1}}};
    for(auto& f:tables)product.multiply(f,net.time);
    mpz_class result=0;
    for(auto& [key,m]:product.count) {
        bool connected=s==t || (product.scope.size()==2 && !key);
        if(connected==net.positive)result+=m;
    }
    return result*scalar;
}


#include "reach_distance.hpp"

// A sampled alias of a switch determines the switch, including under
// complementation. Other wires may be sampled only when all independent
// inputs are visible, so their unique extensions introduce no multiplicity.
mpq_class evaluate(Network& net, const ArjunNS::SimplifiedCNF& cnf, std::string& detail) {
    std::vector<bool> show(net.n+1),visible(net.n+1);
    bool internal=false;
    for(auto raw:cnf.get_sampl_vars()) {
        need(raw<unsigned(net.n));
        int v=int(raw)+1;
        show[v]=true;
        int x=abs(net.follow(v));
        if(net.gates[x].out || net.bit_owner[x])internal=true;
        else visible[x]=true;
    }

    bool distance=false;
    for(auto& [raw,pair]:cnf.get_weights()) {
        need(raw<unsigned(net.n));
        int x=std::abs(net.follow(int(raw)+1));
        if((net.gates[x].out && net.vertex[x]!=net.target) || net.bit_owner[x]) {
            auto* neg=dynamic_cast<const ArjunNS::FMpq*>(pair.neg.get());
            auto* pos=dynamic_cast<const ArjunNS::FMpq*>(pair.pos.get());
            need(neg && pos);
            if(neg->val!=pos->val)distance=true;
        }
    }
    bool complete=true;
    for(int v=1;v<=net.n;++v)if(!visible[v] && !net.gates[v].out && !net.bit_owner[v] && !net.pin[v])
        complete=false;
    const bool project=internal && !complete;
    if(distance || project) {
        need(net.nodes.size()<=620 && !net.forced.empty());
        distance_dp::Costs costs(net.n);
        size_t volume=0;
        for(auto& [raw,pair]:cnf.get_weights()) {
            auto* neg=dynamic_cast<const ArjunNS::FMpq*>(pair.neg.get());
            auto* pos=dynamic_cast<const ArjunNS::FMpq*>(pair.pos.get());
            need(neg && pos);
            const auto& a=neg->val;
            const auto& b=pos->val;
            if(a==1 && b==1)continue;
            need(show[raw+1]);
            volume+=mpz_sizeinbase(a.get_num_mpz_t(),2)+mpz_sizeinbase(a.get_den_mpz_t(),2)
                   +mpz_sizeinbase(b.get_num_mpz_t(),2)+mpz_sizeinbase(b.get_den_mpz_t(),2);
            need(volume<=1800000);
            net.time.add(64);
            costs.price(int(raw)+1,a,b);
        }
        distance_dp::RankPricing engine(net,costs);
        if(project)engine.observations=&show;
        auto answer=project?engine.run<distance_dp::BagTable>():engine.run<distance_dp::RankTable>();
        if(project)detail+=" projected";
        detail+=" distance width "+std::to_string(engine.width);
        return answer;
    }

    std::vector<Weights> weights(net.n+1,{1,1});
    mpq_class scale=1;
    size_t bits=0;
    for(auto& [raw,pair]:cnf.get_weights()) {
        need(raw<unsigned(net.n));
        const auto* neg=dynamic_cast<const ArjunNS::FMpq*>(pair.neg.get());
        const auto* pos=dynamic_cast<const ArjunNS::FMpq*>(pair.pos.get());
        need(neg && pos);
        if(neg->val==1 && pos->val==1)continue;
        int v=int(raw)+1;
        need(show[v]);
        int lit=net.follow(v),x=abs(lit);
        const auto& a=lit>0?neg->val:pos->val;
        const auto& b=lit>0?pos->val:neg->val;
        bits+=mpz_sizeinbase(a.get_num_mpz_t(),2)+mpz_sizeinbase(a.get_den_mpz_t(),2)
             +mpz_sizeinbase(b.get_num_mpz_t(),2)+mpz_sizeinbase(b.get_den_mpz_t(),2);
        need(bits<=131072);
        if(a==b)scale*=a;
        else if(net.pin[x])scale*=net.pin[x]>0?b:a;
        else if(net.vertex[x]==net.target) {
            bool value=(net.nodes[net.target].reach>0)==net.positive;
            scale*=value?b:a;
        } else {
            net.input(x);
            weights[x][0]*=a.get_num()*b.get_den();
            weights[x][1]*=b.get_num()*a.get_den();
            scale/=a.get_den()*b.get_den();
        }
    }

    // With only edge labels observed, existential completion is monotone.
    // Enable every hidden edge for a positive query and disable all for
    // a negative one. Unused hidden inputs similarly contribute one.
    for(int v=1;v<=net.n;++v)if(!visible[v] && !net.gates[v].out && !net.bit_owner[v] && !net.pin[v]) {
        need(!internal);
        weights[v]={1,0};
    }
    for(auto [u,v,x]:net.edges)if(x && !visible[abs(x)] && ((x>0)==net.positive))
        weights[abs(x)]={0,1};
    return scale*count(net,weights);
}
} // namespace

std::optional<mpq_class> solve(const ArjunNS::SimplifiedCNF& cnf, Deadline end, std::string& detail) try {
    unsigned n=cnf.nVars();
    const auto& source=cnf.get_clauses();
    if(n<32 || n>350000 || source.size()<2*n || source.size()>1500000 ||
       cnf.get_num_quant_blocks() || !cnf.get_red_clauses().empty())return {};
    Budget time{end};
    time.check();
    // Inexpensive prefilter. Do not copy unrelated full inputs into a
    // second representation. The shape does not establish correctness.
    size_t binaries=0,triples=0,units=0,volume=0;
    for(auto& c:source) {
        if(c.empty() || c.size()>1024 || (volume+=c.size())>4000000)return {};
        binaries+=c.size()==2;
        triples+=c.size()==3;
        units+=c.size()==1;
        time.add();
    }
    if(!units || binaries*2<source.size() || triples<2)return {};
    Clauses clauses;
    clauses.reserve(source.size());
    std::vector<size_t> seen(n);
    for(auto& c:source) {
        time.add(c.size());
        auto& row=clauses.emplace_back();
        row.reserve(c.size());
        for(auto lit:c) {
            auto v=lit.var();
            need(v<n && seen[v]!=clauses.size());
            seen[v]=clauses.size();
            row.push_back(lit.sign()?-int(v+1):int(v+1));
        }
    }
    Network net(int(n),time);
    net.parse(clauses);
    net.check_dag();
    net.graph();
    if(!cnf.get_weights().empty() || cnf.get_sampl_vars().size()<n)net.forced.resize(net.n+1);
    Proof proof(net);
    for(int i=1;i<int(net.nodes.size());++i)proof.verify(i);
    detail="vertices "+std::to_string(net.nodes.size()-1)+" edges "+std::to_string(net.edges.size());
    auto result=evaluate(net,cnf,detail);
    time.check();
    return result;
} catch(const circuit::Miss&) { return {}; }
  catch(const circuit::Limit&) { return {}; }
  catch(const std::bad_alloc&) { return {}; }
} // namespace Structural::reach
