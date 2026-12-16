// SPDX-License-Identifier: MIT
// Included from reach.cpp after network recognition. All independent
// switches must be observed. Internal labels have a unique extension.
namespace distance_dp {
using std::abs;
using std::array;
using std::find;
using std::map;
using std::min;
using std::max;
using std::move;
using std::set;
using std::unordered_map;
using std::vector;

struct Costs {
    vector<array<mpz_class,2>> factors;
    mpz_class denominator=1;
    explicit Costs(int n) : factors(n+1,{1,1}) {}
    void price(int v,const mpq_class& a,const mpq_class& b) {
        if(a==1 && b==1)return;
        mpz_class den=lcm(a.get_den(),b.get_den());
        factors[v][0]=a.get_num()*(den/a.get_den());
        factors[v][1]=b.get_num()*(den/b.get_den());
        denominator*=den;
    }
};

// A shortest path to a vertex is simple. Any shorter chord made of
// fixed edges would contradict shortestness. Enumerate these possible
// paths to bound labels and identify mandatory predecessor bundles.
// Label zero is unreachable. Positive d denotes graph distance d-1.
struct Paths {
    Network& net;
    int n;
    vector<vector<int>> edges,distance;
    vector<set<int>> pred;
    vector<V> states;
    V pos,path,seeds;
    size_t probes=0;
    int index(int v,int d){return v*n+d;}
    Paths(Network& graph):net(graph),n(int(graph.nodes.size())),edges(n),distance(n,V(n,n)),pred(n*n),states(n),pos(n) {
        for(int i=1;i<n;++i)distance[i][i]=0;
        for(auto e:net.edges) {
            if(!e.from){seeds.push_back(e.to);continue;}
            if(!e.control)distance[e.from][e.to]=distance[e.to][e.from]=1;
            edges[e.from].push_back(e.to);
            edges[e.to].push_back(e.from);
        }
        for(int k=1;k<n;++k)for(int i=1;i<n;++i)if(distance[i][k]<n) {
            net.time.add(n);
            for(int j=1;j<n;++j)distance[i][j]=min(distance[i][j],distance[i][k]+distance[k][j]);
        }
        for(int seed:seeds) {
            visit(seed);
        }
        for(int i=1;i<n;++i){
            if(!net.positive || distance[i][net.target]==n)states[i].push_back(0);
            if(net.positive||distance[i][net.target]==n)
                for(int d=1;d<n;++d)if(!pred[index(i,d)].empty())states[i].push_back(d);
        }
    }
    void visit(int v){
        int d=int(path.size())+1;
        need(++probes<=10000000);
        net.time.add(path.size()+1);
        for(int u:path)if(distance[u][v]<d-pos[u])return;
        pred[index(v,d)].insert(d==1?0:path.back());
        path.push_back(v);pos[v]=d;
        for(int w:edges[v])if(!pos[w]) {
            visit(w);
        }
        path.pop_back();pos[v]=0;
    }
};


// Each packed field holds a distance label plus a low bit indicating
// that a lower predecessor has already been selected. Entries agree on
// shared distances and their witness bits merge by OR. A forgotten
// reached vertex must already have a witness.
struct RankTable {
    V scope;
    unordered_map<uint64_t,mpz_class> rows;
    size_t bytes=0;
    static constexpr int width=10;
    static constexpr uint64_t field=(1ULL<<width)-1;
    void put(uint64_t key, const mpz_class& w) {
        if(!w)return;
        auto [p,fresh]=rows.try_emplace(key);
        if(fresh)bytes+=96+mpz_size(p->second.get_mpz_t())*8;
        size_t prev=mpz_size(p->second.get_mpz_t());
        p->second+=w;
        bytes+=max<size_t>(mpz_size(p->second.get_mpz_t()),prev)*8-prev*8;
        need(rows.size()<=1000000 && bytes<200000000);
    }
    bool has(int v) const {return find(scope.begin(),scope.end(),v)!=scope.end();}
    struct Match { uint64_t key;const mpz_class* weight; };
    struct Index {
        uint64_t mask=0;
        unordered_map<uint64_t,vector<Match>> by;
    };
    static RankTable eliminate(int v, vector<RankTable>& tables, Budget& time) {
        V scope{v};
        vector<Index> indexes;
        while(true){
            auto use=tables.end();
            double best=1e300;
            for(auto p=tables.begin();p!=tables.end();++p)if(p->has(v)) {
                double cost=double(p->rows.size());
                for(int u:scope)if(p->has(u))cost/=10;
                if(cost<best){best=cost;use=p;}
            }
            if(use==tables.end())break;
            Index& idx=indexes.emplace_back();
            V shifts;
            for(int u:use->scope) {
                auto p=find(scope.begin(),scope.end(),u);
                int shift=int(p-scope.begin())*width;
                if(p!=scope.end()) {if(indexes.size()>1)idx.mask|=(field-1)<<shift;}
                else {scope.push_back(u);need(scope.size()<=6);}
                shifts.push_back(shift);
            }
            time.add(use->rows.size());
            for(auto& [key,w]:use->rows) {
                uint64_t aligned=0,t=key;
                for(int shift:shifts){aligned|=(t&field)<<shift;t>>=width;}
                idx.by[aligned&idx.mask].push_back({aligned,&w});
            }
            use->scope.clear();
        }
        need(!indexes.empty());
        RankTable result;
        result.scope.assign(scope.begin()+1,scope.end());
        auto walk=[&](auto& self,size_t j,uint64_t key,const mpz_class& w)->void {
            auto& idx=indexes[j];
            auto p=idx.by.find(key&idx.mask);
            if(p==idx.by.end())return;
            for(auto [bits,factor]:p->second) {
                time.add();
                uint64_t next=key|bits;
                if(j+1==indexes.size()) {
                    if(!(next&field) || next&1)result.put(next>>width,w*(*factor));
                }else if(*factor==1)self(self,j+1,next,w);
                else self(self,j+1,next,w*(*factor));
            }
        };
        walk(walk,0,0,mpz_class(1));
        erase_if(tables,[](const auto& t){return t.scope.empty();});
        return result;
    }
};

struct RankPricing {
    Network& net;
    Costs& costs;
    int n;
    Paths paths;
    V base,domain,seen,truth,edge_id,initial;
    vector<V> single,pair,free;
    map<std::pair<int,int>,V> links;
    int stamp=0,control=0;
    mpz_class scalar=1;
    vector<RankTable> tables;
    int width=0;
    RankPricing(Network& graph,Costs& prices)
        :net(graph),costs(prices),n(int(net.nodes.size())),paths(net),base(net.n+1),domain(n),seen(net.n+1),truth(net.n+1),edge_id(net.n+1,-1),initial(net.n+1),single(n),pair(net.edges.size()),free(net.n+1){
        for(int i=1;i<n;++i){
            int x=net.nodes[i].base;
            if(net.gates[abs(x)].out)base[abs(x)]=x>0?i:-i;
        }
        for(int i=0;i<int(net.edges.size());++i) {
            auto e=net.edges[i];
            links[{e.from,e.to}].push_back(i);
            if(e.control)edge_id[abs(e.control)]=i;
        }
        for(int v=1;v<=net.n;++v)if(!net.pin[v]&&!net.bit_owner[v]&&!net.gates[v].out)initial[v]=1;
    }
    int cut(int v) const {
        if(net.vertex[v])return net.vertex[v];
        if(net.bit_owner[v])return net.bit_owner[v];
        if(net.forced[v])return abs(net.forced[v]);
        if(base[v])return abs(base[v]);
        return initial[v]?-v:0;
    }
    bool evaluate(int v){
        if(seen[v]==stamp)return truth[v];
        seen[v]=stamp;
        bool value;
        if(net.pin[v])value=net.pin[v]>0;
        else if(initial[v]) {need(abs(control)==v);value=control>0;}
        else if(int r=net.vertex[v])value=(domain[r]!=0)==(net.nodes[r].reach>0);
        else if(int i=net.bit_owner[v]){
            int k=net.bit_pos[v];
            int shift=int(net.nodes[i].bits.size())-1-k;
            bool bit=(max(0,domain[i]-1)>>shift)&1;
            value=bit==(net.nodes[i].bits[k]>0);
        }
        else if(int f=net.forced[v])value=(domain[abs(f)]>1)==(f>0);
        else if(int b=base[v])value=(domain[abs(b)]==1)==(b>0);
        else{
            auto& g=net.gates[v];
            need(g.out);
            value=true;
            for(int x:g.in)if(evaluate(abs(x))!=(x>0)){value=false;break;}
            if(g.out<0)value=!value;
        }
        truth[v]=value;
        return value;
    }
    mpz_class product(const V& wires,int setting=0){
        control=setting;
        ++stamp;
        mpz_class r=1;
        net.time.add(1+wires.size());
        for(int v:wires)r*=costs.factors[v][evaluate(v)];
        return r;
    }
    // Traverse actual dependencies of every priced output, stopping
    // only at known bits, primary inputs and proved vertex functions.
    // Charge each wire exactly once. Any wider support declines.
    void assign(){
        V constants;
        for(int v=1;v<=net.n;++v){
            auto& w=costs.factors[v];
            if(w[0]==w[1]){scalar*=w[0];continue;}
            int label=0;
            set<int> vertices;
            ++stamp;
            auto gather=[&](auto& self,int wire)->void{
                if(seen[wire]==stamp)return;
                seen[wire]=stamp;
                net.time.add();
                int c=cut(wire);
                if(c>0){vertices.insert(c);return;}
                if(c<0){need(!label||label==wire);label=wire;return;}
                for(int x:net.gates[wire].in)self(self,abs(x));
            };
            gather(gather,v);
            if(label){
                int j=edge_id[label];
                if(j<0){need(vertices.empty());free[label].push_back(v);}
                else{
                    auto e=net.edges[j];
                    for(int i:vertices)need(e.from==i||e.to==i);
                    pair[j].push_back(v);
                }
            }else if(vertices.empty())constants.push_back(v);
            else if(vertices.size()==1)single[*vertices.begin()].push_back(v);
            else{
                need(vertices.size()==2);
                auto p=links.find({*vertices.begin(),*vertices.rbegin()});
                need(p!=links.end());
                pair[p->second.front()].push_back(v);
            }
        }
        scalar*=product(constants);
        for(int v=1;v<=net.n;++v)if(initial[v]&&edge_id[v]<0)
            scalar*=product(free[v],v)+product(free[v],-v);
    }
    // Parallel edges share a single predecessor event. Aggregate their
    // on/off masses before applying the gap and witness restrictions.
    void factors(){
        for(int i=1;i<n;++i) {
            auto& u=tables.emplace_back();
            u.scope={i};
            for(int d:paths.states[i]){
                domain[i]=d;
                u.put(2*d,product(single[i]));
            }
        }
        paths.states[0]={0};
        for(auto& [ends,indices]:links){
            auto [i,j]=ends;
            auto& f=tables.emplace_back();
            f.scope=i?V{i,j}:V{j};
            for(int a:paths.states[i])for(int b:paths.states[j]){
                net.time.add(1+indices.size());
                domain[i]=a;domain[j]=b;
                const auto& left=paths.pred[paths.index(i,a)];
                const auto& right=paths.pred[paths.index(j,b)];
                bool force=(left.size()==1&&*left.begin()==j)||(right.size()==1&&*right.begin()==i);
                bool up=(a==b+1 && b>0 && left.count(j));
                bool down=(b==a+1 && (!i||a>0) && right.count(i));
                bool active=up||down||(i&&a==b&&!force);
                if(force&&!active)continue;
                mpz_class off=1,on=0;
                for(int k:indices){
                    int x=net.edges[k].control;
                    mpz_class closed=x?product(pair[k],-x):mpz_class(0);
                    mpz_class open=active?product(pair[k],x):mpz_class(0);
                    on=on*closed+(on+off)*open;
                    off*=closed;
                }
                int shift=i?RankTable::width:0;
                uint64_t key=(uint64_t(2*b)<<shift)|(2*a);
                if(!force)f.put(key,off);
                f.put(key|unsigned(up)|(uint64_t(down)<<shift),on);
            }
        }
    }
    mpq_class run(){
        assign();
        factors();
        vector<set<int>> graph(n);
        for(auto& [ends,ids]:links)if(ends.first){
            graph[ends.first].insert(ends.second);
            graph[ends.second].insert(ends.first);
        }
        V active(n,1);
        for(int step=1;step<n;++step){
            size_t bytes=0;
            for(auto& tab:tables){
                if(tab.rows.empty())return 0;
                bytes+=tab.bytes;
            }
            need(bytes<280000000);
            int k=-1;uint64_t best=UINT64_MAX;
            for(int i=1;i<n;++i)if(active[i]&&graph[i].size()<=5){
                int fill=0;uint64_t states=1;
                for(int u:graph[i]){
                    states*=paths.states[u].size();
                    for(int w:graph[i])if(u<w&&!graph[u].count(w))++fill;
                }
                auto cost=states*(1+fill*4);
                if(cost<best){best=cost;k=i;}
            }
            need(k>0);active[k]=0;
            width=max(width,int(graph[k].size()));
            RankTable tab=RankTable::eliminate(k,tables,net.time);
            if(tab.scope.empty()){
                if(tab.rows.empty())return 0;
                scalar*=tab.rows.begin()->second;
            }else tables.push_back(move(tab));
            for(int u:graph[k]){
                graph[u].erase(k);
                for(int w:graph[k])if(w!=u)graph[u].insert(w);
            }
        }
        need(tables.empty());
        mpq_class ans(scalar,costs.denominator);
        ans.canonicalize();
        return ans;
    }
};
} // namespace distance_dp
