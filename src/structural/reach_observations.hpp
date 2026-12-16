// SPDX-License-Identifier: MIT
// Included from reach_distance.hpp. Each observable tuple is classified
// by its whole set of feasible hidden boundary states. Its price occurs
// once, no matter how many hidden choices yield the same observation.
using Bag=vector<uint64_t>;
struct BagTable {
    static constexpr int width=10;
    static constexpr uint64_t field=(1ULL<<width)-1;
    static constexpr uint64_t witness=1ULL|(1ULL<<10)|(1ULL<<20)|(1ULL<<30)|(1ULL<<40)|(1ULL<<50);
    V scope;
    map<Bag,mpz_class> rows;
    size_t bytes=0;
    bool has(int v) const {return find(scope.begin(),scope.end(),v)!=scope.end();}
    void put(Bag&& entries,const mpz_class& w) {
        if(entries.empty() || !w)return;
        auto by=[](uint64_t x,uint64_t y){
            auto a=x&~witness,b=y&~witness;
            return a<b || (a==b && x>y);
        };
        std::sort(entries.begin(),entries.end(),by);
        // For fixed distances a superset of witnesses dominates.
        // Combining with another factor only takes the union of bits.
        size_t used=0,first=0;
        uint64_t group=UINT64_MAX;
        for(uint64_t x:entries){
            uint64_t base=x&~witness;
            if(group!=base){first=used;group=base;}
            bool covered=false;
            for(size_t j=first;j<used;++j)if((entries[j]&x)==x){covered=true;break;}
            if(!covered)entries[used++]=x;
        }
        entries.resize(used);
        auto [p,fresh]=rows.try_emplace(move(entries));
        if(fresh)bytes+=120+p->first.capacity()*8;
        size_t prev=mpz_size(p->second.get_mpz_t());
        p->second+=w;
        bytes+=max<size_t>(mpz_size(p->second.get_mpz_t()),prev)*8-prev*8;
        need(rows.size()<=1000000 && bytes<200000000);
    }
    void forget(Bag& entries) const {
        size_t used=0;
        for(uint64_t x:entries)if(!(x&field)||(x&1))entries[used++]=x>>width;
        entries.resize(used);
    }
    struct Record {Bag set;const mpz_class* weight;};
    using View=vector<Record>;
    static View permute(const BagTable& table,const V& scope){
        V shifts;
        for(int v:table.scope)shifts.push_back(width*int(find(scope.begin(),scope.end(),v)-scope.begin()));
        View view;
        for(auto& [entries,w]:table.rows){
            auto& t=view.emplace_back();
            t.weight=&w;
            t.set.reserve(entries.size());
            for(uint64_t x:entries) {
                uint64_t y=0;
                for(int shift:shifts){y|=(x&field)<<shift;x>>=width;}
                t.set.push_back(y);
            }
        }
        return view;
    }
    static BagTable join(int v,const BagTable& left,const BagTable& right,bool last,Budget& time,const Paths& paths){
        BagTable result;
        V scope{v};
        for(int x:left.scope)if(x!=v)scope.push_back(x);
        for(int x:right.scope)if(!left.has(x))scope.push_back(x);
        need(scope.size()<=6);
        Compatible allowed(paths,scope);
        result.scope.assign(scope.begin()+last,scope.end());
        uint64_t mask=0;
        for(int k=0;k<int(scope.size());++k)if(left.has(scope[k])&&right.has(scope[k]))
            mask|=(field-1)<<(k*width);
        auto x=permute(left,scope),y=permute(right,scope);
        unordered_map<uint64_t,vector<std::pair<int,uint64_t>>> by;
        for(int k=0;k<int(y.size());++k) {
            time.add(1+y[k].set.size());
            for(auto bits:y[k].set)by[bits&mask].emplace_back(k,bits);
        }
        vector<Bag> joined(y.size());
        V affected;
        // A left/right pair of classes represents a Cartesian product
        // of disjoint observations. First union all of its compatible
        // hidden states, then contribute its weight exactly once.
        for(auto& a:x){
            size_t volume=0;
            time.add(1+a.set.size());
            for(uint64_t u:a.set) {
                auto p=by.find(u&mask);
                if(p==by.end())continue;
                time.add(1+p->second.size());
                for(auto [k,t]:p->second) {
                    auto bits=u|t;
                    if(!allowed(bits))continue;
                    if(last && (bits&field) && !(bits&1))continue;
                    if(joined[k].empty())affected.push_back(k);
                    joined[k].push_back(last?bits>>width:bits);
                    need(++volume<5000000);
                }
            }
            for(int k:affected){
                result.put(move(joined[k]),*a.weight*(*y[k].weight));
                joined[k].clear();
            }
            affected.clear();
        }
        return result;
    }
    static BagTable eliminate(int v,vector<BagTable>& tables,Budget& time,const Paths& paths){
        vector<BagTable> group;
        for(auto& f:tables)if(f.has(v)){group.push_back(move(f));f.scope.clear();}
        std::erase_if(tables,[](const auto& t){return t.scope.empty();});
        need(!group.empty());
        std::sort(group.begin(),group.end(),[](auto& a,auto& b){return a.bytes<b.bytes;});
        BagTable result=move(group[0]);
        for(size_t j=1;j<group.size();++j)result=join(v,result,group[j],j+1==group.size(),time,paths);
        if(group.size()==1) {
            need(result.scope.size()==1);
            BagTable empty;
            for(auto& [states,w]:result.rows){
                Bag t=states;empty.forget(t);empty.put(move(t),w);
            }
            return empty;
        }
        return result;
    }
};

