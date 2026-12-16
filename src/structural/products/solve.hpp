// SPDX-License-Identifier: MIT
#pragma once
#include "certify.hpp"
#include <array>
#include <bitset>
#include <unordered_map>

namespace Structural::products {
struct Search {
    static constexpr int width=128;
    using Mask=std::bitset<width>;
    using Key=std::array<Mask,4>;
    struct Hash {
        size_t operator()(const Key& k) const {
            size_t h=0;
            for (auto x:k) h=h*1000003u+std::hash<Mask>{}(x);
            return h;
        }
    };
    Limit& limit;
    Clauses incident;
    Row weight, hits;
    std::vector<Mask> edge;
    std::unordered_map<Key,mpz_class,Hash> memo;
    uint64_t nodes=0;

    // Vertices identical on all edges are interchangeable. A minimal
    // transversal picks at most one, so selecting its class has weight
    // equal to the class size, while discarding it has weight one.
    Search(unsigned n,const Clauses& edges,Limit& budget)
        : limit(budget),hits(edges.size()),edge(edges.size()) {
        Clauses raw(n+1);
        for (int j=0;j<int(edges.size());++j)
            for (int v:edges[j]) raw[v].push_back(j);
        std::map<Row,int> twins;
        for (auto& inc:raw) if (!inc.empty()) ++twins[inc];
        require(twins.size()<=width);
        for (auto& entry:twins) incident.push_back(entry.first);
        std::sort(incident.begin(),incident.end(),[](auto& a,auto& b){
            return a.size()>b.size();
        });
        for (int v=0;v<int(incident.size());++v) {
            weight.push_back(twins.at(incident[v]));
            for (int e:incident[v]) edge[e].set(v);
        }
    }

    // Merge connected factors. Positive factors are uncovered edges.
    // The remaining private edges of a prior choice together give one
    // more factor: at least one must stay private to that choice.
    static void join(std::vector<Mask>& parts,Mask row) {
        for (int i=int(parts.size())-1;i>=0;--i) if ((parts[i]&row).any()) {
            row|=parts[i];
            parts[i]=parts.back();
            parts.pop_back();
        }
        parts.push_back(row);
    }

    mpz_class count(Mask available,const Row& open,const Row& prior) {
        require(++nodes<=10000000);
        limit.tick(open.size()+prior.size()+1);
        // Selecting any vertex on every private edge of a previous
        // choice would destroy its last possible witness.
        for (int u:prior) {
            Mask forbidden=available;
            bool ok=false;
            for (int e:incident[u]) if (hits[e]==1) {
                ok=true;
                forbidden&=edge[e];
                if (forbidden.none()) break;
            }
            limit.tick(incident[u].size());
            if (!ok) return 0;
            available^=forbidden;
        }
        // Only vertices incident to a still-uncovered edge can ever
        // obtain a private edge. Branch on the shortest uncovered edge.
        Mask pool,alive;
        size_t best=width+1;
        Row uncovered;
        uncovered.reserve(open.size());
        for (int e:open) if (!hits[e]) {
            Mask candidates=edge[e]&available;
            size_t k=candidates.count();
            if (!k) return 0;
            if (k<best) { best=k; pool=candidates; }
            alive|=candidates;
            uncovered.push_back(e);
        }
        if (uncovered.empty()) return 1;
        Row selected;
        if (best>1 && uncovered.size()>=2) {
            std::vector<Mask> parts,depends;
            for (int e:uncovered) join(parts,edge[e]&alive);
            for (int u:prior) {
                Mask scope;
                for (int e:incident[u]) if (hits[e]==1) {
                    Mask r=edge[e]&alive;
                    if (r.none()) { scope.reset(); break; } // guaranteed witness
                    scope|=r;
                }
                if (scope.any()) {
                    selected.push_back(u);
                    depends.push_back(scope);
                    join(parts,scope);
                }
            }
            if (parts.size()>1) {
                mpz_class answer(1);
                for (auto c:parts) {
                    Row local,owners;
                    for (int e:uncovered) if ((edge[e]&c).any()) local.push_back(e);
                    for (size_t i=0;i<selected.size();++i)
                        if ((depends[i]&c).any()) owners.push_back(selected[i]);
                    answer*=count(c,local,owners);
                    if (answer==0) break;
                }
                return answer;
            }
        } else selected=prior;
        // Each private edge contains exactly one selected vertex, so
        // incidence determines its owner. No data from dropped factors
        // or already paid class weights enter this residual count.
        Key key{};
        bool cache=best>1 && edge.size()<=width && uncovered.size()>=2;
        if (cache) {
            key[0]=alive;
            for (int e:uncovered) key[1].set(e);
            for (int u:selected) {
                key[2].set(u);
                for (int e:incident[u]) if (hits[e]==1) key[3].set(e);
            }
            auto it=memo.find(key);
            if (it!=memo.end()) return it->second;
        }
        // Partition by the first chosen vertex on this edge. Other
        // vertices of the edge may still have to be chosen later.
        mpz_class answer(0);
        for (int v=0;pool.any();++v) if (pool[v]) {
            selected.push_back(v);
            pool.reset(v);
            alive.reset(v);
            for (int e:incident[v]) ++hits[e];
            answer+=count(alive,uncovered,selected)*weight[v];
            for (int e:incident[v]) --hits[e];
            selected.pop_back();
        }
        if (cache && memo.size()<300000) memo.emplace(key,answer);
        return answer;
    }

    mpz_class run() {
        Mask all;
        Row open;
        for (size_t v=0;v<incident.size();++v) all.set(v);
        for (int j=0;j<int(edge.size());++j) open.push_back(j);
        return count(all,open,{});
    }
};

inline Result solve(unsigned n,const Clauses& cs,Deadline end,std::string& detail) {
    if (!n || n>100000 || cs.empty() || cs.size()>500000) return {};
    try {
        size_t volume=0,large=0;
        for (auto& c:cs) {
            large+=c.size()>2;
            if ((volume+=c.size())>2000000) return {};
        }
        require(std::chrono::steady_clock::now()<end);
        Limit limit{end};
        Certify proof(n,cs,limit);
        Clauses edges;
        try {
            edges=proof.extract(false);
        } catch (const Decline&) {
            // A graph cover condition may itself look like a local
            // definition. Verify the untouched rows in that case.
            require(large<=n && std::chrono::steady_clock::now()<end);
            std::fill(proof.used.begin(),proof.used.end(),false);
            std::fill(proof.sign.begin(),proof.sign.end(),0);
            for (auto& a:proof.args) a.clear();
            proof.free=proof.gates=0;
            edges=proof.extract(true);
        }
        Search search(n,edges,limit);
        auto answer=search.run();
        require(std::chrono::steady_clock::now()<end);
        detail="gates="+std::to_string(proof.gates)+" edges="+std::to_string(edges.size())+
               " classes="+std::to_string(search.incident.size())+" nodes="+std::to_string(search.nodes);
        return mpz_class(answer<<proof.free);
    } catch (const Decline&) {} catch (const std::bad_alloc&) {}
    return {};
}
} // namespace Structural::products
