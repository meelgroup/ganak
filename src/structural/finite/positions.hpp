// SPDX-License-Identifier: MIT
// Count exact position assignments when each new choice can be checked
// against the set of preceding choices and at most the last one.
#pragma once
#include "../api.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <numeric>
#include <unordered_map>
#include <utility>

namespace Structural::positions {
using Word=std::uint64_t;
using Prices=std::vector<std::array<mpq_class,2>>;
struct Decline {};
inline void require(bool test) { if (!test) throw Decline{}; }
inline Word bit(int i) { return Word(1)<<i; }
inline int take(Word& b) { int i=std::countr_zero(b); b&=b-1; return i; }

class Assignment {
    struct Location { int task=-1,slot=-1; };
    struct Condition { Word earlier=0,last=0,required=0; };
    int q;
    Deadline end;
    std::vector<Location> cell;
    std::vector<Word> row,available,forbidden,possible,interchangeable;
    std::vector<Condition> rule;
    std::vector<int> permutation;
    std::vector<bool> remember;
    std::vector<std::unordered_map<Word,mpz_class>> memo;
    std::vector<mpz_class> price;
    mpz_class scale=1,denominator=1;
    unsigned nodes=0,entries=0;
    size_t max_entries=524288;
    int address(int i,int t) const {return i*q+t;}
    Word& ban(int i,int t,int j) {return forbidden[address(i,t)*q+j];}
    void check() const {require(std::chrono::steady_clock::now()<end);}

    // Each positive support edge must be selected at least once at each
    // endpoint. A full exclusion proof on either side suffices: the two
    // parts have equal cardinality and a choice meets one endpoint on each.
    void layout(const Clauses& clauses,const std::vector<int>& select,
                const std::vector<Location>& incidence,const std::vector<int>& axis,
                int orientation,const std::vector<int>& units) {
        std::vector<int> id(axis.size());
        int count[2]{};
        for (size_t i=0;i<axis.size();++i) id[i]=count[axis[i]]++;
        require(count[0]==q && count[1]==q);
        cell.resize(incidence.size());
        row.resize(q);
        std::vector<Word> column(q);
        for (size_t v=1;v<incidence.size();++v) if (select[v]) {
            auto [a,b]=incidence[v];
            if (axis[a]!=orientation) std::swap(a,b);
            int i=id[a],t=id[b];
            require(!(row[i]&bit(t)));
            row[i]|=bit(t);
            column[t]|=bit(i);
            cell[v]={i,t};
        }
        available=row;
        for (size_t v=1;v<cell.size();++v) if (select[v] && units[v]) {
            auto [i,t]=cell[v];
            available[i]&=(units[v]==select[v]?bit(t):~bit(t));
        }
        std::vector<Word> horizontal(q*q),vertical(q*q);
        forbidden.resize(q*q*q);
        for (auto& c:clauses) if (c.size()==2 && std::abs(c[0])!=std::abs(c[1])) {
            int x=std::abs(c[0]),y=std::abs(c[1]);
            require(c[0]==-select[x] && c[1]==-select[y]);
            auto [i,t]=cell[x];
            auto [j,u]=cell[y];
            if (i==j) {
                horizontal[address(i,t)]|=bit(u);
                horizontal[address(i,u)]|=bit(t);
            } else if (t==u) {
                vertical[address(i,t)]|=bit(j);
                vertical[address(j,t)]|=bit(i);
            } else {
                ban(i,t,j)|=bit(u);
                ban(j,u,i)|=bit(t);
            }
        }
        bool rows=true,cols=true;
        for (int i=0;i<q;++i) for (Word slots=row[i];slots;) {
            int t=take(slots);
            rows&=horizontal[address(i,t)]==(row[i]^bit(t));
            cols&=vertical[address(i,t)]==(column[t]^bit(i));
        }
        require(rows || cols);
        check();
    }

    // Sort by exclusion counts to propose a slot order. An actual strict
    // comparison on a complete task pair has ranks 0,...,q-1. Guesses
    // about order are accepted only after checking every forbidden pair.
    std::vector<int> propose() {
        std::vector<int> p(q);
        std::iota(p.begin(),p.end(),0);
        for (int i=0;i<q;++i) if (std::popcount(row[i])==q)
            for (int j=0;j<q;++j) if (i!=j && std::popcount(row[j])==q) {
                Word used=0;
                for (int t=0;t<q;++t) used|=bit(std::popcount(ban(i,t,j)));
                if (std::popcount(used)!=q) continue;
                std::sort(p.begin(),p.end(),[&](int a,int b) {
                    return std::popcount(ban(i,a,j))<std::popcount(ban(i,b,j));
                });
                return p;
            }
        return p;
    }
    bool certify() {
        possible.assign(q,0);
        remember.assign(q,false);
        rule.assign(q*q,{});
        Word earlier=0,last=0;
        for (int k=0;k<q;++k) {
            const int t=permutation[k];
            check();
            for (int i=0;i<q;++i) if (available[i]&bit(t)) {
                possible[k]|=bit(i);
                auto& test=rule[address(i,t)];
                for (int j=0;j<q;++j) if (j!=i) {
                    Word far=available[j]&(earlier&~last);
                    Word near=available[j]&last;
                    Word conflicts=ban(i,t,j);
                    // A task without a compatible later position must
                    // already have been placed. This also cuts off an
                    // out-of-order prefix before it consumes a cache entry.
                    if (!(available[j]&~(earlier|bit(t)|conflicts)))
                        test.required|=bit(j);
                    // The state forgets *where* every earlier task except
                    // the most recent was placed. Its effect on this cell
                    // must therefore be uniform across all such positions.
                    if ((conflicts&far) && (far&~conflicts)) return false;
                    bool a=conflicts&(far?far:near);
                    bool b=conflicts&(near?near:far);
                    if (a) test.earlier|=bit(j);
                    if (b) test.last|=bit(j);
                    if (a!=b) remember[k]=true;
                }
            }
            last=bit(t);
            earlier|=last;
        }
        return true;
    }

    // Price each row once, including all its unselected indicators.
    void costs(const Prices* weights,const std::vector<int>& select,
               const std::vector<int>& units) {
        size_t volume=0;
        if (weights) price.assign(q*q,1);
        for (size_t v=1;v<cell.size();++v) {
            if (!weights) {
                if (!select[v] && !units[v]) scale*=2;
                continue;
            }
            const auto& w=(*weights)[v-1];
            for (const auto& a:w) {
                require(a.get_den()>0);
                volume+=mpz_sizeinbase(a.get_num_mpz_t(),2)+mpz_sizeinbase(a.get_den_mpz_t(),2);
                require(volume<=65536);
            }
            mpz_class d;
            mpz_lcm(d.get_mpz_t(),w[0].get_den_mpz_t(),w[1].get_den_mpz_t());
            denominator*=d;
            std::array<mpz_class,2> x;
            for (int b:{0,1}) x[b]=w[b].get_num()*(d/w[b].get_den());
            if (!select[v]) {
                if (units[v]) scale*=x[units[v]>0];
                else scale*=x[0]+x[1];
            } else {
                auto [i,t]=cell[v];
                for (Word labels=available[i];labels;) {
                    int u=take(labels);
                    auto& z=price[address(i,u)];
                    z*=x[(select[v]>0)==(t==u)];
                    if (!z) available[i]^=bit(u);
                }
            }
            if (!(v&63)) check();
        }
        max_entries=std::min(max_entries,(size_t(128)<<20)/(64+volume/8));
    }

    // A transposition of two still unplaced tasks leaves the entire
    // prefix untouched. Verify every pair table and every live price.
    void symmetries() {
        interchangeable.resize(q);
        for (int i=0;i<q;++i) {
            check();
            for (int j=i+1;j<q;++j) if (available[i]==available[j]) {
                bool same=true;
                for (Word slots=available[i];same && slots;) {
                    int t=take(slots);
                    if (!price.empty() && price[address(i,t)]!=price[address(j,t)]) same=false;
                    if (ban(i,t,j)!=ban(j,t,i)) same=false;
                    for (int k=0;k<q && same;++k)
                        if (i!=k && j!=k && ban(i,t,k)!=ban(j,t,k)) same=false;
                }
                if (same) {
                    interchangeable[i]|=bit(j);
                    interchangeable[j]|=bit(i);
                }
            }
        }
    }

    mpz_class visit(Word done,int last) {
        if (!(++nodes&8191)) {check(); require(nodes<=16000000);}
        int k=std::popcount(done);
        if (k==q) return 1;
        auto& table=memo[remember[k]?last:q];
        if (auto it=table.find(done);it!=table.end()) return it->second;
        const int t=permutation[k];
        const Word prev=remember[k]?bit(last):0;
        mpz_class sum;
        for (Word candidates=possible[k]&~done;candidates;) {
            int i=take(candidates);
            Word copies=candidates&interchangeable[i];
            candidates^=copies;
            const auto& test=rule[address(i,t)];
            if ((test.required&~done) || (test.earlier&(done^prev)) || (test.last&prev)) continue;
            auto sub=visit(done|bit(i),i);
            if (!price.empty()) sub*=price[address(i,t)];
            sum+=sub*(1+std::popcount(copies));
        }
        require(++entries<=max_entries);
        table.emplace(done,sum);
        return sum;
    }

public:
    Assignment(int dimension,Deadline stop):q(dimension),end(stop) {}
    mpq_class run(const Clauses& clauses,const std::vector<int>& select,
              const std::vector<Location>& incidence,const std::vector<int>& axis,
              int orientation,const std::vector<int>& units,const Prices* weights,std::string& detail) {
        layout(clauses,select,incidence,axis,orientation,units);
        costs(weights,select,units);
        symmetries();
        permutation=propose();
        if (!certify()) {
            std::reverse(permutation.begin(),permutation.end());
            if (!certify()) {
                std::iota(permutation.begin(),permutation.end(),0);
                require(certify());
            }
        }
        memo.resize(q+1);
        auto count=visit(0,0);
        check();
        detail="position subsets tasks="+std::to_string(q)+" states="+std::to_string(entries)
            +" last="+std::to_string(std::count(remember.begin(),remember.end(),true));
        mpq_class z(mpz_class(count*scale),denominator);
        z.canonicalize();
        return z;
    }
    static std::optional<mpq_class> solve(unsigned n,const Clauses& clauses,
            const Prices* weights,Deadline end,std::string& detail) try {
        if (n<9 || n>4096 || clauses.size()>250000 || (weights && weights->size()!=n)) return {};
        std::vector<int> select(n+1),units(n+1);
        std::vector<Location> incidence(n+1);
        std::vector<std::vector<int>> adj;
        for (size_t j=0;j<clauses.size();++j) {
            if (!(j&4095)) require(std::chrono::steady_clock::now()<end);
            const auto& row=clauses[j];
            require(!row.empty() && row.size()<=64);
            for (int x:row) require(x && x>=-int(n) && x<=int(n));
            if (row.size()==1 || (row.size()==2 && row.front()==row.back())) {
                int& y=units[std::abs(row[0])];
                if (y && y!=row[0]) return mpq_class(0);
                y=row[0];
            }
            if (row.size()<=2) continue;
            int id=int(adj.size());
            require(id<128);
            adj.emplace_back();
            for (int x:row) {
                int v=std::abs(x);
                auto& edge=incidence[v];
                if (!select[v]) {
                    select[v]=x;
                    edge.task=id;
                } else {
                    require(select[v]==x && edge.task!=id && edge.slot<0);
                    edge.slot=id;
                    adj[id].push_back(edge.task);
                    adj[edge.task].push_back(id);
                }
            }
        }
        if (adj.size()<6 || adj.size()%2) return {};
        for (unsigned v=1;v<=n;++v) if (select[v]) require(incidence[v].slot>=0);
        std::vector<int> axis(adj.size(),-1),queue{0};
        axis[0]=0;
        for (size_t j=0;j<queue.size();++j) for (int v:adj[queue[j]]) {
            if (axis[v]<0) {
                axis[v]=1-axis[queue[j]];
                queue.push_back(v);
            } else require(axis[v]!=axis[queue[j]]);
        }
        require(queue.size()==adj.size());
        for (int side:{0,1}) try {
            Assignment search(int(adj.size()/2),end);
            return search.run(clauses,select,incidence,axis,side,units,weights,detail);
        } catch (const Decline&) {}
        return {};
    } catch (const Decline&) {return {};}
      catch (const std::bad_alloc&) {return {};}
};
} // namespace Structural::positions
