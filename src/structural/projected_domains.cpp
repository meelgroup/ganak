// SPDX-License-Identifier: MIT
// Enumerate visible values with exact-one partitions and prove each
// existential completion by Horn closure on the remaining variables.
#include "projected_domains.hpp"
#include <arjun/arjun.h>
#include <algorithm>
#include <cstdint>
#include <cstdlib>

namespace Structural::projected_domains {
namespace {
using V=std::vector<int>;
using Mask=std::vector<uint8_t>;
struct Miss{};
inline void need(bool ok) { if(!ok)throw Miss{}; }
inline int code(int x) { return 2*std::abs(x)+(x<0); }
struct Budget {
    Deadline end;
    uint64_t ticks=0;
    void check() const { need(std::chrono::steady_clock::now()<end); }
    void add(size_t units=1) {
        if((ticks+=units)>=32768) { ticks=0; check(); }
    }
};

// A default hidden assignment with at most one false hidden literal per
// clause gives a renaming to Horn. After visible values and a backdoor are
// fixed, unit propagation then either conflicts or leaves >=2 unassigned
// hidden literals in every unsatisfied clause. The default assignment on
// those remaining variables is a simultaneous witness.
struct Certificate {
    const Clauses& clauses;
    const Mask& visible;
    const V& occurrences;
    Budget& time;
    V backdoor;
    Mask excluded;

    Certificate(const Clauses& rows,const Mask& shown,const V& occ,Budget& t)
        : clauses(rows),visible(shown),occurrences(occ),time(t),excluded(shown) {}

    bool verifies(const Mask& defaults) {
        for(auto& c:clauses) {
            time.add(c.size());
            bool missed=false;
            for(int x:c)if(!excluded[std::abs(x)] && bool(defaults[std::abs(x)])!=(x>0)) {
                if(missed)return false;
                missed=true;
            }
        }
        return true;
    }

    // Satisfy (x OR y) for every pair of hidden literals in each clause.
    // Implications occur in contraposed pairs. The reverse graph of v
    // consists of complements of successors of its complement.
    V build() {
        Mask defaults(visible.size(),1);
        if(verifies(defaults))return {};
        const int size=2*int(visible.size());
        Clauses graph(size);
        size_t edges=0;
        for(auto& c:clauses) {
            time.add(c.size()*c.size());
            for(int x:c)if(!visible[std::abs(x)])for(int y:c)if(x!=y && !visible[std::abs(y)]) {
                need(++edges<=8000000);
                graph[code(-x)].push_back(code(y));
            }
        }
        for(;;) {
            time.check();
            V order,component(size,-1),stack;
            V next(size);
            for(int v=2;v<size;++v)if(!excluded[v/2] && component[v]==-1) {
                stack.push_back(v);
                component[v]=-2;
                while(!stack.empty()) {
                    time.add();
                    int x=stack.back();
                    if(next[x]==int(graph[x].size())) {
                        stack.pop_back();
                        order.push_back(x);
                        continue;
                    }
                    int y=graph[x][next[x]++];
                    if(!excluded[y/2] && component[y]==-1) {
                        stack.push_back(y);
                        component[y]=-2;
                    }
                }
            }
            int label=0;
            for(auto p=order.rbegin();p!=order.rend();++p)if(component[*p]<0) {
                component[*p]=label;
                stack.push_back(*p);
                while(!stack.empty()) {
                    int x=stack.back();
                    stack.pop_back();
                    time.add(1+graph[x^1].size());
                    for(int y:graph[x^1])if(!excluded[y/2] && component[y^1]<0) {
                        component[y^1]=label;
                        stack.push_back(y^1);
                    }
                }
                ++label;
            }
            V remove(label);
            for(int v=1;v<size/2;++v)if(!excluded[v]) {
                int a=component[2*v],b=component[2*v+1];
                defaults[v]=a>b;
                if(a==b) {
                    int& best=remove[a];
                    if(!best || occurrences[v]>occurrences[best])best=v;
                }
            }
            // Choose one high-occurrence variable from each contradictory
            // component. Branch on its value only for existential feasibility.
            size_t before=backdoor.size();
            for(int v:remove)if(v) {
                need(backdoor.size()<64);
                excluded[v]=1;
                backdoor.push_back(v);
            }
            if(backdoor.size()==before) {
                need(verifies(defaults));
                return backdoor;
            }
        }
    }
};

struct Search {
    Budget& time;
    Clauses clauses,watch,domains,binary;
    Mask visible;
    V shown,value,trail,backdoor,price;
    std::vector<mpz_class> weights;
    mpz_class denominator=1;
    uint64_t nodes=0;
    bool unsat=false;

    Search(size_t n,Budget& t) : time(t),watch(2*n+2),binary(2*n+2),
        visible(n+1),value(n+1),price(n+1,-1) {}

    void pricing(const ArjunNS::SimplifiedCNF& cnf) {
        size_t bits=0;
        for(auto& [raw,pair]:cnf.get_weights()) {
            int v=int(raw)+1;
            need(raw<cnf.nVars());
            auto* neg=dynamic_cast<const ArjunNS::FMpq*>(pair.neg.get());
            auto* pos=dynamic_cast<const ArjunNS::FMpq*>(pair.pos.get());
            need(neg && pos);
            const auto& a=neg->val;
            const auto& b=pos->val;
            if(a==1 && b==1)continue;
            need(visible[v] && price[v]<0);
            bits+=mpz_sizeinbase(a.get_num_mpz_t(),2)+mpz_sizeinbase(a.get_den_mpz_t(),2)
                 +mpz_sizeinbase(b.get_num_mpz_t(),2)+mpz_sizeinbase(b.get_den_mpz_t(),2);
            need(bits<=131072);
            price[v]=int(weights.size());
            weights.push_back(a.get_num()*b.get_den());
            weights.push_back(b.get_num()*a.get_den());
            denominator*=a.get_den()*b.get_den();
        }
    }

    void parse(const ArjunNS::SimplifiedCNF& cnf) {
        for(auto v:cnf.get_sampl_vars()) {
            need(v<cnf.nVars() && !visible[v+1]);
            visible[v+1]=1;
            shown.push_back(int(v+1));
        }
        pricing(cnf);
        // Reject unrelated inputs before duplicating their clause database.
        size_t volume=0,candidates=0;
        for(auto& c:cnf.get_clauses()) {
            need(c.size()<=32 && (volume+=c.size())<=8000000);
            time.add(c.size()+1);
            if(c.size()>=3 && std::all_of(c.begin(),c.end(),[&](auto x){
                return x.var()<cnf.nVars() && visible[x.var()+1];
            }))++candidates;
        }
        need(candidates>=3);
        clauses.reserve(cnf.get_clauses().size());
        V row;
        for(auto& c:cnf.get_clauses()) {
            time.add(c.size()+1);
            row.clear();
            bool tautology=false;
            for(auto x:c) {
                need(x.var()<cnf.nVars());
                int lit=x.sign()?-int(x.var()+1):int(x.var()+1);
                if(std::find(row.begin(),row.end(),-lit)!=row.end()) { tautology=true; break; }
                if(std::find(row.begin(),row.end(),lit)==row.end())row.push_back(lit);
            }
            if(tautology)continue;
            std::sort(row.begin(),row.end());
            clauses.push_back(row);
        }
        std::sort(clauses.begin(),clauses.end(),[&](const V& a,const V& b) {
            time.add();
            return a<b;
        });
        clauses.erase(std::unique(clauses.begin(),clauses.end()),clauses.end());
        V occ(visible.size());
        for(int i=0;i<int(clauses.size());++i) {
            const V& c=clauses[i];
            time.add(c.size()+1);
            bool shown_only=true;
            for(int x:c) {
                ++occ[std::abs(x)];
                shown_only &= visible[std::abs(x)];
            }
            if(c.empty())unsat=true;
            else if(c.size()==1) { if(!enqueue(c[0]))unsat=true; }
            else if(c.size()==2) {
                binary[code(c[0])].push_back(c[1]);
                binary[code(c[1])].push_back(c[0]);
            } else {
                if(shown_only)domains.push_back(c);
                watch[code(c[0])].push_back(i);
                watch[code(c[1])].push_back(i);
            }
        }

        // Each candidate is itself an at-least-one clause. Its alternatives
        // partition all models exactly when pairwise exclusion is proved.
        // Overlapping groups and negated Boolean labels are both sound.
        for(int v:shown)for(int x:{v,-v}) {
            auto& adj=binary[code(x)];
            std::sort(adj.begin(),adj.end());
        }
        std::erase_if(domains,[&](const V& d) {
            time.add(d.size()*d.size());
            for(int x:d)for(int y:d)if(x<y) {
                auto& adj=binary[code(-x)];
                if(!std::binary_search(adj.begin(),adj.end(),-y))return true;
            }
            return false;
        });
        need(domains.size()>=3 && domains.size()<=2048);
        Mask covered(visible.size());
        size_t count=0;
        for(auto& d:domains)for(int x:d)if(!covered[std::abs(x)]) { covered[std::abs(x)]=1; ++count; }
        need(4*count>=3*shown.size());
        // Deterministic ordering independent of literal signs.
        auto by_variable=[](int x,int y){return std::abs(x)<std::abs(y);};
        for(auto& d:domains)std::sort(d.begin(),d.end(),by_variable);
        std::sort(domains.begin(),domains.end(),[&](const V& a,const V& b) {
            return std::lexicographical_compare(a.begin(),a.end(),b.begin(),b.end(),by_variable);
        });
        backdoor=Certificate(clauses,visible,occ,time).build();
    }

    bool enqueue(int x) {
        int& v=value[std::abs(x)];
        if(v)return v==x;
        v=x;
        trail.push_back(x);
        return true;
    }
    void undo(size_t pos) {
        while(trail.size()>pos) {
            value[std::abs(trail.back())]=0;
            trail.pop_back();
        }
    }
    bool propagate(size_t q) {
        for(;q<trail.size();++q) {
            int x=-trail[q];
            const auto& implications=binary[code(x)];
            auto& w=watch[code(x)];
            time.add(1+implications.size()+w.size());
            for(int y:implications)if(!enqueue(y))return false;
            for(size_t j=0;j<w.size();) {
                auto& c=clauses[w[j]];
                if(c[0]==x)std::swap(c[0],c[1]);
                if(value[std::abs(c[0])]==c[0]) { ++j; continue; }
                size_t k=2;
                while(k<c.size() && value[std::abs(c[k])]==-c[k])++k;
                if(k<c.size()) {
                    std::swap(c[1],c[k]);
                    watch[code(c[1])].push_back(w[j]);
                    w[j]=w.back();
                    w.pop_back();
                } else {
                    if(!enqueue(c[0]))return false;
                    ++j;
                }
            }
        }
        return true;
    }

    bool feasible() {
        time.add(1+backdoor.size());
        for(int v:backdoor)if(!value[v]) {
            size_t pos=trail.size();
            for(int x:{-v,v}) {
                bool ok=enqueue(x) && propagate(pos) && feasible();
                undo(pos);
                if(ok)return true;
            }
            return false;
        }
        return true;
    }

    // Every visible literal is priced once, including unit consequences.
    // A hidden branch answers SAT only and never multiplies a model count.
    mpz_class weight(size_t pos) const {
        mpz_class result=1;
        if(!weights.empty())for(;pos<trail.size();++pos) {
            int x=trail[pos],idx=price[std::abs(x)];
            if(idx>=0)result*=weights[idx+(x>0)];
        }
        return result;
    }
    mpz_class count() {
        ++nodes;
        time.add(1+domains.size());
        size_t best=visible.size();
        const V* next=nullptr;
        for(auto& d:domains) {
            size_t left=0;
            for(int x:d) {
                int v=value[std::abs(x)];
                if(v==x) { left=0; break; }
                if(!v)++left;
            }
            if(left && left<best) {
                best=left;
                next=&d;
                if(best==2)break;
            }
        }
        mpz_class sum=0;
        size_t pos=trail.size();
        auto branch=[&](int x) {
            if(enqueue(x) && propagate(pos)) {
                if(weights.empty())sum+=count();
                else {
                    mpz_class scale=weight(pos);
                    if(scale!=0)sum+=scale*count();
                }
            }
            undo(pos);
        };
        if(next) {
            for(int x:*next)if(!value[std::abs(x)])branch(x);
            return sum;
        }
        for(int v:shown)if(!value[v]) {
            branch(v);
            branch(-v);
            return sum;
        }
        return feasible()?1:0;
    }

    mpq_class run() {
        if(unsat || !propagate(0))return 0;
        mpz_class scale=weight(0);
        if(!scale)return 0;
        mpq_class result(scale*count(),denominator);
        result.canonicalize();
        return result;
    }
};
} // namespace

std::optional<mpq_class> solve(const ArjunNS::SimplifiedCNF& cnf, Deadline end, std::string& detail) try {
    unsigned n=cnf.nVars();
    size_t shown=cnf.get_sampl_vars().size();
    if(shown<3 || shown>1024 || shown>=n || n>400000 || cnf.get_clauses().size()>2000000 ||
       cnf.get_num_quant_blocks() || cnf.get_num_no_touch() || !cnf.get_red_clauses().empty())return {};
    Budget time{end};
    time.check();
    Search search(n,time);
    search.parse(cnf);
    mpq_class result=search.run();
    time.check();
    detail="domains "+std::to_string(search.domains.size())+" backdoor "+
        std::to_string(search.backdoor.size())+" nodes "+std::to_string(search.nodes);
    return result;
} catch(const Miss&) { return {}; }
  catch(const std::bad_alloc&) { return {}; }
} // namespace Structural::projected_domains
