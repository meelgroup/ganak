// SPDX-License-Identifier: MIT
#include "dispatch.hpp"
#include "circuit/count.hpp"
#include "../petri/gates.hpp"
#include <arjun/arjun.h>
#include <algorithm>
#include <cstdlib>
#include <numeric>


namespace Structural {
namespace {
using Clock = std::chrono::steady_clock;
struct BudgetExceeded {};
struct Block {
    unsigned nv = 0;
    Clauses clauses;
};

// For a plain connected-component partition only the positive indices are
// used. Signed equivalence classes are handled separately below.
class Partition {
    std::vector<unsigned> parent, size;
public:
    explicit Partition(unsigned n): parent(n), size(n,1) {
        std::iota(parent.begin(),parent.end(),0);
    }
    unsigned find(unsigned i) {
        while (parent[i]!=i) {parent[i]=parent[parent[i]]; i=parent[i];}
        return i;
    }
    void join(unsigned i,unsigned j) {
        i=find(i); j=find(j);
        if (i==j) return;
        if (size[i]<size[j]) std::swap(i,j);
        parent[j]=i;
        size[i]+=size[j];
    }
};

struct Run {
    const Options& opts;
    Deadline deadline;
    std::string recognized;
    void check() const {
        if (Clock::now()>=deadline) throw BudgetExceeded{};
    }

    Result solve(const Block& b, std::string& method) {
        check();
        if (b.nv==1) {
            // Normalized clauses on one variable have a single literal.
            int first=b.clauses.front().front();
            method="unit";
            for (const auto& c:b.clauses) {
                if (c.size()!=1) return {};
                if (c.front()!=first) return mpz_class(0);
            }
            return mpz_class(1);
        }
        auto call=[&](auto fn,const char* family) -> Result {
            check();
            std::string info;
            auto z=fn(b.nv,b.clauses,deadline,info);
            if (!info.empty() || z) {
                recognized=std::string(family)+" "+info;
                if (z) method=recognized;
            }
            check();
            return z;
        };
        // Dense gate networks can have a tiny algebraic description even
        // if ordinary propagation would destroy useful output definitions.
        if (opts.circuit && b.nv>=24)
            if (auto z=call(circuit::solve,"circuit")) return z;
        // List-color decoding is cheap and more restrictive than general CSP.
        if (opts.finite && opts.colors)
            if (auto z=call(coloring,"finite")) return z;
        if (opts.guarded)
            if (auto z=call(witnesses,"guarded")) return z;
        if (opts.affine)
            if (auto z=call(affine,"affine")) return z;
        if (opts.finite)
            if (auto z=call(finite,"finite")) return z;
        if (opts.circuit && b.nv<24)
            if (auto z=call(circuit::solve,"circuit")) return z;
        if (opts.guarded)
            if (auto z=call(incidence_count,"guarded")) return z;
        // A single small unrecognized component must not needlessly
        // invalidate a product containing large certified components.
        if (b.nv<=12 && b.clauses.size()<=192) {
            unsigned total=0;
            for (unsigned bits=0;bits<(1u<<b.nv);++bits) {
                if (!(bits&255)) check();
                bool ok=true;
                for (const auto& c:b.clauses) {
                    bool sat=false;
                    for (int x:c) if (bool(bits&(1u<<(std::abs(x)-1)))==(x>0)) {sat=true;break;}
                    if (!sat) {ok=false;break;}
                }
                total+=ok;
            }
            method="small";
            return mpz_class(total);
        }
        return {};
    }

    // Exact factorization by incidence connectivity. No contribution from
    // partially solved components may escape if any other block declines.
    Result product(unsigned n, Clauses cs, std::string& method) {
        check();
        Partition d(n+1);
        std::vector<unsigned> which(n+1), index(n+1);
        for (const auto& c:cs) {
            unsigned head=std::abs(c.front());
            for (int x:c) {
                unsigned v=std::abs(x);
                d.join(head,v);
                index[v]=1;
            }
        }
        unsigned free=0;
        std::vector<Block> blocks;
        for (unsigned v=1; v<=n; ++v) {
            if (!index[v]) {++free; continue;}
            auto& id=which[d.find(v)];
            if (!id) {
                if (blocks.size()>=256) return {};
                blocks.emplace_back();
                id=unsigned(blocks.size());
            }
            index[v]=++blocks[id-1].nv;
        }
        if (blocks.empty()) return {};
        if (blocks.size()==1 && !free) {
            blocks[0].clauses=std::move(cs);
        } else {
            for (auto& c:cs) {
                auto& b=blocks[which[d.find(std::abs(c.front()))]-1];
                for (int& x:c) x=(x<0?-1:1)*int(index[std::abs(x)]);
                b.clauses.emplace_back(std::move(c));
            }
        }
        mpz_class answer=1;
        std::string methods;
        // Check the largest blocks first to limit overhead on a decline.
        std::sort(blocks.begin(),blocks.end(),[](const auto& a,const auto& b){
            return a.clauses.size()>b.clauses.size();
        });
        for (auto& b:blocks) {
            std::string sub;
            auto z=solve(b,sub);
            if (!z) return {};
            if (methods.size()<320) methods+=(methods.empty()?"":" + ")+sub;
            answer*=*z;
        }
        method=methods;
        if (blocks.size()>1) method+=" components "+std::to_string(blocks.size());
        if (free) method+=" free "+std::to_string(free);
        answer<<=free;
        return answer;
    }
};

// Unit propagation fixes variables uniquely. A variable that merely loses
// all occurrences is still part of the counting domain and remains free.
inline unsigned code(int x) { return 2u*(unsigned(std::abs(x))-1)+(x<0); }
struct Unsat {};
unsigned propagate(unsigned& n,Clauses& cs,int assume=0) {
    if (!assume && std::none_of(cs.begin(),cs.end(),[](auto& c){return c.size()==1;})) return 0;
    std::vector<std::vector<unsigned>> occ(2*n);
    std::vector<unsigned> open(cs.size());
    std::vector<int> assigned(n+1),todo;
    auto put=[&](int x){
        int& assigned_lit=assigned[std::abs(x)];
        if (assigned_lit==-x) throw Unsat{};
        if (!assigned_lit) {assigned_lit=x; todo.push_back(x);}
    };
    if (assume) put(assume);
    for (unsigned j=0;j<cs.size();++j) {
        open[j]=cs[j].size();
        if (open[j]==1) put(cs[j][0]);
        for (int x:cs[j]) occ[code(x)].push_back(j);
    }
    for (size_t t=0;t<todo.size();++t) {
        int x=todo[t];
        for (unsigned j:occ[code(x)]) open[j]=0; // already satisfied
        for (unsigned j:occ[code(-x)]) {
            if (!open[j]) continue;
            if (--open[j]==0) throw Unsat{};
            if (open[j]==1) {
                int last=0;
                for (int y:cs[j]) {
                    const int a=assigned[std::abs(y)];
                    if (a==y) {open[j]=0;break;}
                    if (!a) last=y;
                }
                if (open[j]) {
                    if (!last) throw Unsat{};
                    put(last);
                }
            }
        }
    }
    std::vector<int> ren(n+1);
    unsigned next=0;
    for (unsigned v=1;v<=n;++v) if (!assigned[v]) ren[v]=++next;
    for (unsigned j=0;j<cs.size();++j) {
        auto& c=cs[j];
        if (!open[j]) {c.clear(); continue;}
        std::erase_if(c,[&](int x){return assigned[std::abs(x)]!=0;});
        if (c.empty()) throw Unsat{};
        for (int& x:c) x=(x<0?-1:1)*ren[std::abs(x)];
    }
    std::erase_if(cs,[](const auto& c){return c.empty();});
    n=next;
    return unsigned(todo.size());
}

// SCCs in the binary implication graph certify signed aliases, including
// cycles without a single explicit equality pair. Reverse arcs out of x
// are complements of forward arcs out of ~x. Avoid recursive DFS.
unsigned aliases(unsigned& n, Clauses& clauses) {
    if (std::none_of(clauses.begin(),clauses.end(),[](auto& c){return c.size()==2;})) return 0;
    std::vector<std::vector<unsigned>> arcs(2*n);
    for (auto& c:clauses) if (c.size()==2) {
        auto a=code(c[0]),b=code(c[1]);
        arcs[a^1].push_back(b);
        arcs[b^1].push_back(a);
    }
    std::vector<unsigned> order,st,next(2*n),component(2*n,2*n);
    std::vector<bool> seen(2*n);
    for (unsigned v=0;v<2*n;++v) if (!seen[v]) {
        st.push_back(v);seen[v]=true;
        while (!st.empty()) {
            unsigned x=st.back();
            if (next[x]==arcs[x].size()) {order.push_back(x);st.pop_back();continue;}
            unsigned y=arcs[x][next[x]++];
            if (!seen[y]) {st.push_back(y);seen[y]=true;}
        }
    }
    for (auto it=order.rbegin();it!=order.rend();++it) {
        const auto v=*it;
        if (component[v]!=2*n) continue;
        component[v]=v;
        st.push_back(v);
        while (!st.empty()) {
            unsigned x=st.back();st.pop_back();
            for (auto t:arcs[x^1]) {
                unsigned y=t^1;
                if (component[y]==2*n) {component[y]=v;st.push_back(y);}
            }
        }
    }
    std::vector<int> literal(2*n);
    unsigned reduced=0;
    for (unsigned x=0;x<2*n;x+=2) {
        auto a=component[x],b=component[x^1];
        if (a==b) throw Unsat{};
        if (!literal[a]) {literal[a]=int(++reduced);literal[b]=-int(reduced);}
    }
    const unsigned saved=n-reduced;
    if (!saved) return 0;
    n=reduced;
    for (auto& c:clauses) {
        for (int& x:c) x=literal[component[code(x)]];
        std::sort(c.begin(),c.end(),[](int a,int b){return code(a)<code(b);});
        c.erase(std::unique(c.begin(),c.end()),c.end());
    }
    std::erase_if(clauses,[](const auto& c){
        return std::adjacent_find(c.begin(),c.end(),[](int a,int b){return a==-b;})!=c.end();
    });
    return saved;
}

// Exact equality of canonical literal vectors is required. Duplicate clauses
// contribute no choices, whereas two distinct selector rows generally do.
bool dedup(Clauses& cs) {
    if (cs.size()>150000) return false;
    for (auto& c:cs) std::sort(c.begin(),c.end());
    std::sort(cs.begin(),cs.end());
    auto end=std::unique(cs.begin(),cs.end());
    if (end==cs.end()) return false;
    cs.erase(end,cs.end());
    return true;
}

Result expose(Run& run,unsigned n,Clauses cs,std::string& method,
              int assume=0,bool retry=true) {
    try {
        run.check();
        unsigned fixed=propagate(n,cs,assume);
        bool changed=dedup(cs);
        unsigned merged=0,gates=0;
        for (int pass=0;pass<3 && !cs.empty();++pass) {
            run.check();
            unsigned old=n;
            merged+=aliases(n,cs);
            if (n!=old) {
                fixed+=propagate(n,cs);
                dedup(cs);
            }
            if (run.opts.circuit && (fixed || merged) && !pass && !cs.empty()) {
                std::string info;
                if (auto z=circuit::solve(n,cs,run.deadline,info)) {
                    method="circuit "+info+" fixed "+std::to_string(fixed)+" aliases "+std::to_string(merged);
                    return z;
                }
            }
            if (n<=65536 && !cs.empty() && std::any_of(cs.begin(),cs.end(),
                  [](auto& c){return c.size()>=3;})) {
                run.check();
                auto reduced=Petri::reduce_or_gates(n,cs,std::vector<bool>(n,true));
                if (reduced) {
                    unsigned size=reduced->removed.size();
                    gates+=size;n-=size;
                    cs=std::move(reduced->clauses);
                    dedup(cs);
                }
            }
            if (n==old) break;
        }
        run.check();
        if (cs.empty()) {method="free "+std::to_string(n); return mpz_class(1)<<n;}
        if (fixed || merged || gates || changed) {
            auto z=run.product(n,cs,method);
            if (z) {
                method+=" fixed "+std::to_string(fixed)+" aliases "+std::to_string(merged)
                       +" gates "+std::to_string(gates);
                return z;
            }
        }
        // An encoding switch can guard a large fraction of the formula.
        // Try only one split. Both branches count all remaining variables,
        // including the dormant variables from the other branch.
        if (retry && n<=16384 && cs.size()>=8 && cs.size()<=100000) {
            std::vector<unsigned> freq(n+1);
            for (const auto& c:cs) for (int x:c) ++freq[std::abs(x)];
            int v=int(std::max_element(freq.begin(),freq.end())-freq.begin());
            if (2*freq[v]>=cs.size()) {
                std::string a,b;
                auto lo=expose(run,n,cs,a,-v,false);
                if (!lo) return {};
                auto hi=expose(run,n,std::move(cs),b,v,false);
                if (!hi) return {};
                method="split {"+a+"} {"+b+"}";
                return *lo+*hi;
            }
        }
        return {};
    } catch (const Unsat&) {
        method="contradiction";
        return mpz_class(0);
    }
}
// Some encoders split a disjunction into an OR definition and a single
// use. Fold those definitions before propagating outputs. Otherwise fixing
// an output can erase half a gate and obscure a whole arithmetic circuit.
// This is an optional retry on a private copy after the normal pass fails.
Result unfold(Run& run,unsigned n,Clauses cs,std::string& method) {
    try {
        run.check();
        dedup(cs);
        const auto stop=std::min(run.deadline,Clock::now()+std::chrono::milliseconds(550));
        auto finish=[&](unsigned removed,unsigned aliases_count)->Result{
            if (Clock::now()>=stop)return {};
            std::string info;
            auto z=circuit::solve(n,cs,stop,info);
            if(z)method="circuit "+info+" before-propagation gates "+std::to_string(removed)
                       +" aliases "+std::to_string(aliases_count);
            return z;
        };
        // Merging whole cycles is safe even if they connect signed copies
        // of signal or output variables. Keep the remaining unit clauses.
        unsigned links=aliases(n,cs);
        if(links){
            dedup(cs);
            if(auto z=finish(0,links))return z;
        }
        if(Clock::now()>=stop)return {};
        auto reduced=Petri::reduce_or_gates(n,cs,std::vector<bool>(n,true),256);
        if(!reduced)return {};
        const unsigned removed=reduced->removed.size();
        n-=removed;
        cs=std::move(reduced->clauses);dedup(cs);
        if(auto z=finish(removed,links))return z;
        if(Clock::now()>=stop)return {};
        unsigned fixed=propagate(n,cs);
        for(unsigned i=0;i<3 && !cs.empty();++i){
            unsigned merged=aliases(n,cs);
            if(!merged)break;
            links+=merged;
            fixed+=propagate(n,cs);
        }
        if(!fixed && !links)return {};
        return finish(removed,links);
    }catch(const Unsat&){
        method="circuit contradiction before-propagation";
        return mpz_class(0);
    }
}
} // namespace

Result snapshot(unsigned n,Clauses cs,const Options& opts,std::string& report) {
    report.clear();
    if (!n || n>200000 || cs.empty() || cs.size()>750000 ||
        opts.milliseconds<=0 || !(opts.finite || opts.affine || opts.guarded || opts.circuit)) return {};
    Run run{opts,Clock::now()+std::chrono::milliseconds(opts.milliseconds),{}};
    try {
        size_t volume=0;
        // Both callers supply normalized clauses. Reject any malformed
        // snapshot before indexing sign tables or reasoning about sizes.
        std::vector<size_t> seen(n+1);
        for (size_t j=0;j<cs.size();++j) {
            const auto& c=cs[j];
            if (c.empty() || c.size()>256 || (volume+=c.size())>2400000) return {};
            for (int x:c) {
                if (!x || x < -int(n) || x > int(n) || seen[std::abs(x)]==j+1) return {};
                seen[std::abs(x)]=j+1;
            }
        }
        std::string method;
        auto z=run.product(n,cs,method);
        if (!z && opts.circuit && n>=24 && n<=16000 && volume<=450000 &&
            cs.size()>=n && cs.size()<=70000 &&
            std::count_if(cs.begin(),cs.end(),[](auto& c){return c.size()==2;})>=n/6 &&
            std::count_if(cs.begin(),cs.end(),[](auto& c){return c.size()>=3;})>=n/8) {
            z=expose(run,n,cs,method);
            if(!z)z=unfold(run,n,std::move(cs),method);
        } else if (!z) z=expose(run,n,std::move(cs),method);
        run.check();
        if (z) {report="counted "+method;return z;}
        if (!run.recognized.empty()) report="declined "+run.recognized;
    } catch (const BudgetExceeded&) {
        report="time limit "+run.recognized;
    } catch (const std::bad_alloc&) {
        report="allocation limit";
    }
    return {};
}

Result try_count(const ArjunNS::SimplifiedCNF& cnf,const Options& opts,std::string& report) {
    report.clear();
    auto nv=cnf.nVars();
    const auto& source=cnf.get_clauses();
    if (!nv || nv>200000 || source.empty() || source.size()>750000 ||
        opts.milliseconds<=0 || !(opts.finite || opts.affine || opts.guarded || opts.circuit) ||
        cnf.get_weighted() || cnf.get_projected() || cnf.get_num_quant_blocks() ||
        !cnf.get_red_clauses().empty() || cnf.get_sampl_vars().size()!=nv ||
        cnf.get_opt_sampl_vars().size()!=nv) return {};
    const auto start=Clock::now();
    try {
        size_t used=0;
        Clauses cs;
        cs.reserve(source.size());
        for (const auto& c:source) {
            if (c.empty() || c.size()>256 || (used+=c.size())>2400000) return {};
            auto& row=cs.emplace_back();
            row.reserve(c.size());
            for (auto x:c) row.push_back((x.sign()?-1:1)*int(x.var()+1));
        }
        auto cfg=opts;
        cfg.milliseconds-=int(std::chrono::duration_cast<std::chrono::milliseconds>(Clock::now()-start).count());
        return snapshot(nv,std::move(cs),cfg,report);
    } catch (const std::bad_alloc&) {
        report="allocation limit";
        return {};
    }
}
} // namespace Structural
