// SPDX-License-Identifier: MIT
#include "dispatch.hpp"
#include "disjoint_sets.hpp"
#include "rewrite.hpp"
#include "partitions/solve.hpp"
#include "polynomial/solve.hpp"
#include "products/solve.hpp"
#include "sequence/solve.hpp"
#include "sequence/spanning.hpp"
#include "ternary/solve.hpp"
#include "separators/solve.hpp"
#if defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
#include "binary/solve.hpp"
#endif
#include "dense.hpp"
#include "paired.hpp"
#include "conditional.hpp"
#include "closure.hpp"
#include "circuit/count.hpp"
#include "../petri/gates.hpp"
#include "../petri/count.hpp"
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

// Inspect a validated nonempty block once. These inexpensive filters
// only choose candidate compilers. Each one still verifies every clause.
struct Shape {
    size_t min_width=std::numeric_limits<size_t>::max(), max_width=0;
    size_t binary=0, ternary=0;
    explicit Shape(const Clauses& clauses) {
        for (const auto& c:clauses) {
            binary+=c.size()==2;
            ternary+=c.size()==3;
            min_width=std::min(min_width,c.size());
            max_width=std::max(max_width,c.size());
        }
    }
    bool uniform(size_t n) const { return min_width==n && max_width==n; }
};

// Both routes verify the complete input, including every extra clause.
// A failed truth-table reduction can still have long conjunctions whose
// incidence sets supply an alternative, independently checkable proof.
Result sum_products(unsigned n, const Clauses& clauses, Deadline end, std::string& detail) {
    if (auto z=polynomial::solve(n,clauses,end,detail)) {
        detail="truth-table "+detail;
        return z;
    }
    if (Clock::now()>=end) return {};
    auto binary=std::count_if(clauses.begin(),clauses.end(),
                              [](const auto& c){ return c.size()==2; });
    if (size_t(binary)*2<clauses.size()) return {};
    if (auto z=products::solve(n,clauses,end,detail)) {
        detail="transversals "+detail;
        return z;
    }
    return {};
}

struct Run {
    const Options& opts;
    Deadline deadline;
    std::string recognized;
    Deadline dense_end{};
    void check() const {
        if (Clock::now()>=deadline) throw BudgetExceeded{};
    }

    Result solve(const Block& b, std::string& method, bool independent) {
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
        const Shape shape(b.clauses);
        auto call=[&](auto fn,const char* family, Deadline stop=Deadline::max()) -> Result {
            check();
            std::string info;
            auto z=fn(b.nv,b.clauses,std::min(stop,deadline),info);
            if (!info.empty() || z) {
                recognized=std::string(family)+" "+info;
                if (z) method=recognized;
            }
            check();
            return z;
        };
        // A whole-CNF decoder may have been blocked by another, unrelated
        // component. Its exact row relation can still be checked in isolation.
        if (independent && opts.sets && opts.milliseconds>=100 && b.nv<=65536)
            if (auto z=call(Petri::count_component,"set-system")) return z;
        // Dense gate networks can have a tiny algebraic description even
        // if ordinary propagation would destroy useful output definitions.
        if (opts.circuit && b.nv>=24)
            if (auto z=call(circuit::solve,"circuit")) return z;
        // A pin can constrain a complete functional network even when
        // its gates are not standard AND or parity clause families.
        if (opts.circuit && opts.milliseconds>=100 && b.nv>=16 &&
            shape.min_width==1 && shape.max_width<=truth::inputs_per_word+1)
            if (auto z=call(circuit::functional_count,"circuit")) return z;
        // A certified partition can have very few orbits even when a
        // variable-by-variable decomposition would build huge tables.
        if (opts.finite && b.nv<=1024)
            if (auto z=call(partitions::solve,"partitions")) return z;
        if (opts.guarded)
            if (auto z=call(witnesses,"guarded")) return z;
        if (opts.affine)
            if (auto z=call(affine,"affine")) return z;
        if (opts.finite && opts.milliseconds>=100 && b.nv<=4096 &&
            b.clauses.size()<=50000 && shape.max_width>3 && shape.max_width<=12 &&
            4*shape.ternary>=3*b.clauses.size())
            if (auto z=call(sequence::spanning::solve,"sequence")) return z;
        if (opts.finite && opts.milliseconds>=100 && b.nv>=4 && shape.min_width==1)
            if (auto z=call(sequence::solve,"sequence")) return z;
        if (opts.finite) {
            // Only a whole, certified system can claim the longer window.
            // A decline never changes the deadline of another method.
            auto count=[&](unsigned n, const Clauses& cs, Deadline end, std::string& info) {
                auto limit=independent ? end : std::max(end,dense_end);
                auto z=finite(n,cs,end,info,limit);
                if (z && Clock::now()>=end) deadline=limit;
                return z;
            };
            if (auto z=call(count,"finite")) return z;
        }
        if (opts.finite && opts.milliseconds>=100 && b.nv<=1024 &&
            b.clauses.size()<=200000 && shape.binary>=b.nv && shape.ternary)
            if (auto z=call(conditional::solve,"conditional")) return z;
        if (opts.circuit && b.nv<24)
            if (auto z=call(circuit::solve,"circuit")) return z;
        if (opts.guarded)
            if (auto z=call(incidence_count,"guarded")) return z;
        // Each candidate works on the complete unprojected block. Avoid
        // expensive planning in short-lived residual callbacks.
        if (opts.milliseconds>=100) {
#if defined(__SIZEOF_INT128__) && (defined(__GNUC__) || defined(__clang__))
            if (opts.finite && b.nv>=16 && shape.max_width<=2)
                if (auto z=call(binary::solve,"binary")) return z;
#endif
            if (opts.guarded && b.nv<=64 && shape.uniform(3) && b.clauses.size()>=4*b.nv)
                if (auto z=call(closure::solve,"closure")) return z;
            if (opts.guarded && b.nv<=512 && shape.uniform(4))
                if (auto z=call(paired::solve,"comparisons")) return z;
            // Higher-arity prohibitions share the independent-set bit masks.
            // Mixed signs are checked by the counter on every occurrence.
            if (opts.guarded && b.nv<=4096 && b.clauses.size()>=4*b.nv &&
                b.clauses.size()<=400000 && shape.max_width>2 && shape.max_width<=6)
                if (auto z=call(dense::solve,"hypergraph")) return z;
            if (opts.circuit && b.nv>96 && b.clauses.size()>=b.nv)
                if (auto z=call(sum_products,"products")) return z;
            if (opts.guarded && b.nv>=16 && b.nv<=127 && b.clauses.size()<=2*b.nv)
                if (auto z=call(separators::solve,"separators")) return z;
            // Width-three fallback for clauses that do not yield a cheap
            // separator. Keep binary-only blocks on the implication route.
            if (opts.guarded && b.nv>=16 && b.nv<=127 && b.clauses.size()<=320 &&
                shape.max_width==3) {
                // Above the separator range, give pure triples a bounded
                // probe. On decline, ordinary search can use exact tables
                // on smaller residuals. Other counters keep their budgets.
                const bool probe=shape.uniform(3) && b.clauses.size()>2*b.nv;
                const auto stop=probe ? Clock::now()+std::chrono::milliseconds(1200) : deadline;
                if (auto z=call(ternary::solve,"ternary",stop)) return z;
            }
        }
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

    // A computed product can leave alongside an exact remainder only for
    // the original ordinary input. Never return a partial product as a count.
    Result product(unsigned n, Clauses cs, std::string& method, Remainder* partial=nullptr) {
        check();
        DisjointSets d(n+1);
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
            auto& id=which[d.root(v)];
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
                auto& b=blocks[which[d.root(std::abs(c.front()))]-1];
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
        Remainder rest;
        for (auto& b:blocks) {
            std::string sub;
            auto z=solve(b,sub,blocks.size()>1);
            if (!z) {
                if (!partial || blocks.size()==1) return {};
                // Only wholly disconnected input components can reach this
                // path. Preserve every variable and clause of a decline.
                for (auto& c:b.clauses) {
                    for (int& x:c) x+=(x>0 ? int(rest.nv) : -int(rest.nv));
                    rest.clauses.emplace_back(std::move(c));
                }
                rest.nv+=b.nv;
                continue;
            }
            if (methods.size()<320) methods+=(methods.empty()?"":" + ")+sub;
            ++rest.completed;
            if (*z==0) {method=methods+" zero component";return mpz_class(0);}
            answer*=*z;
        }
        if (rest.nv) {
            if (partial && rest.completed) {
                rest.multiplier=answer<<free;
                rest.routes=std::move(methods);
                *partial=std::move(rest);
            }
            return {};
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
using rewrite::code;
using rewrite::Unsat;
using rewrite::aliases;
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

// Preserve fixed outputs when recognizing a circuit or a relation. Propagating
// them first may erase part of a complete definition. Both transformations
// below are bijections on models, including any unused representatives.
// Work on a private copy. A decline leaves the ordinary fallback untouched.
template<class Recognize>
Result retry_definitions(unsigned n, Clauses cs, Deadline end, std::string& method,
                         unsigned width, Recognize recognize) {
    if (Clock::now()>=end) return {};
    unsigned merged=0;
    try {
        merged=rewrite::aliases(n,cs);
    } catch (const rewrite::Unsat&) {
        method="contradictory implications";
        return mpz_class(0);
    }
    auto attempt=[&](unsigned folded) -> Result {
        if (Clock::now()>=end) return {};
        if (cs.empty()) {
            method="free representatives";
            return mpz_class(1)<<n;
        }
        std::string info;
        auto z=recognize(n,cs,info);
        if (z) method=info+" compressed aliases="+std::to_string(merged)
                           +" gates="+std::to_string(folded);
        return z;
    };
    if (merged) {
        dedup(cs);
        if (auto z=attempt(0)) return z;
    }
    if (Clock::now()>=end || n>65536) return {};
    // The limit on the width of the use is independent of the fan-in
    // of a definition. All definitions still require both implications.
    auto reduced=Petri::reduce_or_gates(n,std::move(cs),std::vector<bool>(n,true),width);
    if (!reduced) return {};
    const unsigned folded=unsigned(reduced->removed.size());
    n-=folded;
    cs=std::move(reduced->clauses);
    return attempt(folded);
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
// A second independent attempt after the untouched formula declines.
// No partial projection is allowed. Every accepted elimination has a
// local proof of uniqueness and every unused variable has multiplicity two.
Result rewrite_retry(Run& run,unsigned n,Clauses cs,std::string& method) {
    namespace rw=Structural::rewrite;
    try {
        rw::Formula f{n,std::move(cs),{}};
        rw::Limit lim{std::min(run.deadline,Clock::now()+std::chrono::milliseconds(200)),4000000};
        Run trial{run.opts,lim.end,{}};
        rw::deduplicate(f.cs);
        for (int pass=0;pass<8 && f.n;++pass) {
            run.check();
            if (Clock::now()>=lim.end) return {};
            bool any=rw::coalesce(f.cs,lim);
            if (any) ++f.strengthened;
            if (f.merge()) any=true;
            if (f.compact()) any=true;
            if (f.eliminate(lim)) any=true;
            else if (rw::strengthen(f.n,f.cs,lim)) { ++f.strengthened; any=true; }
            if (!any) break;
            auto z=f.n?trial.product(f.n,f.cs,method):Result{mpz_class(1)};
            if (z) {
                if (!f.n) method="resolved";
                method+=" rewrite unique="+std::to_string(f.determined)
                        +" aliases="+std::to_string(f.merged)+" free="+std::to_string(f.unused)
                        +" strengthened="+std::to_string(f.strengthened);
                return mpz_class(*z*f.scale.get_num());
            }
        }
    } catch (const rw::Stop&) {
    } catch (const BudgetExceeded&) {
    } catch (const Unsat&) {
        method="rewrite contradiction"; return mpz_class(0);
    }
    return {};
}
} // namespace

static Result count_snapshot(RootFormula&& input,const Options& opts,std::string& report,
                             Remainder* partial) {
    report.clear();
    if (opts.milliseconds<=0 || !(opts.finite || opts.affine || opts.guarded || opts.circuit)) return {};
    Run run{opts,Clock::now()+std::chrono::milliseconds(opts.milliseconds),{},opts.dense_end};
    try {
        auto n=input.variables();
        size_t volume=input.literals();
        auto cs=std::move(input).take_rows();
        std::string method;
        // A bank of unit constraints may collapse a large set of domains
        // into one small relation. Use a short independent attempt so a
        // disconnected unit cannot force an expensive full-size search.
        if (n>=64 && volume<=400000 && opts.milliseconds>=100 &&
            std::count_if(cs.begin(),cs.end(),[](auto& c){return c.size()==1;})>=int(n/32)) {
            Run first{opts,std::min(run.deadline,Clock::now()+std::chrono::milliseconds(300)),{}};
            try {
                if (auto z=expose(first,n,cs,method,0,false)) {
                    report="counted "+method+" unit-first";
                    return z;
                }
            } catch (const BudgetExceeded&) {}
            method.clear();
        }
        auto z=run.product(n,cs,method,partial);
        // Retry only the unsolved blocks. Retain the exact remainder for
        // regular Ganak if the simplifier declines or exhausts its budget.
        if (partial && partial->nv) {
            n=partial->nv;
            cs=partial->clauses;
            volume=0;
            for (const auto& c:cs) volume+=c.size();
        }
        // Preserve the original unit clauses in a bounded retry. The usual
        // unit propagation and structural passes remain available afterwards.
        if (!z && opts.milliseconds>=100 && n<=65536 && volume<=600000 &&
            std::any_of(cs.begin(),cs.end(),[](const auto& c){return c.size()==1;})) {
            const auto stop=std::min(run.deadline,Clock::now()+std::chrono::seconds(15));
            Run trial{opts,stop,{}};
            try {
                z=retry_definitions(n,cs,stop,method,256,
                    [&](unsigned vars,const Clauses& rows,std::string& info) {
                        return trial.product(vars,rows,info);
                    });
            } catch (const BudgetExceeded&) {}
        }
        if (!z && n<=16000 && volume<=220000 && opts.milliseconds>=100 && cs.size()>=8) {
            z=rewrite_retry(run,n,cs,method);
        }
        if (!z && opts.circuit && n>=24 && n<=16000 && volume<=450000 &&
            cs.size()>=n && cs.size()<=70000 &&
            std::count_if(cs.begin(),cs.end(),[](auto& c){return c.size()==2;})>=n/6 &&
            std::count_if(cs.begin(),cs.end(),[](auto& c){return c.size()>=3;})>=n/8) {
            z=expose(run,n,cs,method);
            if(!z)z=unfold(run,n,std::move(cs),method);
        } else if (!z) z=expose(run,n,std::move(cs),method);
        run.check();
        if (z) {
            if (partial && partial->nv) {
                *z*=partial->multiplier;
                method=partial->routes+" + "+method+" remainder";
                *partial=Remainder{};
            }
            report="counted "+method;
            return z;
        }
        if (!run.recognized.empty()) report="declined "+run.recognized;
    } catch (const BudgetExceeded&) {
        report="time limit "+run.recognized;
    } catch (const std::bad_alloc&) {
        report="allocation limit";
    }
    return {};
}

Result snapshot(unsigned n, Clauses cs, const Options& opts, std::string& report) {
    report.clear();
    if (opts.milliseconds<=0) return {};
    auto input=RootFormula::residual(n,std::move(cs));
    if (!input) return {};
    return count_snapshot(std::move(*input),opts,report,nullptr);
}

Result try_count(RootFormula&& input, const Options& opts, std::string& report,
                 Remainder* partial) {
    if (partial) *partial=Remainder{};
    report.clear();
    if (!input.supports_ordinary() || opts.milliseconds<=0 ||
        !(opts.finite || opts.affine || opts.guarded || opts.circuit)) return {};
    if (!input.oversized() && input.width()<=256)
        return count_snapshot(std::move(input),opts,report,partial);
    const auto nv=input.variables();
    auto cs=std::move(input).take_rows();
    if (input.oversized()) {
        if (opts.guarded && opts.milliseconds>=100) {
            auto end=Clock::now()+std::chrono::milliseconds(opts.milliseconds);
            std::string info;
            auto z=paired::solve(nv,cs,end,info);
            if (z) report="counted comparisons "+info;
            return z;
        }
        return {};
    }
    // Wide inputs can only use routes whose bounds admit a long use.
    if (!opts.circuit) return {};
    try {
        const auto end=Clock::now()+std::chrono::milliseconds(opts.milliseconds);
        std::string info;
        auto z=sum_products(nv,cs,end,info);
        if (z) {
            report="counted products "+info;
            return z;
        }
        z=retry_definitions(nv,std::move(cs),end,info,65536,
            [&](unsigned vars,const Clauses& rows,std::string& detail) {
                return sum_products(vars,rows,end,detail);
            });
        if (z) report="counted "+info;
        return z;
    } catch (const std::bad_alloc&) {
        report="allocation limit";
        return {};
    }
}
} // namespace Structural
