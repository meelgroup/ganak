// SPDX-License-Identifier: MIT
// Full model counting for a linear system with a small nonlinear remainder.
// No choice of pivot, orientation, generator or DIMACS ordering is required.
#include "image.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iterator>
#include <map>
#include <numeric>
#include <utility>

namespace Structural {
namespace {
using Vars = std::vector<int>;  // ascending, without repetitions
struct Stop {};
struct Contradiction {};
void require(bool v) { if (!v) throw Stop{}; }

struct Budget {
    Deadline end;
    uint64_t remaining = 60000000, clock_check = 0;
    void charge(uint64_t cost = 1) {
        require(cost <= remaining);
        remaining -= cost;
        if (clock_check < cost) {
            require(std::chrono::steady_clock::now() < end);
            clock_check = 4096;
        } else clock_check -= cost;
    }
};

// A literal has value XOR(vars) + phase. Equations assert value = 0.
struct Form {
    Vars vars;
    bool phase;
    auto operator<=>(const Form&) const = default;
};
using Clause = std::vector<Form>;
using Formula = std::vector<Clause>;

struct Basis {
    Budget& budget;
    std::vector<Form> pivot;
    Vars trail;
    Basis(unsigned n, Budget& b) : budget(b), pivot(n+1) {}

    // Echelon form suffices. New equations never change previous pivots.
    // Backtracking therefore just discards all the newly inserted rows.
    Form reduce(Form f, bool full) {
        Vars rest;
        while (!f.vars.empty()) {
            int v = f.vars.back();
            const auto& row = pivot[v];
            if (row.vars.empty()) {
                if (!full) return f;
                rest.push_back(v);
                f.vars.pop_back();
            } else {
                budget.charge(f.vars.size() + row.vars.size());
                Vars out;
                std::set_symmetric_difference(f.vars.begin(),f.vars.end(),
                    row.vars.begin(),row.vars.end(),std::back_inserter(out));
                f.vars.swap(out);
                f.phase ^= row.phase;
            }
        }
        f.vars.assign(rest.rbegin(),rest.rend());
        return f;
    }
    void add(Form f) {
        f = reduce(std::move(f),false);
        if (f.vars.empty()) {
            if (f.phase) throw Contradiction{};
            return;
        }
        int v = f.vars.back();
        trail.push_back(v);
        pivot[v] = std::move(f);
    }
    void undo(size_t size) {
        while (trail.size() > size) {
            pivot[trail.back()] = {};
            trail.pop_back();
        }
    }
};

// Gate-lifted XOR. For signed literals u=a&b, v=(!a)&(!b), z=(!u)&(!v),
// z equals a XOR b. Both inner variables have unique extensions. Require
// the full three definitions and prove that the private variables have no
// other occurrences. The root and source literals may have arbitrary fanout.
struct AndGate {
    int a, b;
    std::array<unsigned,3> clauses;
};

struct Gates {
    std::vector<bool> used;
    unsigned removed=0;
    explicit Gates(const Clauses& clauses) : used(clauses.size()) {}
    void lift(unsigned n,const Clauses& clauses,Basis& gf) {
        size_t bins=0,triples=0;
        for (const auto& c:clauses) {
            bins+=(c.size()==2);
            triples+=(c.size()==3);
        }
        if (bins<6 || triples<3 || bins+triples>80000) return;
        std::map<std::pair<int,int>,unsigned> idx;
        std::vector<unsigned> freq(n+1);
        auto key=[](int x,int y){return std::pair{std::min(x,y),std::max(x,y)};};
        for (unsigned j=0;j<clauses.size();++j) {
            const auto& c=clauses[j];
            gf.budget.charge(c.size()+1);
            for (int x:c) {
                require(x && x>=-int(n) && x<=int(n));
                ++freq[std::abs(x)];
            }
            if (c.size()==2) idx.emplace(key(c[0],c[1]),j);
        }
        // Multiple equations may share an output literal. Keep every
        // root, even though a private input needs only one witness.
        std::map<int,AndGate> defs;
        std::vector<std::pair<int,AndGate>> roots;
        for (unsigned j=0;j<clauses.size();++j) {
            const auto& c=clauses[j];
            if (c.size()!=3) continue;
            gf.budget.charge(6);
            for (int i=0;i<3;++i) {
                int z=c[i],a=-c[(i+1)%3],b=-c[(i+2)%3];
                auto u=idx.find(key(-z,a)),v=idx.find(key(-z,b));
                if (u==idx.end() || v==idx.end()) continue;
                roots.emplace_back(z,AndGate{a,b,{j,u->second,v->second}});
                defs.emplace(roots.back());
            }
        }
        for (const auto& [z,g]:roots) {
            gf.budget.charge(6);
            int u=-g.a,v=-g.b;
            if (freq[std::abs(u)]!=5 || freq[std::abs(v)]!=5 ||
                    !defs.contains(u) || !defs.contains(v)) continue;
            const auto& p=defs.at(u);
            const auto& q=defs.at(v);
            if (key(p.a,p.b)!=key(-q.a,-q.b)) continue;
            std::array<int,5> vars={std::abs(p.a),std::abs(p.b),std::abs(z),std::abs(u),std::abs(v)};
            std::sort(vars.begin(),vars.end());
            if (std::adjacent_find(vars.begin(),vars.end())!=vars.end()) continue;
            std::array<unsigned,9> ids;
            std::copy(g.clauses.begin(),g.clauses.end(),ids.begin());
            std::copy(p.clauses.begin(),p.clauses.end(),ids.begin()+3);
            std::copy(q.clauses.begin(),q.clauses.end(),ids.begin()+6);
            std::sort(ids.begin(),ids.end());
            if (std::adjacent_find(ids.begin(),ids.end())!=ids.end() ||
                std::any_of(ids.begin(),ids.end(),[&](unsigned i){return used[i];})) continue;
            for (unsigned i:ids) used[i]=true;
            Vars row{std::abs(z),std::abs(p.a),std::abs(p.b)};
            std::sort(row.begin(),row.end());
            gf.add({std::move(row),bool((p.a<0)^(p.b<0)^(z<0))});
            removed+=2;
        }
    }
};

// Look for a common clause C hidden by DIFFERENT guard literals on each
// forbidden word. If falsifying C leaves conflicting units or a chain of
// binary implications ending in a conflict, the original formula entails
// C. Every participating C | guards may then be replaced by C. This keeps
// the full solution set, even when guards have fanout or become unused.
struct Vivifier {
    struct Unit {
        uint64_t key;
        unsigned id;
        int guard;
    };
    struct Part { unsigned id; int a,b; };
    using Proof = std::vector<Part>;
    Budget& budget;
    const Clauses& clauses;

    // Fingerprints only shortlist repeated candidates. Check equality of
    // the complete signed literal vectors before any proof.
    static uint64_t hash(int x) {
        uint64_t h=uint32_t(x)+0x9e3779b97f4a7c15ULL;
        h=(h^(h>>30))*0xbf58476d1ce4e5b9ULL;
        h=(h^(h>>27))*0x94d049bb133111ebULL;
        return h^(h>>31);
    }

    bool conflict(const Proof& ps) {
        // Only local implications under the common assumption !C.
        // Tails have width one or two. Stop on the first contradiction.
        std::array<int,32> trail;
        unsigned size=0;
        auto put=[&](int x){
            for (unsigned j=0;j<size;++j) {
                if (trail[j]==x) return true;
                if (trail[j]==-x) return false;
            }
            // Each unit and each binary can enqueue at most one literal.
            require(size<trail.size());
            trail[size++]=x;
            return true;
        };
        for (auto p:ps) if (!p.b && !put(p.a)) return true;
        for (unsigned j=0;j<size;++j) {
            budget.charge(ps.size());
            for (auto p:ps) if (p.b) {
                if (p.a==-trail[j] && !put(p.b)) return true;
                if (p.b==-trail[j] && !put(p.a)) return true;
            }
        }
        return false;
    }

    unsigned run(Clauses& out) {
        std::vector<Unit> units;
        size_t pairs=0;
        for (unsigned j=0;j<clauses.size();++j) {
            const auto& c=clauses[j];
            if (c.size()<2 || c.size()>10) continue;
            pairs+=c.size()*(c.size()-1)/2;
            if (pairs>480000) return 0;
            uint64_t h=0;
            for (int x:c) h^=hash(x);
            for (int x:c) units.push_back({h^hash(x),j,x});
        }
        budget.charge(16*units.size()+1);
        std::sort(units.begin(),units.end(),[](auto u,auto v){return u.key<v.key;});
        std::map<Vars,Proof> candidates;
        for (size_t j=0;j<units.size();++j) {
            auto [key,id,x]=units[j];
            if ((!j || key!=units[j-1].key) && (j+1==units.size() || key!=units[j+1].key))
                continue;
            budget.charge(clauses[id].size());
            Vars c=clauses[id];
            std::erase(c,x);
            candidates[std::move(c)].push_back({id,x,0});
        }
        if (candidates.empty()) return 0;
        Vars core;
        for (unsigned j=0;j<clauses.size();++j) {
            const auto& c=clauses[j];
            if (c.size()<3 || c.size()>10) continue;
            budget.charge(c.size()*c.size()*c.size());
            for (int a:c) for (int b:c) if (a<b) {
                core.clear();
                for (int x:c) if (x!=a && x!=b) core.push_back(x);
                auto it=candidates.find(core);
                if (it!=candidates.end() && it->second.size()<=32)
                    it->second.push_back({j,a,b});
            }
        }
        unsigned cuts=0;
        for (const auto& [c,ps]:candidates) {
            budget.charge(ps.size()+1);
            if (ps.size()>32 || !conflict(ps)) continue;
            for (auto p:ps) if (c.size()<out[p.id].size()) {
                out[p.id]=c;
                ++cuts;
            }
        }
        return cuts;
    }
};

struct Engine {
    Budget budget;
    Basis gf;
    unsigned equations = 0, nonlinear = 0, hidden = 0, hulls = 0, cuts = 0;
    uint64_t nodes = 0;
    explicit Engine(unsigned nv, Deadline end) : budget{end}, gf(nv,budget) {}

    // A clause forbids one point of its exact scope. A proper affine hull
    // contains at most half the cube, so enumerating a candidate scope costs
    // at most twice its number of distinct input clauses (width <= 16).
    void extract_table(const Vars& scope,std::vector<unsigned>& forbidden) {
        const unsigned width=unsigned(scope.size()), limit=1u<<width;
        if (forbidden.size()<limit/2) return;
        if (forbidden.size()==limit) throw Contradiction{};
        const auto parity=[](unsigned w){return std::popcount(w)%2;};
        const int p=parity(forbidden.front());
        if (forbidden.size()==limit/2 && std::all_of(forbidden.begin(),forbidden.end(),
                [&](unsigned w){return parity(w)==p;})) {
            equations+=width>1;
            gf.add({scope,!p});
            forbidden.clear();
            return;
        }

        // Span all differences from one allowed point. Echelon reduction
        // is a linear map R with this span as kernel: R(x) == R(origin)
        // describes the hull, even for multiple XORs on proper subscopes.
        std::array<unsigned,16> rows{};
        auto reduce=[&](unsigned x) {
            for (unsigned i=width;i-- > 0;)
                if (x & (1u<<i)) x^=rows[i];
            return x;
        };
        unsigned origin=limit, rank=0;
        auto it=forbidden.begin();
        for (unsigned x=0;x<limit;++x) {
            budget.charge(width);
            if (it!=forbidden.end() && *it==x) {++it;continue;}
            if (origin==limit) origin=x;
            if (unsigned d=reduce(x^origin)) {
                rows[std::bit_width(d)-1]=d;
                if (++rank==width) return;
            }
        }
        ++hulls;
        const unsigned rhs=reduce(origin);
        std::array<unsigned,16> columns{};
        for (unsigned j=0;j<width;++j) columns[j]=reduce(1u<<(width-1-j));
        for (unsigned i=0;i<width;++i) if (!rows[i]) {
            Vars vars;
            for (unsigned j=0;j<width;++j)
                if (columns[j] & (1u<<i)) vars.push_back(scope[j]);
            gf.add({std::move(vars),bool(rhs & (1u<<i))});
            ++equations;
        }
        // Only points outside the hull are already forbidden by these rows.
        std::erase_if(forbidden,[&](unsigned x){
            budget.charge(width);
            return reduce(x)!=rhs;
        });
    }

    Clauses tables(unsigned nv,const Clauses& clauses,const std::vector<bool>& used) {
        std::map<Vars,std::vector<unsigned>> groups;
        Clauses rest;
        for (unsigned j=0;j<clauses.size();++j) {
            if (!used.empty() && used[j]) continue;
            const auto& cl=clauses[j];
            budget.charge(cl.size()+1);
            require(!cl.empty());
            for (int x : cl) require(x && x>=-int(nv) && x<=int(nv));
            if (cl.size()>16) {rest.push_back(cl);continue;}
            Vars sorted = cl;
            std::sort(sorted.begin(),sorted.end(),[](int a,int b){return std::abs(a)<std::abs(b);});
            unsigned tuple = 0;
            int prev = 0;
            for (int& x : sorted) {
                tuple = (tuple<<1) | unsigned(x<0);
                x = std::abs(x);
                require(x!=prev);
                prev=x;
            }
            groups[sorted].push_back(tuple);
        }
        for (auto& [scope,words] : groups) {
            budget.charge(words.size()+1);
            std::sort(words.begin(),words.end());
            words.erase(std::unique(words.begin(),words.end()),words.end());
            extract_table(scope,words);
            for (auto bits : words) {
                Vars cl;
                for (int x : scope) {
                    cl.push_back(bits & (1u<<(scope.size()-1)) ? -x:x);
                    bits <<= 1;
                }
                rest.push_back(std::move(cl));
            }
        }
        return rest;
    }

    Formula extract(unsigned nv,const Clauses& clauses) {
        Gates gates(clauses);
        gates.lift(nv,clauses,gf);
        hidden=gates.removed;
        equations=hidden/2;
        Clauses rest=tables(nv,clauses,gates.used);
        if (rest.size()>=2 && rest.size()<=32768) {
            Clauses shorter=rest;
            cuts=Vivifier{budget,rest}.run(shorter);
            if (cuts) rest=tables(nv,shorter,{});
        }
        require(equations>0);
        nonlinear=unsigned(rest.size());
        require(rest.size()<=32768);
        Formula out;
        for (const auto& c : rest) {
            budget.charge(c.size()+1);
            auto& clause = out.emplace_back();
            clause.reserve(c.size());
            for (int x : c) clause.push_back({{std::abs(x)},x<0});
        }
        return out;
    }

    // Reduce a residual disjunction. Constants, repeated forms and complements
    // are exact even when variables are affine functions of many free bits.
    bool simplify(const Clause& in,Clause& out) {
        for (const Form& x : in) {
            budget.charge(x.vars.size()+1);
            Form reduced=gf.reduce(x,true);
            if (!reduced.vars.empty()) out.push_back(std::move(reduced));
            else if (reduced.phase) return true;
        }
        std::sort(out.begin(),out.end());
        out.erase(std::unique(out.begin(),out.end()),out.end());
        for (size_t j=1;j<out.size();++j)
            if (out[j-1].vars==out[j].vars) return true;
        return false;
    }

    mpz_class count(const Formula& in,unsigned dimensions,unsigned depth=0) {
        const size_t entry=gf.trail.size();
        mpz_class ans=0;
        try { ans=visit(in,dimensions,depth); }
        catch (const Contradiction&) { ans=0; }
        gf.undo(entry);
        return ans;
    }

    mpz_class visit(const Formula& in,unsigned dimensions,unsigned depth) {
        budget.charge(1+in.size());
        require(++nodes<=150000 && depth<=60);
        Formula residual;
        const Formula* current=&in;
        for (;;) {
            size_t before=gf.trail.size();
            Formula next;
            for (const auto& c : *current) {
                Clause out;
                if (simplify(c,out)) continue;
                if (out.empty()) return 0;
                if (out.size()==1) {
                    out[0].phase ^= true;
                    gf.add(std::move(out[0]));
                } else next.push_back(std::move(out));
            }
            residual.swap(next);
            current=&residual;
            const size_t added=gf.trail.size()-before;
            require(added<=dimensions);
            dimensions-=unsigned(added);
            if (!added) break;
        }
        if (residual.empty()) return mpz_class(1)<<dimensions;

        // Separate disconnected residuals after elimination. All remaining
        // variables are free coordinates in the current solution space.
        std::map<int,int> parent;
        auto root=[&](int v) {
            int r=v;
            while (parent.at(r)!=r) r=parent.at(r);
            while (v!=r) {int w=parent.at(v);parent[v]=r;v=w;}
            return r;
        };
        size_t volume=0;
        for (const auto& cl : residual) {
            int seed=cl.front().vars.front();
            for (const auto& f : cl) {
                volume+=f.vars.size();
                budget.charge(f.vars.size()*2);
                for (int v : f.vars) {
                    parent.emplace(v,v);
                    if (v!=seed) parent[root(v)]=root(seed);
                }
            }
        }
        require(parent.size()<=dimensions && volume<=262144);
        std::map<int,unsigned> sizes;
        for (auto [v,_] : parent) ++sizes[root(v)];
        if (sizes.size()>1) {
            std::map<int,Formula> pieces;
            for (auto& cl : residual) {
                int id=root(cl.front().vars.front());
                pieces[id].push_back(std::move(cl));
            }
            mpz_class result=mpz_class(1)<<(dimensions-parent.size());
            for (const auto& [id,p] : pieces) {
                result*=count(p,sizes.at(id),depth+1);
                if (result==0) break;
            }
            return result;
        }
        // A clause's failure is an affine subspace. Subtract its intersection
        // with the remaining constraints when there are few such clauses.
        require(dimensions>0);
        if (residual.size()<=14) {
            auto last=std::move(residual.back());
            residual.pop_back();
            mpz_class all=count(residual,dimensions,depth+1);
            if (all==0) return 0;
            size_t before=gf.trail.size();
            try { for (auto& x : last) gf.add(std::move(x)); }
            catch (const Contradiction&) { return all; }
            size_t used=gf.trail.size()-before;
            require(used && used<=dimensions);
            return all-count(residual,dimensions-unsigned(used),depth+1);
        }
        // Larger remainders: condition on one frequently occurring affine
        // form. Both values are possible and remove precisely one dimension.
        require(parent.size()<=96 && residual.size()<=2048 && volume<=16384);
        std::map<Vars,size_t> freq;
        Vars best;
        size_t score=0;
        for (const auto& cl : residual) for (const auto& f : cl) {
            auto s=(freq[f.vars]+=1+32/cl.size());
            if (s>score) {score=s;best=f.vars;}
        }
        auto before=gf.trail.size();
        gf.add({best,false});
        mpz_class total=count(residual,dimensions-1,depth+1);
        gf.undo(before);
        gf.add({best,true});
        total+=count(residual,dimensions-1,depth+1);
        return total;
    }
};
}

std::optional<AffineImage> affine_image(unsigned n,const Clauses& clauses,
        const std::vector<bool>& show,Deadline end) try {
    if (!n || n>65536 || clauses.empty() || clauses.size()>160000 ||
        show.size()!=n || std::chrono::steady_clock::now()>=end) return {};
    // Put every hidden index above every visible index. The highest
    // pivot convention of Basis then eliminates hidden variables first,
    // even if the equations arrive out of order.
    std::vector<unsigned> perm(n+1);
    unsigned count=0;
    for (unsigned i=1;i<=n;++i) if (show[i-1]) perm[i]=++count;
    const unsigned visible=count;
    Clauses renamed;
    if (visible<n) {
        for (unsigned i=1;i<=n;++i) if (!show[i-1]) perm[i]=++count;
        renamed=clauses;
        for (auto& row:renamed) for (int& x:row) {
            require(x && x>=-int(n) && x<=int(n));
            x=x>0?int(perm[x]):-int(perm[-x]);
        }
    }
    Engine e(n,end);
    // Never discard private gate variables here. They can carry prices.
    if (!e.tables(n,visible==n?clauses:renamed,{}).empty()) return {};
    AffineImage image;
    std::vector<unsigned> axis(visible+1);
    for (unsigned i=1;i<=visible;++i)
        if (e.gf.pivot[i].vars.empty()) axis[i]=image.rank++;
    image.support.resize(n);
    image.offset.resize(n);
    size_t volume=0;
    for (unsigned i=0;i<n;++i) if (show[i]) {
        e.budget.charge();
        auto f=e.gf.reduce({{int(perm[i+1])},false},true);
        image.offset[i]=f.phase;
        require((volume+=f.vars.size())<=1200000);
        for (auto v:f.vars) {
            require(v>0 && unsigned(v)<=visible && e.gf.pivot[v].vars.empty());
            image.support[i].push_back(axis[v]);
        }
    }
    return image;
} catch (const Contradiction&) {
    AffineImage image;
    image.inconsistent=true;
    return image;
} catch (const Stop&) {
    return {};
} catch (const std::bad_alloc&) {
    return {};
}

Result affine(unsigned nv,const Clauses& clauses,Deadline end,std::string& detail) {
    detail.clear();
    if (!nv || nv>100000 || clauses.empty() || clauses.size()>160000 ||
        std::chrono::steady_clock::now()>=end) return {};
    try {
        size_t literals=0;
        for (const auto& c : clauses) if ((literals+=c.size())>1000000) return {};
        Engine e(nv,end);
        Formula f=e.extract(nv,clauses);
        detail="xor="+std::to_string(e.equations)+" rank="+std::to_string(e.gf.trail.size())
             +" residual="+std::to_string(e.nonlinear)+" aux="+std::to_string(e.hidden);
        if (e.cuts) detail+=" vivified="+std::to_string(e.cuts);
        if (e.hulls) detail+=" hulls="+std::to_string(e.hulls);
        require(e.hidden+e.gf.trail.size()<=nv);
        auto answer=e.count(f,nv-e.hidden-unsigned(e.gf.trail.size()));
        detail+=" nodes="+std::to_string(e.nodes);
        return answer;
    } catch (const Contradiction&) {
        detail="inconsistent affine system";
        return mpz_class(0);
    } catch (const Stop&) {
        if (!detail.empty()) detail+=" budget";
    } catch (const std::bad_alloc&) {}
    return {};
}
} // namespace Structural
