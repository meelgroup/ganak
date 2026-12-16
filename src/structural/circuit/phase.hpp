// SPDX-License-Identifier: MIT
#pragma once
#include "projected.hpp"
#include "../elimination.hpp"
#include "../bit_sets.hpp"
#include <type_traits>

namespace Structural::circuit::phase {
using Scalar=elimination::Gaussian;
using Prices=elimination::Prices<Scalar>;
using Pair=std::array<Scalar,2>;
using Coefficient=std::array<long,2>;
using Rows=std::vector<Word>;
using Mask=Word;
inline constexpr Word one=Word(1)<<63;
inline int bit(Word a) { return std::popcount(a)&1; }
inline Word pivot(Word x) { return x&(-x); }

using Wide=bits::Set<8>;
using WideRows=std::vector<Wide>;
inline constexpr int constant=511;
inline Wide& operator^=(Wide& a,const Wide& b) {
    for (unsigned j=0;j<a.data.size();++j) a.data[j]^=b.data[j];
    return a;
}
inline Wide operator^(Wide a,const Wide& b) {return a^=b;}
inline int first(Word x) {return std::countr_zero(x);}
inline int first(const Wide& x) {return x.first();}
template<class M> inline M axis(int j) {
    if constexpr (std::is_same_v<M,Word>) return Word(1)<<j;
    else { M x; x.add(j); return x; }
}
template<class M> inline int take(M& x) {
    int j=first(x);
    x^=axis<M>(j);
    return j;
}

// Keep a reduced row basis. For augmented rows the last coordinate can
// stand for the constant one. In that case a lone constant is a conflict.
template<class M>
struct Reduced {
    std::vector<M> rows;
    M reduce(M x) const {
        for (auto& r:rows) if (x&axis<M>(first(r))) x^=r;
        return x;
    }
    void add(M x) {
        x=reduce(x);
        if (!x) return;
        auto p=axis<M>(first(x));
        for (auto& r:rows) if (r&p) r^=x;
        auto it=std::lower_bound(rows.begin(),rows.end(),first(p),
                                 [](const M& r,int b){return first(r)<b;});
        rows.insert(it,x);
    }
    M representative(unsigned selector) const {
        M x{};
        for (;selector;selector&=selector-1)
            x^=axis<M>(first(rows[std::countr_zero(selector)]));
        return x;
    }
};
using Basis=Reduced<Word>;
using FullBasis=Reduced<Wide>;
using Coefficients=std::array<unsigned,64>;

// Finite differences on a complete binary table. All mixed coefficients
// of degree two must be even. All higher coefficients must vanish.
inline bool quadratic(Coefficients& coeff,unsigned k) {
    for (unsigned j=0;j<k;++j)
        for (unsigned i=0;i<(1u<<k);++i) if ((i>>j)&1)
            coeff[i]=(coeff[i]-coeff[i^(1u<<j)])&3;
    for (unsigned i=1;i<(1u<<k);++i) if (coeff[i] && std::popcount(i)>1) {
        if (std::popcount(i)>2 || coeff[i]!=2) return false;
    }
    return true;
}

// q(x) = c + sum_j (lo_j+2 hi_j) x_j + 2 sum_{j<k} A_{jk} x_j x_k mod 4.
template<class M,unsigned N>
struct Polynomial {
    M lo{},hi{};
    unsigned c=0;
    std::array<M,N> a{};
    void linear(M mask,unsigned k) {
        if (k&2) hi^=mask;
        if (k&1) {
            hi^=mask&lo;
            lo^=mask;
            // parity(x) = sum x_j - 2 sum x_j x_k (mod 4).
            for (auto q=mask;q;) {
                int j=take(q);
                a[j]^=mask^axis<M>(j);
            }
        }
    }
    void product(M x,M y) {
        hi^=x&y;
        for (auto q=x;q;) a[take(q)]^=y;
        for (auto q=y;q;) a[take(q)]^=x;
    }
    template<class Row>
    void compose(const Coefficients& coeff,unsigned k,Row row) {
        c+=coeff[0];
        for (unsigned i=1;i<(1u<<k);++i) if (coeff[i]) {
            unsigned j=std::countr_zero(i);
            if (i==(1u<<j)) linear(row(j),coeff[i]);
            else product(row(j),row(std::countr_zero(i&(i-1))));
        }
    }
    void add(const Polynomial& b) {
        c+=b.c;
        hi^=b.hi^(lo&b.lo);
        lo^=b.lo;
        for (unsigned j=0;j<a.size();++j) a[j]^=b.a[j];
    }

    // Eliminate one odd linear coefficient using
    // sum_x i^(kx+2xL) = (1+i^k) i^(-kL). Remaining even coefficients
    // allow pairs to be eliminated by the binary Fourier identity. If
    // x has only retained neighbours, it enforces a parity constraint.
    template<class Pin>
    bool reduce(M live,M keep,Pin pin,unsigned& power,bool& odd) {
        while (lo&live) {
            int j=first(lo&live);
            live^=axis<M>(j);
            bool neg=bool(hi&axis<M>(j));
            c+=unsigned(odd)-unsigned(neg);
            power+=odd;
            odd=!odd;
            linear(a[j]&(live|keep),neg?1:3);
        }
        while (live) {
            int j=take(live);
            bool x=bool(hi&axis<M>(j));
            ++power;
            if (!(a[j]&live)) {
                if (!pin(a[j]&keep,x)) return false;
                continue;
            }
            int k=first(a[j]&live);
            live^=axis<M>(k);
            M u=a[j]&(live|keep),v=a[k]&(live|keep);
            bool y=bool(hi&axis<M>(k));
            product(u,v);
            if (x) hi^=v;
            if (y) hi^=u;
            if (x && y) c+=2;
        }
        return true;
    }
    void accumulate(M live,Coefficient& out) {
        unsigned power=0;
        bool odd=false;
        if (!reduce(live,M{},[](M,bool x){return !x;},power,odd)) return;
        long s=1L<<power;
        out[c&1]+=c&2?-s:s;
        if (odd) out[(c+1)&1]+=(c+1)&2?-s:s;
    }
};
using Quadratic=Polynomial<Mask,64>;
using FullPhase=Polynomial<Wide,512>;

struct Term {
    Quadratic phase;
    unsigned key=0;
    void add(const Term& b) {
        key+=b.key;
        phase.add(b.phase);
    }
    void advance(const Term& old,const Term& next) {
        key+=next.key-old.key;
        phase.c+=next.phase.c-old.phase.c;
        auto delta=old.phase.lo^next.phase.lo;
        phase.hi^=old.phase.hi^next.phase.hi^((phase.lo^old.phase.lo)&delta);
        phase.lo^=delta;
        for (unsigned j=0;j<phase.a.size();++j)
            phase.a[j]^=old.phase.a[j]^next.phase.a[j];
    }
};

struct Local {
    Rows forms;
    std::vector<unsigned> phase;
    int group=-1;
    Word high=0;
};

struct Class {
    Pair price;
    unsigned count=0,stride=0;
    std::vector<Scalar> powers;
};

struct Sum {
    const functional::Net& net;
    const functional::Part& part;
    const Prices& prices;
    Basis outer;
    Quadratic base;
    unsigned rank=0;
    WideRows affine;
    Wide free;
    Rows coordinates;
    std::vector<bool> known;
    std::vector<Local> locals;
    std::vector<Class> classes;
    std::map<std::array<mpz_class,4>,int> index;
    Scalar multiplier{1};
    unsigned m=0,d=0;
    std::vector<Coefficient> hist;
    std::map<Rows,std::vector<Term>> transitions;

    Sum(const functional::Net& n,const functional::Part& p,const Prices& w)
        : net(n),part(p),prices(w),affine(n.gates.size()),known(n.gates.size()) {}

    bool forms() {
        const auto n=unsigned(part.sources.size());
        need(sizeof(long)>=8 && n && n<=constant);
        for (unsigned i=0;i<n;++i) {
            int v=part.sources[i];
            affine[v].add(i);
            known[v]=true;
        }
        for (int v:part.gates) {
            const auto& g=net.gates[v];
            bool ok=true;
            Wide x;
            if (g.table&1) x.add(constant);
            Word table=x?~Word(0):0;
            for (unsigned j=0;j<g.inputs.size();++j) {
                if (((g.table>>(1u<<j))^g.table)&1) {
                    int u=g.inputs[j];
                    ok&=known[u];
                    table^=truth::variable(j);
                    x^=affine[u];
                }
            }
            known[v]=ok && g.table==(table&truth::valid(unsigned(g.inputs.size())));
            affine[v]=x;
        }
        FullBasis pins;
        for (int x:part.pins) {
            net.budget.add(n);
            need(known[std::abs(x)]);
            Wide row=affine[std::abs(x)];
            if (x>0) row^=axis<Wide>(constant);
            pins.add(row);
        }
        if (!pins.rows.empty() && first(pins.rows.back())==constant) return false;
        for (unsigned j=0;j<n;++j) free.add(j);
        for (auto& r:pins.rows) free.erase(first(r));
        for (int v:part.sources) affine[v]=pins.reduce(affine[v]);
        for (int v:part.gates) if (known[v]) affine[v]=pins.reduce(affine[v]);
        return true;
    }

    // Equal nonzero Gaussian integers up to multiplication by i^k share
    // a canonical representative in the first quadrant.
    static unsigned normalize(Scalar& z) {
        need(z!=0);
        unsigned k=0;
        while (z.r<=0 || z.i<0) {
            z.r.swap(z.i);
            z.i=-z.i;
            ++k;
        }
        return k;
    }

    void factor(const Rows& basis,std::vector<Scalar> table) {
        Local f;
        f.forms=basis;
        for (auto& value:table) f.phase.push_back(normalize(value));
        auto same=std::find_if(table.begin(),table.end(),[&](const auto& z){return z!=table[0];});
        if (same==table.end()) {
            if (table[0]!=1) multiplier*=table[0];
        } else {
            Pair pair{table[0],*same};
            if (std::tie(pair[0].r,pair[0].i)>std::tie(pair[1].r,pair[1].i))
                std::swap(pair[0],pair[1]);
            for (unsigned i=0;i<table.size();++i) {
                if (table[i]==pair[1]) f.high|=Word(1)<<i;
                else need(table[i]==pair[0]);
            }
            std::array<mpz_class,4> key{pair[0].r,pair[0].i,pair[1].r,pair[1].i};
            auto [it,inserted]=index.try_emplace(key,int(classes.size()));
            if (inserted) classes.push_back({std::move(pair),0,0,{}});
            f.group=it->second;
            ++classes[f.group].count;

            // Intersect the preimages of all local translation stabilizers.
            // Their orthogonal complement gives the outer coordinates.
            V stable;
            for (unsigned t=0;t<table.size();++t) {
                bool ok=true;
                for (unsigned j=0;j<table.size();++j) if (table[j]!=table[j^t]) { ok=false;break; }
                if (ok) stable.push_back(t);
            }
            for (unsigned u=1;u<table.size();++u) {
                if (std::any_of(stable.begin(),stable.end(),[&](int t){return bit(t&u);})) continue;
                Word row=0;
                for (unsigned j=0;j<basis.size();++j) if ((u>>j)&1) row^=basis[j];
                outer.add(row);
            }
        }
        locals.push_back(std::move(f));
    }

    // First sum directions that no exceptional price can see. A price
    // whose table is a constant times i^q joins the global quadratic.
    // These eliminations can force further parities on the exceptional
    // coordinates, reducing both the subsequent inner and outer ranks.
    void collect() {
        struct Easy { WideRows vars; Coefficients coeff; };
        struct Hard { WideRows vars; std::vector<Scalar> table; };
        std::vector<Easy> easy;
        std::vector<Hard> hard;
        FullBasis span;
        auto classify=[&](const WideRows& rows,std::vector<Scalar> table) {
            Scalar unit;
            Coefficients coeff{};
            bool uniform=true;
            for (unsigned j=0;j<table.size();++j) {
                Scalar z=table[j];
                coeff[j]=normalize(z);
                if (!j) unit=z;
                else if (z!=unit) {uniform=false;break;}
            }
            if (uniform && quadratic(coeff,unsigned(rows.size()))) {
                if (unit!=1) multiplier*=unit;
                easy.push_back({rows,coeff});
            } else {
                for (auto& row:rows) span.add(row);
                hard.push_back({rows,std::move(table)});
            }
        };
        auto less=[](const WideRows& x,const WideRows& y) {
            return std::lexicographical_compare(x.begin(),x.end(),y.begin(),y.end(),
                         [](const Wide& a,const Wide& b){return a.data<b.data;});
        };
        std::map<WideRows,std::vector<Scalar>,decltype(less)> grouped(less);
        size_t cells=0;
        auto price=[&](int v) {
            const auto& w=prices[v-1];
            if (w[0]==w[1]) {
                if (w[0]!=1) multiplier*=w[0];
                return;
            }
            const auto& g=net.gates[v];
            WideRows inputs;
            if (known[v]) inputs.push_back(affine[v]);
            else for (int u:g.inputs) {
                need(known[u]);
                inputs.push_back(affine[u]);
            }
            FullBasis b;
            for (Wide x:inputs) { x.erase(constant); b.add(x); }
            unsigned size=1u<<b.rows.size();
            net.budget.add(size*(inputs.size()+1));
            cells+=size;
            need(cells<=250000);
            std::vector<Scalar> values;
            for (unsigned j=0;j<size;++j) {
                Wide assignment=b.representative(j);
                assignment.add(constant);
                unsigned k=0;
                for (unsigned i=0;i<inputs.size();++i) k|=((inputs[i]&assignment).size()&1)<<i;
                values.push_back(w[known[v]?k:(g.table>>k)&1]);
            }
            if (size<=2) classify(b.rows,std::move(values));
            else {
                auto [it,inserted]=grouped.try_emplace(b.rows,std::move(values));
                if (!inserted) for (unsigned j=0;j<size;++j) it->second[j]*=values[j];
            }
        };
        for (int v:part.sources) price(v);
        for (int v:part.observe) price(v);
        for (auto& [rows,values]:grouped) classify(rows,std::move(values));

        // Coordinates are indexed by their pivots. A pivot value in the
        // old basis is its new coordinate XOR the remaining nonpivots.
        Wide keep;
        for (auto& r:span.rows) keep.add(first(r));
        auto convert=[&](Wide q) {
            for (auto& r:span.rows) if (q.has(first(r))) {
                q^=r;
                q.add(first(r));
            }
            return q;
        };
        FullPhase phi;
        for (auto& term:easy) {
            for (auto& row:term.vars) row=convert(row);
            phi.compose(term.coeff,unsigned(term.vars.size()),[&](unsigned j){return term.vars[j];});
        }
        FullBasis forced;
        auto pin=[&](Wide row,bool rhs) {
            if (rhs) row.add(constant);
            forced.add(row);
            return forced.rows.empty() || first(forced.rows.back())!=constant;
        };
        unsigned power=0;
        bool odd=false;
        if (!phi.reduce(free-keep,keep,pin,power,odd)) {
            multiplier=0;
            return;
        }
        multiplier.r<<=power;
        multiplier.i<<=power;
        if (odd) multiplier*=Scalar(1,1);
        for (unsigned i=0;i<(phi.c&3);++i) multiplier*=Scalar(0,1);

        Wide remaining=keep;
        for (auto& row:forced.rows) remaining.erase(first(row));
        rank=unsigned(remaining.size());
        need(rank<=62);
        Rows subst(constant+1);
        unsigned next=0;
        for (auto q=remaining;q;) subst[take(q)]=Word(1)<<next++;
        subst[constant]=one;
        auto packed=[&](Wide row) {
            Word mask=0;
            while (row) mask^=subst[take(row)];
            return mask;
        };
        for (auto row:forced.rows) {
            int v=take(row);
            subst[v]=packed(row);
        }
        // Retain the residual phase as unary and binary local tables.
        for (auto q=keep;q;) {
            int i=take(q);
            const unsigned k=phi.lo.has(i)+2*phi.hi.has(i);
            unsigned a=bool(subst[i]&one);
            if (k) locals.push_back({{subst[i]&~one},{a*k,(1-a)*k}});
            for (auto edges=q&phi.a[i];edges;) {
                int j=take(edges);
                unsigned b=bool(subst[j]&one);
                Local f{{subst[i]&~one,subst[j]&~one},std::vector<unsigned>(4)};
                f.phase[3^a^(b<<1)]=2;
                locals.push_back(std::move(f));
            }
        }
        for (auto& term:hard) {
            Rows vars;
            Basis b;
            for (auto x:term.vars) {
                auto row=packed(convert(x));
                vars.push_back(row);
                b.add(row&~one);
            }
            std::vector<Scalar> values;
            for (unsigned i=0;i<(1u<<b.rows.size());++i) {
                Word x=b.representative(i)|one;
                unsigned k=0;
                for (unsigned j=0;j<vars.size();++j) k|=bit(vars[j]&x)<<j;
                values.push_back(term.table[k]);
            }
            factor(b.rows,std::move(values));
        }
        coordinates=outer.rows;
        m=unsigned(coordinates.size());
        Word active=(Word(1)<<rank)-1;
        for (auto x:outer.rows) active&=~pivot(x);
        d=std::popcount(active);
        need(m<=30 && m+d==rank);
        for (;active;active&=active-1) coordinates.push_back(pivot(active));
    }

    void prepare() {
        size_t states=1,bits=0;
        for (auto& g:classes) {
            g.stride=unsigned(states);
            states*=g.count+1;
            need(states<=8388608);
            bits+=size_t(g.count)*(g.count+1)*std::max(elimination::bits(g.price[0]),elimination::bits(g.price[1]));
            need(bits<=(1ull<<28));
        }
        hist.resize(states);
        for (auto& g:classes) {
            Scalar a=1,b=1;
            for (unsigned j=0;j<=g.count;++j) {
                if (!(j&31)) net.budget.check();
                g.powers.push_back(a);
                a*=g.price[1];
            }
            for (unsigned j=0;j<=g.count;++j) {
                g.powers[g.count-j]*=b;
                b*=g.price[0];
            }
        }
    }

    void map_local(const Local& f) {
        Rows inner,exterior,full;
        Basis inner_image,outer_image;
        for (Word x:f.forms) {
            Word y=0;
            for (unsigned j=0;j<coordinates.size();++j) if (x&pivot(coordinates[j])) {
                x^=coordinates[j];
                y|=Word(1)<<j;
            }
            need(!x);
            full.push_back(y);
            inner.push_back(y>>m);
            exterior.push_back(y&((Word(1)<<m)-1));
            outer_image.add(exterior.back());
        }
        // Combine global quadratic terms once. An outer bit flip
        // changes their restriction only by a sign and a linear form.
        Coefficients complete{};
        std::copy(f.phase.begin(),f.phase.end(),complete.begin());
        bool simple=quadratic(complete,unsigned(full.size()));
        if (simple) {
            base.compose(complete,unsigned(full.size()),[&](unsigned j){return full[j];});
            if (f.group<0) return;
        }
        for (unsigned i=0;i<d;++i) {
            Word col=0;
            for (unsigned j=0;j<inner.size();++j) col|=((inner[j]>>i)&1)<<j;
            inner_image.add(col);
        }
        const unsigned k=unsigned(inner_image.rows.size());
        const unsigned n=1u<<outer_image.rows.size();
        auto& table=transitions[outer_image.rows];
        if (table.empty()) table.resize(n);
        for (unsigned t=0;t<n;++t) {
            Word y=outer_image.representative(t);
            unsigned x=0;
            for (unsigned j=0;j<exterior.size();++j) x|=bit(y&exterior[j])<<j;
            if ((f.high>>x)&1) table[t].key+=classes[f.group].stride;
            std::array<unsigned,64> coeff{};
            for (unsigned i=0;i<(1u<<k);++i) {
                unsigned row=x;
                for (unsigned j=0;j<k;++j) if ((i>>j)&1) row^=unsigned(inner_image.rows[j]);
                need(!(((f.high>>row)^(f.high>>x))&1));
                coeff[i]=simple?0:f.phase[row];
            }
            need(quadratic(coeff,k));
            table[t].phase.compose(coeff,k,[&](unsigned j) {
                return Mask(inner[std::countr_zero(inner_image.rows[j])]);
            });
        }
    }

    void enumerate(Deadline extended={}) {
        struct Change { std::vector<Term>* table; unsigned* current; unsigned mask; };
        struct Step { unsigned axis; std::vector<Change> changes; };
        std::vector<Step> flips(m);
        for (unsigned j=0;j<m;++j) flips[j].axis=j;
        std::vector<unsigned> position(transitions.size());
        unsigned p=0;
        Term value;
        value.phase.c=base.c;
        value.phase.lo=base.lo>>m;
        value.phase.hi=base.hi>>m;
        for (unsigned j=0;j<d;++j) value.phase.a[j]=base.a[m+j]>>m;
        for (auto& [rows,table]:transitions) {
            value.add(table[0]);
            for (unsigned j=0;j<m;++j) {
                unsigned mask=0;
                for (unsigned i=0;i<rows.size();++i) mask|=((rows[i]>>j)&1)<<i;
                if (mask) flips[j].changes.push_back({&table,&position[p],mask});
            }
            ++p;
        }
        // In reflected Gray order frequent flips should touch few factors.
        std::stable_sort(flips.begin(),flips.end(),
                         [](auto& a,auto& b){return a.changes.size()<b.changes.size();});
        Mask live=(Mask(1)<<d)-1;
        Word point=0;
        using Clock=std::chrono::steady_clock;
        const auto start=Clock::now();
        constexpr unsigned pilot=1u<<20;
        for (unsigned i=0;i<(1u<<m);++i) {
            if (!(i&4095)) net.budget.check();
            // The maps, all finite differences and storage bounds have
            // been certified. Estimate the exact number of Gray changes
            // and quadratic row operations, then sample a full prefix.
            if (i==pilot && extended>net.budget.deadline) {
                Word work=(Word(1)<<m)*(d+1)*(d+1);
                for (unsigned j=0;j<m;++j)
                    work+=(Word(1)<<(m-1-j))*flips[j].changes.size()*64;
                auto projected=(Clock::now()-start)*(double(1u<<m)/pilot);
                if (work<=1500000000000ull && projected*1.35<extended-start)
                    net.budget.deadline=extended;
            }
            if (i) {
                const auto& step=flips[std::countr_zero(i)];
                auto j=step.axis;
                unsigned coeff=((base.lo>>j)&1)+2*((base.hi>>j)&1);
                value.phase.c+=((point>>j)&1?-coeff:coeff)+2*bit(base.a[j]&point);
                value.phase.hi^=base.a[j]>>m;
                point^=Word(1)<<j;
                for (auto& f:step.changes) {
                    auto& state=*f.current;
                    value.advance((*f.table)[state],(*f.table)[state^f.mask]);
                    state^=f.mask;
                }
            }
            auto q=value.phase;
            q.accumulate(live,hist[value.key]);
        }
    }
    Scalar evaluate(size_t depth,size_t offset) {
        if (!depth) {
            if (!(offset&4095)) net.budget.check();
            return {hist[offset][0],hist[offset][1]};
        }
        const auto& g=classes[depth-1];
        Scalar sum;
        for (unsigned i=0;i<=g.count;++i) {
            auto a=evaluate(depth-1,offset+size_t(g.stride)*i);
            if (a!=0) sum=sum+a*g.powers[i];
        }
        return sum;
    }
    // If pin elimination leaves a very small space, the remaining gate
    // prices need no phase restrictions. Evaluate their unique extensions.
    Scalar small() {
        need(free.size()<=10);
        Word all=(Word(1)<<free.size())-1;
        std::vector<bool> values(net.gates.size());
        Scalar sum;
        for (Word choice=all;;--choice) {
            net.budget.check();
            Wide x=axis<Wide>(constant);
            unsigned pos=0;
            for (auto q=free;q;) {
                int j=take(q);
                if ((choice>>pos++)&1) x.add(j);
            }
            Scalar term=1;
            for (unsigned j=0;j<part.sources.size();++j) {
                int v=part.sources[j];
                values[v]=(x&affine[v]).size()&1;
                term*=prices[v-1][values[v]];
            }
            for (int v:part.gates) {
                const auto& g=net.gates[v];
                unsigned k=0;
                for (unsigned j=0;j<g.inputs.size();++j)
                    k|=unsigned(values[g.inputs[j]])<<j;
                values[v]=(g.table>>k)&1;
            }
            for (int v:part.observe) term*=prices[v-1][values[v]];
            sum=sum+term;
            if (!choice) break;
        }
        return sum;
    }
    Scalar run(Deadline extended={}) {
        if (!forms()) return 0;
        if (free.size()<=10) return small();
        collect();
        if (multiplier==0) return 0;
        prepare();
        for (auto& f:locals) map_local(f);
        enumerate(extended);
        return multiplier*evaluate(classes.size(),0);
    }
};
} // namespace Structural::circuit::phase
