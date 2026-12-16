// SPDX-License-Identifier: MIT
#pragma once
#include "projected.hpp"
#include "../elimination.hpp"
#include <bitset>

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

// Keep a reduced row basis. The last coordinate may be a constant.
struct Basis {
    Rows rows;
    Word reduce(Word x) const {
        for (auto r:rows) if (x&pivot(r)) x^=r;
        return x;
    }
    void add(Word x) {
        x=reduce(x);
        if (!x) return;
        auto p=pivot(x);
        for (auto& r:rows) if (r&p) r^=x;
        auto it=std::lower_bound(rows.begin(),rows.end(),p,[](Word r,Word b){return pivot(r)<b;});
        rows.insert(it,x);
    }
    // A representative in which only pivot coordinates are nonzero.
    Word representative(unsigned selector) const {
        Word x=0;
        for (;selector;selector&=selector-1) x|=pivot(rows[std::countr_zero(selector)]);
        return x;
    }
};

// q(x) = c + sum_j (lo_j+2 hi_j) x_j + 2 sum_{j<k} A_{jk} x_j x_k mod 4.
struct Quadratic {
    Mask lo=0,hi=0,c=0;
    std::array<Mask,64> a{};
    void linear(Mask mask,unsigned k) {
        if (k&2) hi^=mask;
        if (k&1) {
            hi^=mask&lo;
            lo^=mask;
            // parity(x) = sum x_j - 2 sum x_j x_k (mod 4).
            for (auto q=mask;q;q&=q-1) a[std::countr_zero(q)]^=mask^Mask(pivot(q));
        }
    }
    void product(Mask x,Mask y) {
        hi^=x&y;
        for (auto q=x;q;q&=q-1) a[std::countr_zero(q)]^=y;
        for (auto q=y;q;q&=q-1) a[std::countr_zero(q)]^=x;
    }
    void add(const Quadratic& b) {
        c+=b.c;
        hi^=b.hi^(lo&b.lo);
        lo^=b.lo;
        for (unsigned j=0;j<a.size();++j) a[j]^=b.a[j];
    }
    void subtract(const Quadratic& b) {
        add(b);
        c-=2*b.c;
        hi^=b.lo;
    }

    // Eliminate one odd linear coefficient using
    // sum_x i^(kx+2xL) = (1+i^k) i^(-kL). Remaining even coefficients
    // allow pairs to be eliminated by the binary Fourier identity.
    void accumulate(Mask live,Coefficient& out) {
        unsigned power=0;
        bool odd=false;
        while (lo&live) {
            int j=std::countr_zero(lo&live);
            live^=Mask(1)<<j;
            bool neg=(hi>>j)&1;
            c+=unsigned(odd)-unsigned(neg);
            power+=odd;
            odd=!odd;
            linear(a[j]&live,neg?1:3);
        }
        while (live) {
            int j=std::countr_zero(live);
            live&=live-1;
            bool x=(hi>>j)&1;
            Mask u=a[j]&live;
            ++power;
            if (!u) {
                if (x) return;
                continue;
            }
            int k=std::countr_zero(u);
            live^=Mask(1)<<k;
            u&=u-1;
            Mask v=a[k]&live;
            bool y=(hi>>k)&1;
            product(u,v);
            if (x) hi^=v;
            if (y) hi^=u;
            if (x && y) c+=2;
        }
        long s=1L<<power;
        out[c&1]+=c&2?-s:s;
        if (odd) out[(c+1)&1]+=(c+1)&2?-s:s;
    }
};

struct Term {
    Quadratic phase;
    unsigned key=0;
    void add(const Term& b) {
        key+=b.key;
        phase.add(b.phase);
    }
    void subtract(const Term& b) {
        key-=b.key;
        phase.subtract(b.phase);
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
    unsigned rank=0;
    Rows affine,coordinates;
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
        constexpr unsigned constant=255;
        const auto n=unsigned(part.sources.size());
        need(sizeof(long)>=8 && n && n<=constant);
        using Wide=std::bitset<constant+1>;
        std::vector<Wide> raw(net.gates.size()),rows;
        for (unsigned i=0;i<n;++i) {
            int v=part.sources[i];
            raw[v].set(i);
            known[v]=true;
        }
        for (int v:part.gates) {
            const auto& g=net.gates[v];
            bool ok=true;
            Wide x;
            x[constant]=g.table&1;
            Word table=x[constant]?~Word(0):0;
            for (unsigned j=0;j<g.inputs.size();++j) {
                if (((g.table>>(1u<<j))^g.table)&1) {
                    int u=g.inputs[j];
                    ok&=known[u];
                    table^=truth::variable(j);
                    x^=raw[u];
                }
            }
            known[v]=ok && g.table==(table&truth::valid(unsigned(g.inputs.size())));
            raw[v]=x;
        }
        // Eliminate pins before packing coordinates. More raw sources
        // can be handled whenever the free subspace fits one word.
        need(size_t(n)*part.pins.size()<=16000000);
        for (int x:part.pins) {
            need(known[std::abs(x)]);
            rows.push_back(raw[std::abs(x)]);
            if (x>0) rows.back().flip(constant);
        }
        std::vector<unsigned> pivot_col,free;
        for (unsigned j=0;j<n;++j) {
            net.budget.add(rows.size()+1);
            size_t k=pivot_col.size(),i=k;
            while (i<rows.size() && !rows[i][j]) ++i;
            if (i==rows.size()) {
                free.push_back(j);
                continue;
            }
            std::swap(rows[i],rows[k]);
            for (size_t t=0;t<rows.size();++t)
                if (t!=k && rows[t][j]) rows[t]^=rows[k];
            pivot_col.push_back(j);
        }
        for (size_t i=pivot_col.size();i<rows.size();++i)
            if (rows[i][constant]) return false;
        rank=unsigned(free.size());
        need(rank<=62);
        auto compress=[&](const Wide& x) {
            Word result=x[constant]?one:0;
            for (unsigned j=0;j<rank;++j) if (x[free[j]]) result|=Word(1)<<j;
            return result;
        };
        Rows replacement;
        for (unsigned j=0;j<pivot_col.size();++j) replacement.push_back(compress(rows[j]));
        auto store=[&](int v) {
            Word x=compress(raw[v]);
            for (unsigned j=0;j<pivot_col.size();++j)
                if (raw[v][pivot_col[j]]) x^=replacement[j];
            affine[v]=x;
        };
        for (int v:part.sources) store(v);
        for (int v:part.gates) if (known[v]) store(v);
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

    // A nonlinear sink is still a small table of linear forms. Combine
    // prices on the same local span before testing their common symmetry.
    void collect() {
        std::map<Rows,std::vector<Scalar>> grouped;
        size_t cells=0;
        auto price=[&](int v) {
            const auto& w=prices[v-1];
            if (w[0]==w[1]) {
                if (w[0]!=1) multiplier*=w[0];
                return;
            }
            const auto& g=net.gates[v];
            Rows inputs;
            if (known[v]) inputs.push_back(affine[v]);
            else for (int u:g.inputs) {
                need(known[u]);
                inputs.push_back(affine[u]);
            }
            Basis b;
            for (Word x:inputs) b.add(x&~one);
            unsigned size=1u<<b.rows.size();
            net.budget.add(size*(inputs.size()+1));
            cells+=size;
            need(cells<=250000);
            std::vector<Scalar> values;
            for (unsigned j=0;j<size;++j) {
                Word assignment=b.representative(j)|one;
                unsigned k=0;
                for (unsigned i=0;i<inputs.size();++i) k|=bit(inputs[i]&assignment)<<i;
                values.push_back(w[known[v]?k:(g.table>>k)&1]);
            }
            if (size<=2) factor(b.rows,std::move(values));
            else {
                auto [it,inserted]=grouped.try_emplace(b.rows,std::move(values));
                if (!inserted) for (unsigned j=0;j<size;++j) it->second[j]*=values[j];
            }
        };
        for (int v:part.sources) price(v);
        for (int v:part.observe) price(v);
        for (auto& [rows,values]:grouped) factor(rows,std::move(values));
        coordinates=outer.rows;
        m=unsigned(coordinates.size());
        Word active=(Word(1)<<rank)-1;
        for (auto x:outer.rows) active&=~pivot(x);
        d=std::popcount(active);
        need(d && m<=27 && m+d==rank);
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
        Rows inner,exterior;
        Basis inner_image,outer_image;
        for (Word x:f.forms) {
            Word y=0;
            for (unsigned j=0;j<coordinates.size();++j) if (x&pivot(coordinates[j])) {
                x^=coordinates[j];
                y|=Word(1)<<j;
            }
            need(!x);
            inner.push_back(y>>m);
            exterior.push_back(y&((Word(1)<<m)-1));
            outer_image.add(exterior.back());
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
                coeff[i]=f.phase[row];
            }
            // Exact finite differences prove degree <= 2 and even mixed
            // coefficients in each fibre. Any violation declines this path.
            for (unsigned j=0;j<k;++j)
                for (unsigned i=0;i<(1u<<k);++i) if ((i>>j)&1)
                    coeff[i]=(coeff[i]-coeff[i^(1u<<j)])&3;
            auto& q=table[t].phase;
            q.c+=coeff[0];
            auto axis=[&](unsigned i){return Mask(inner[std::countr_zero(inner_image.rows[i])]);};
            for (unsigned i=1;i<(1u<<k);++i) if (coeff[i]) {
                unsigned j=std::countr_zero(i);
                if (i==(1u<<j)) q.linear(axis(j),coeff[i]);
                else {
                    need(std::popcount(i)==2 && coeff[i]==2);
                    q.product(axis(j),axis(std::countr_zero(i&(i-1))));
                }
            }
        }
    }

    void enumerate() {
        struct Change { std::vector<Term>* table; unsigned* current; unsigned mask; };
        std::vector<std::vector<Change>> flips(m);
        std::vector<unsigned> position(transitions.size());
        unsigned p=0;
        Term value;
        for (auto& [rows,table]:transitions) {
            value.add(table[0]);
            for (unsigned j=0;j<m;++j) {
                unsigned mask=0;
                for (unsigned i=0;i<rows.size();++i) mask|=((rows[i]>>j)&1)<<i;
                if (mask) flips[j].push_back({&table,&position[p],mask});
            }
            ++p;
        }
        // In reflected Gray order frequent flips should touch few factors.
        std::stable_sort(flips.begin(),flips.end(),[](auto& a,auto& b){return a.size()<b.size();});
        Mask live=(Mask(1)<<d)-1;
        for (unsigned i=0;i<(1u<<m);++i) {
            if (!(i&4095)) net.budget.check();
            if (i) for (const auto& f:flips[std::countr_zero(i)]) {
                auto& index=*f.current;
                value.subtract((*f.table)[index]);
                index^=f.mask;
                value.add((*f.table)[index]);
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
        Word free=(Word(1)<<rank)-1;
        std::vector<bool> values(net.gates.size());
        Scalar sum;
        for (Word choice=free;;choice=(choice-1)&free) {
            net.budget.check();
            Word x=choice|one;
            Scalar term=1;
            for (unsigned j=0;j<part.sources.size();++j) {
                int v=part.sources[j];
                values[v]=bit(x&affine[v]);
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
    Scalar run() {
        if (!forms()) return 0;
        if (rank<=10) return small();
        collect();
        prepare();
        for (auto& f:locals) map_local(f);
        enumerate();
        return multiplier*evaluate(classes.size(),0);
    }
};
} // namespace Structural::circuit::phase
