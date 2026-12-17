// SPDX-License-Identifier: MIT
#pragma once
#include "projected.hpp"
#include "../elimination.hpp"

namespace Structural::circuit::functional {
// Substitute small Boolean cones at their uses. If composition would take
// more than one word, retain a separator bit with an exact definition. A
// retained bit has a unique extension and receives no additional price.
struct ConeTables {
    using Axis=elimination::Scope;
    using Scalar=elimination::Gaussian;
    using Prices=elimination::Prices<Scalar>;
    using Weight=std::array<Scalar,2>;
    struct Bit {
        Axis vars;
        Word table;
    };
    struct Link {
        Bit expression;
        unsigned fresh;
    };
    const Net& net;
    const Part& part;
    const Prices& prices;
    unsigned width;
    Prices axes;
    std::vector<Bit> expr;
    std::vector<Link> links;
    std::map<std::pair<Axis,Word>,Weight> factors;
    Scalar multiplier{1};

    ConeTables(const Net& model,const Part& p,const Prices& w,unsigned limit)
        : net(model),part(p),prices(w),width(limit),expr(net.gates.size()) {}

    void retain(int v,Weight price) {
        auto id=unsigned(axes.size());
        axes.push_back(std::move(price));
        expr[v]={{id},2};
    }
    void expose(int v) {
        need(expr[v].vars.size()>=2);
        links.push_back({std::move(expr[v]),unsigned(axes.size())});
        retain(v,{1,1});
    }
    // Remove inessential coordinates, including cancellations caused by
    // composing dependent inputs. Each test checks both complete cofactors.
    static void minimize(Bit& e) {
        unsigned n=unsigned(e.vars.size());
        for (unsigned j=n;j--;) {
            unsigned step=1u<<j;
            Word mask=~truth::variable(j)&truth::valid(n);
            if ((e.table^(e.table>>step))&mask) continue;
            e.vars.erase(e.vars.begin()+j);
            Word next=0;
            --n;
            for (unsigned row=0;row<(1u<<n);++row) {
                unsigned k=row+(row&~(step-1));
                next|=((e.table>>k)&1)<<row;
            }
            e.table=next;
        }
    }

    Bit compose(const Definition& gate) {
        Axis vars;
        for (;;) {
            vars.clear();
            int largest=0;
            for (int u:gate.inputs) {
                auto& a=expr[u].vars;
                vars.insert(vars.end(),a.begin(),a.end());
                if (a.size()>expr[largest].vars.size()) largest=u;
            }
            std::sort(vars.begin(),vars.end());
            vars.erase(std::unique(vars.begin(),vars.end()),vars.end());
            if (vars.size()<=std::max<size_t>(width,gate.inputs.size())) break;
            expose(largest);
        }
        unsigned n=unsigned(vars.size());
        need(n<=truth::inputs_per_word);
        std::array<Word,truth::inputs_per_word> input{};
        for (unsigned j=0;j<gate.inputs.size();++j) {
            const auto& e=expr[gate.inputs[j]];
            std::array<unsigned,truth::inputs_per_word> col{};
            for (unsigned k=0;k<e.vars.size();++k)
                col[k]=unsigned(std::lower_bound(vars.begin(),vars.end(),e.vars[k])-vars.begin());
            for (unsigned r=0;r<(1u<<n);++r) {
                unsigned i=0;
                for (unsigned k=0;k<e.vars.size();++k) i|=((r>>col[k])&1)<<k;
                input[j]|=((e.table>>i)&1)<<r;
            }
        }
        Word table=0;
        for (Word rows=gate.table;rows;rows&=rows-1) {
            unsigned row=std::countr_zero(rows);
            Word ok=truth::valid(n);
            for (unsigned j=0;j<gate.inputs.size();++j)
                ok&=((row>>j)&1)?input[j]:~input[j];
            table|=ok;
        }
        Bit e{std::move(vars),table};
        minimize(e);
        return e;
    }

    void price(int v,Weight w) {
        const auto& e=expr[v];
        Word bits=e.table;
        if (bits&1) {
            std::swap(w[0],w[1]);
            bits^=truth::valid(unsigned(e.vars.size()));
        }
        if (!bits) { multiplier*=w[0]; return; }
        if (e.vars.size()==1) {
            for (int b=0;b<2;++b) axes[e.vars[0]][b]*=w[b];
            return;
        }
        auto [it,inserted]=factors.try_emplace(std::pair{e.vars,bits},w);
        if (!inserted) for (int b=0;b<2;++b) it->second[b]*=w[b];
    }

    void compile() {
        for (int v:part.sources) retain(v,prices[v-1]);
        for (int v:part.gates) {
            net.budget.add(64*net.gates[v].inputs.size());
            expr[v]=compose(net.gates[v]);
        }
        for (int x:part.pins) price(std::abs(x),x<0?Weight{1,0}:Weight{0,1});
        for (int v:part.observe) price(v,prices[v-1]);
    }
    Scalar count(std::string& detail) {
        compile();
        if (multiplier==0) return 0;
        elimination::Counter<Scalar> sum(net.budget.deadline,axes.size(),axes);
        size_t bytes=0;
        for (const auto& link:links) {
            Axis vars=link.expression.vars;
            vars.push_back(link.fresh);
            unsigned k=1u<<link.expression.vars.size();
            bytes+=192*k;
            need(bytes<=(96ull<<20));
            std::vector<Scalar> values(2*k);
            for (unsigned i=0;i<k;++i)
                values[i+((link.expression.table>>i)&1)*k]=1;
            sum.table(vars,std::move(values));
        }
        for (const auto& [key,w]:factors) {
            auto& [vars,bits]=key;
            if (w[0]==w[1]) { multiplier*=w[0]; continue; }
            if (w[0]+w[1]==0) {
                Word parity=0;
                for (unsigned i=0;i<vars.size();++i) parity^=truth::variable(i);
                if (bits==(parity&truth::valid(unsigned(vars.size())))) {
                    multiplier*=w[0];
                    for (auto v:vars) axes[v][1]*=Scalar(-1);
                    continue;
                }
            }
            unsigned k=1u<<vars.size();
            bytes+=k*(96+std::max(elimination::bits(w[0]),elimination::bits(w[1]))/4);
            need(bytes<=(96ull<<20));
            std::vector<Scalar> values;
            values.reserve(k);
            for (unsigned i=0;i<k;++i) values.push_back(w[(bits>>i)&1]);
            sum.table(vars,std::move(values));
        }
        if (multiplier==0) return 0;
        return multiplier*sum.run({},2,detail);
    }
};
} // namespace Structural::circuit::functional
