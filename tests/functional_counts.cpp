// SPDX-License-Identifier: MIT
#include "src/structural/circuit/priced.hpp"
#include <iostream>
#include <random>
#include <stdexcept>

using namespace Structural;
using namespace Structural::circuit;
using Clock = std::chrono::steady_clock;

static mpq_class brute(int n,const Clauses& clauses,const std::vector<bool>& show,
                       const WeightTable& weights) {
    unsigned keep=0;
    for (int j=0;j<n;++j) if (show.empty() || show[j]) keep|=1u<<j;
    std::set<unsigned> tuples;
    for (unsigned a=0;a<(1u<<n);++a) {
        bool ok=true;
        for (const auto& c:clauses) {
            bool sat=false;
            for (int x:c) sat|=bool((a>>(std::abs(x)-1))&1)==(x>0);
            if (!sat) {ok=false;break;}
        }
        if (ok) tuples.insert(a&keep);
    }
    mpq_class count=0;
    for (unsigned bits:tuples) {
        mpq_class factor=1;
        if (!weights.empty()) for (int j=0;j<n;++j)
            if ((keep>>j)&1) factor*=weights[j][(bits>>j)&1];
        count+=factor;
    }
    return count;
}

// Independent rational multiplication. Enumerate the original clause set,
// without eliminating any coordinates or assuming that a gate was found.
using Weight=std::array<mpq_class,2>;
static Weight brute_complex(int n,const Clauses& clauses,const WeightTable& real,
                            const WeightTable& imag) {
    Weight answer{0,0};
    for (unsigned a=0;a<(1u<<n);++a) {
        bool ok=true;
        for (const auto& c:clauses) {
            bool sat=false;
            for (int x:c) sat|=bool((a>>(std::abs(x)-1))&1)==(x>0);
            if (!sat) {ok=false;break;}
        }
        if (!ok) continue;
        Weight product{1,0};
        for (int j=0;j<n;++j) {
            unsigned bit=(a>>j)&1;
            const auto& r=real[j][bit];
            const auto& i=imag[j][bit];
            product={product[0]*r-product[1]*i,product[1]*r+product[0]*i};
        }
        for (int j=0;j<2;++j) answer[j]+=product[j];
    }
    return answer;
}

// Any truth table, including an alias or a constant. Tseitin's implication
// for each input tuple defines the output uniquely.
static void define(Clauses& clauses,int output,const V& args,Word table) {
    for (unsigned row=0;row<(1u<<args.size());++row) {
        V c{((table>>row)&1)?output:-output};
        for (unsigned i=0;i<args.size();++i)
            c.push_back(((row>>i)&1)?-args[i]:args[i]);
        clauses.push_back(std::move(c));
    }
}

static void check(bool valid,const char* name,int trial) {
    if (!valid) throw std::runtime_error(std::string(name)+" at trial "+std::to_string(trial));
}

static void quadratic_phases() {
    using namespace phase;
    std::mt19937 rng(17313);
    for (int i=0;i<2000;++i) {
        unsigned n=1+rng()%10,mask=(1u<<n)-1;
        std::vector<unsigned> q(mask+1,rng()%4);
        Quadratic quad;
        quad.c=q[0];
        for (unsigned j=0;j<20;++j) {
            unsigned a=rng()&mask,b=rng()&mask,k=rng()%4;
            if (i%3==0) k&=2;
            quad.linear(a,k);
            quad.product(a,b);
            for (unsigned x=0;x<=mask;++x)
                q[x]+=k*bit(x&a)+2*bit(x&a)*bit(x&b);
        }
        Coefficient expected{},actual{};
        for (auto k:q) expected[k&1]+=k&2?-1:1;
        quad.accumulate(mask,actual);
        check(actual==expected, "quadratic",i);
    }
}
static void phase_counts() {
    using namespace phase;
    std::mt19937 rng(3924487);
    int accepted=0,nontrivial=0;
    for (int i=0;i<500;++i) {
        unsigned n=4+rng()%5;
        functional::Problem p{96,{},{},{}};
        Budget sweep{Deadline::max()};
        functional::Net net(p,sweep);
        functional::Part part;
        Prices w(96,{1,1});
        V vars;
        for (unsigned j=1;j<=n;++j) {
            part.sources.push_back(j);
            vars.push_back(j);
        }
        int next=int(n);
        auto add=[&](V args,Word table,Pair price) {
            int v=++next;
            net.gates[v]={args,table};
            part.gates.push_back(v);
            w[v-1]=price;
            if (price[0]!=price[1]) part.observe.push_back(v);
            return v;
        };
        auto get=[&]() {return vars[rng()%vars.size()];};
        for (int j=0;j<10;++j) {
            int a=get(),b=get();
            if (a==b) continue;
            int v=add({a,b},rng()&1?6:9,{1,1});
            vars.push_back(v);
            if (j==0 && (i%2)) part.pins.push_back(rng()&1?v:-v);
        }
        for (unsigned j=0;j<2;++j) w[rng()%n]={2,3};
        for (int j=0;j<6;++j) {
            int a=get(),b=get();
            if (a==b) continue;
            add({a,b},8,{2,-2});
            if (j==0&&i%3) {
                add({a,b},2,{1,Scalar(1,1)});
                add({a,b},4,{1,Scalar(1,-1)});
            }
            add({a},2,{1,Scalar(0,1)});
        }
        Scalar actual;
        try {
            Sum solver(net,part,w);
            check(solver.forms(),"pin consistency",i);
            solver.collect();
            solver.prepare();
            for (const auto& f:solver.locals) solver.map_local(f);
            solver.enumerate();
            actual=solver.multiplier*solver.evaluate(solver.classes.size(),0);
            check(actual==solver.small(),"small image",i);
            ++accepted;
            if (solver.m&&solver.d) ++nontrivial;
        } catch (const Miss&) { continue; }
        Scalar expected;
        for (unsigned x=0;x<(1u<<n);++x) {
            std::vector<bool> bits(97);
            for (unsigned j=1;j<=n;++j) bits[j]=(x>>(j-1))&1;
            for (int v:part.gates) {
                const auto& g=net.gates[v];
                unsigned index=0;
                for (unsigned j=0;j<g.inputs.size();++j) if (bits[g.inputs[j]]) index|=1u<<j;
                bits[v]=(g.table>>index)&1;
            }
            bool valid=true;
            for (int q:part.pins) if (bits[std::abs(q)]!=(q>0)) valid=false;
            if (!valid) continue;
            Scalar term=1;
            for (int j=1;j<=next;++j) term*=w[j-1][bits[j]];
            expected=expected+term;
        }
        check(expected==actual, "ordered graph",i);
    }
    std::cout<<"phase graphs "<<accepted<<" mixed "<<nontrivial<<"\n";
    check(accepted>=450 && nontrivial>=25,"phase coverage",0);

    // The exponent of i^(a*b) is odd on a mixed difference. Treating it
    // as a quadratic phase with even cross-coefficients would be unsound.
    functional::Problem p{3,{},{},{}};
    Budget budget{Deadline::max()};
    functional::Net net(p,budget);
    net.gates[3]={{1,2},8};
    functional::Part part{{1,2},{3},{3},{}};
    Prices w(3,{1,1});
    w[2][1]=Scalar(0,1);
    bool declined=false;
    try {
        Sum solver(net,part,w);
        check(solver.forms(),"non-quadratic form",0);
        solver.collect();
        solver.prepare();
        for (const auto& f:solver.locals) solver.map_local(f);
    } catch (const Miss&) { declined=true; }
    check(declined,"odd phase term",0);
}

// Removing an unpriced x from (-1)^(xy+xz) enforces y=z. A second
// unpriced input with the opposite phase forces cancellation instead.
static void wide_phase() {
    using namespace phase;
    functional::Problem p{100,{},{},{}};
    Budget budget{Deadline::max()};
    functional::Net net(p,budget);
    functional::Part part;
    Prices w(100,{1,1});
    for (int j=1;j<=96;++j) part.sources.push_back(j);
    w[0]={2,3};
    w[1]={7,11};
    Scalar unit(1,1),base=1;
    for (int j=4;j<96;++j) {
        w[j][1]=Scalar(0,1);
        base*=unit;
    }
    for (int j=0;j<4;++j) {
        int v=j+97;
        net.gates[v]={{1+j%2,3+j/2},8};
        part.gates.push_back(v);
        part.observe.push_back(v);
        w[v-1]={1,-1};
    }
    check(Sum(net,part,w).run()==base*Scalar(4*(2*7+3*11)),"wide parity",0);
    w[3][1]=-1;
    check(Sum(net,part,w).run()==0,"wide cancellation",0);
}

int main() {
    quadratic_phases();
    phase_counts();
    wide_phase();
    std::mt19937 rng(918274);
    int exact=0,packed=0,cuts=0,weighted=0,compact=0;
    std::mt19937 signs(28715);
    for (int trial=0;trial<800;++trial) {
        int n=4+int(rng()%7);
        int roots=2+int(rng()%(n-2));
        Clauses cs;
        for (int v=roots+1;v<=n;++v) {
            V args(v-1);
            std::iota(args.begin(),args.end(),1);
            std::shuffle(args.begin(),args.end(),rng);
            args.resize(1+(rng()%std::min(v-1,5)));
            define(cs,v,args,rng());
        }
        cs.push_back({rng()&1?n:-n});
        if (rng()&1) cs.push_back({1+int(rng()%n)});
        if (trial%7==0) cs.push_back(cs.front());
        if (trial%11==0) cs.erase(cs.begin());
        std::shuffle(cs.begin(),cs.end(),rng);
        for (auto& c:cs) std::shuffle(c.begin(),c.end(),rng);
        std::vector<bool> show(n);
        WeightTable weights(n);
        for (int i=0;i<n;++i) {
            show[i]=rng()&1;
            for (auto& w:weights[i]) {
                w=mpq_class(int(rng()%7)-3,1+int(rng()%5));
                w.canonicalize();
            }
        }
        WeightTable imag(n);
        for (auto& pair:imag) for (auto& w:pair) {
            w=mpq_class(int(signs()%7)-3,1+int(signs()%5));
            w.canonicalize();
        }
        for (int k=0;k<2;++k) {
            std::string info;
            auto z=priced(n,cs,weights,k?imag:WeightTable{},Deadline::max(),info);
            if (!z) continue;
            ++weighted;
            Weight expected=k?brute_complex(n,cs,weights,imag):Weight{brute(n,cs,{},weights),0};
            check(*z==expected,"priced",trial);
            if (!k || expected==Weight{0,0}) continue;
            // Directly exercise bounded cone substitution over weighted
            // selectors, including repeated uses of a retained truth table.
            using Scalar=elimination::Gaussian;
            mpz_class denominator=1;
            elimination::Prices<Scalar> costs;
            for (int j=0;j<n;++j)
                costs.push_back(elimination::scaled_pair<Scalar>(weights[j],imag[j],denominator));
            functional::Problem p{n,cs,{},weights,&imag};
            Budget b{Deadline::max()};
            functional::Net model(p,b);
            model.peel(true);
            check(model.split(),"compact pins",trial);
            Scalar scalar=1;
            auto parts=model.components([&](int v,bool x){scalar*=costs[v-1][x];},
                                        [&](int v){scalar*=costs[v-1][0]+costs[v-1][1];});
            for (unsigned bound:{2u,4u,6u}) {
                auto count=scalar;
                for (const auto& part:parts) {
                    count*=functional::ConeTables(model,part,costs,bound).count(info);
                    ++compact;
                }
                check(elimination::rational(count.r,denominator)==expected[0] &&
                      elimination::rational(count.i,denominator)==expected[1],"compact",trial);
            }
        }
        for (int mode=0;mode<4;++mode) {
            std::vector<bool> visible;
            WeightTable table;
            if (mode&1) visible=show;
            if (mode&2) table=weights;
            auto expected=brute(n,cs,visible,table);
            std::string info;
            auto z=projected(n,cs,visible,table,Deadline::max(),info);
            if (z) {
                ++exact;
                check(*z==expected,"differential",trial);
            }
            if (mode!=0 || !z || !*z) continue;
            // Directly exercise the alternative back ends on easy formulas,
            // bypassing the first diagram which would normally claim them.
            functional::Problem p{n,cs,visible,table};
            Budget budget{Deadline::max()};
            functional::Net net(p,budget);
            net.peel();
            check(net.split(),"pins",trial);
            mpq_class count=1;
            auto parts=net.components(count);
            for (const auto& part:parts) {
                mpq_class piece=functional::Packed(net,part).run();
                ++packed;
                if (sizeof(unsigned long)>=8) try {
                    mpq_class by_cut=functional::Boundary(net,part).run();
                    check(piece==by_cut,"boundary",trial);
                    ++cuts;
                } catch (const Miss&) {}
                count*=piece;
            }
            check(count==*z,"packed",trial);
        }
    }
    check(exact>=2800 && packed>200,"coverage",0);
    // A gate observed through a hidden source is projected only once even
    // when several assignments to the source map to the same output.
    Clauses cs;
    define(cs,3,{1,2},8);
    define(cs,4,{2,3},6);
    WeightTable w(4,{1,1});
    w[2]={-2,2}; w[3]={3,-1};
    std::vector<bool> visible{false,false,true,true};
    std::string info;
    auto z=projected(4,cs,visible,w,Deadline::max(),info);
    check(z && *z==brute(4,cs,visible,w),"signed image",0);
    check(!projected(4,cs,visible,w,Clock::now(),info),"deadline",0);
    check(!priced(4,cs,w,{},Clock::now(),info,Deadline::max()),"weighted deadline",0);
    check(compact>500,"compact coverage",0);
    check(weighted>=1400,"weighted coverage",0);
    // A long prefix parity with alternating unit rotations or a
    // different pair of real prices for every source and gate.
    for (int sparse=0;sparse<=1;++sparse) {
        constexpr int inputs=15,variables=inputs*2-1;
        Clauses chain;
        WeightTable r(variables,{1,1}),i(variables,{0,0});
        for (int v=inputs+1;v<=variables;++v)
            define(chain,v,{v==inputs+1?1:v-1,v-inputs+1},6);
        for (int v=0;v<variables;++v) {
            r[v][1]=sparse?v+2:0;
            i[v][1]=sparse?0:(v&1?1:-1);
        }
        Weight expected{0,0};
        for (unsigned a=0;a<(1u<<inputs);++a) {
            unsigned values=a;
            bool parity=a&1;
            for (int j=1;j<inputs;++j) {
                parity^=(a>>j)&1;
                if (parity) values|=1u<<(inputs+j-1);
            }
            mpz_class coef=1;
            int k=0;
            for (int j=0;j<variables;++j) if ((values>>j)&1) {
                if (sparse) coef*=j+2;
                else k=(k+(j&1?1:3))&3;
            }
            expected[k&1]+=k&2?-coef:coef;
        }
        auto actual=priced(variables,chain,r,i,Deadline::max(),info);
        check(actual && *actual==expected,"weighted prefix",sparse);
    }
    std::cout << "compact "<<compact<<" weighted "<<weighted<<" functional "<<exact<<" packed "<<packed<<" cut "<<cuts<<"\n";
}
