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

int main() {
    std::mt19937 rng(918274);
    int exact=0,packed=0,cuts=0,weighted=0;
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
    check(weighted>=1400,"weighted coverage",0);
    // More than 18 distinct price classes forces sparse reduction. A
    // 15-input XOR chain also crosses the packed simulator's prefix.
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
    std::cout << "weighted "<<weighted<<" functional "<<exact<<" packed "<<packed<<" cut "<<cuts<<"\n";
}
