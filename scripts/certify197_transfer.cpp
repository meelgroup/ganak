// SPDX-License-Identifier: MIT
// Private exact transfer kernel for the independently verified SW tables.
// This accepts only tables reconstructed by certify197_choices.py, not
// tables supplied by a certificate or by any of Ganak's counting routes.
#include <gmpxx.h>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
namespace {
using U = uint64_t;
void check(bool b) { if (!b) throw std::runtime_error("invalid SW table stream"); }
template<class T> T read() { T v; check(bool(std::cin >> v)); return v; }
int bound(int lo, int hi) { int v=read<int>(); check(v>=lo && v<=hi); return v; }
mpz_class price() { auto w=read<mpz_class>();check(w>=0);return w; }
struct Visit {
    U limit, used=0;
    void add(U x) { if (x > limit-used) throw std::runtime_error("SW work limit"); used+=x; }
};
struct Entry { bool valid; U value; mpz_class weight; };
struct Block { std::vector<int> input; std::vector<Entry> table; };
struct Action { U mask, want, output; mpz_class weight; std::vector<Block> blocks; };
}
int main() try {
    int width=bound(0,22), stages=bound(1,10000);
    Visit work{read<U>()};
    std::vector<mpz_class> state(1,1);
    for(int b=0;b<width;++b) {
        auto a=price(), c=price(); size_t n=state.size();
        work.add(n*2); state.resize(2*n);
        for(size_t m=0;m<n;++m) { state[m+n]=state[m]*c; state[m]*=a; }
    }
    for(int s=0;s<stages;++s) {
        int w=bound(0,22), choices=bound(0,100000);
        U outmax=U(1)<<w;
        std::vector<mpz_class> next(outmax);
        work.add(outmax);
        for(int j=0;j<choices;++j) {
            Action a;
            a.mask=read<U>();a.want=read<U>();a.output=read<U>();a.weight=price();
            check(a.mask<state.size() && !(a.want&~a.mask) && a.output<outmax);
            int blocks=bound(0,100000);
            for(int i=0;i<blocks;++i) {
                auto &b=a.blocks.emplace_back(); int k=bound(0,10);
                for(int l=0;l<k;++l) b.input.push_back(bound(0,width-1));
                b.table.resize(U(1)<<k);
                work.add(b.table.size());
                for(auto &e:b.table) {
                    e.valid=bound(0,1); e.value=read<U>();e.weight=price();
                    check(e.value<outmax);
                }
            }
            for(U m=0;m<state.size();++m) {
                work.add(1);
                if ((m&a.mask)!=a.want || state[m]==0) continue;
                U y=a.output;
                mpz_class q=state[m]*a.weight;
                bool good=true;
                for(const auto &b:a.blocks) {
                    work.add(1+b.input.size());
                    unsigned k=0, pos=0;
                    for(int bit:b.input) { k|=unsigned((m>>bit)&1)<<pos; ++pos; }
                    const auto &e=b.table[k];
                    if(!e.valid){ good=false; break; }
                    y|=e.value; q*=e.weight;
                }
                if(good) next[y]+=q;
            }
        }
        state.swap(next); width=w;
    }
    std::cin>>std::ws;check(std::cin.eof());
    mpz_class sum=0; for(const auto &v:state){work.add(1);sum+=v;}
    std::cout<<sum<<' '<<work.used<<'\n';
    return 0;
} catch (const std::exception &e) { std::cerr<<e.what()<<'\n'; return 1; }
