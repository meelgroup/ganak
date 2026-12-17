// SPDX-License-Identifier: MIT
// Optional AVX512VL evaluator of a compiled diagonal binary relation program.
// Each value keeps its own forbidden set. Missing pairs are ordinary data.
// The interpreter uses exactly the same ordering and orbit checks as Run.
#pragma once
#if (defined(__x86_64__) || defined(__i386__)) && ((defined(__GNUC__) && __GNUC__>=11) || (defined(__clang__) && __clang_major__>=13)) && !defined(GANAK_RELATION_SCALAR)
#include <immintrin.h>
#define GANAK_RELATION_PACKED
#define REL_TARGET __attribute__((target("avx2,avx512f,avx512vl,avx512vpopcntdq,popcnt,bmi")))
namespace Structural::relations {
template<int K> struct alignas(32) Packed {
    using Vec=__m256i;
    struct alignas(32) State { Vec col[K]; };
    struct alignas(32) Row {
        Vec self, adjacent;
        Vec forbid[K];
    };
    const Program& p;
    Record& tick;
    std::vector<Row> rows;
    alignas(32) Vec exceptions[K][K]{};
    REL_TARGET static Vec vec(const Mask& a){return _mm256_loadu_si256(reinterpret_cast<const Vec*>(a.data.data()));}
    REL_TARGET static bool clear(Vec a){return _mm256_testz_si256(a,a);}
    REL_TARGET static bool any(Vec a, Vec b){return !_mm256_testz_si256(a,b);}
    REL_TARGET static int pop(Vec a){
        auto v=_mm256_popcnt_epi64(a);
        auto s=_mm_add_epi64(_mm256_castsi256_si128(v),_mm256_extracti128_si256(v,1));
        return _mm_cvtsi128_si32(_mm_add_epi64(s,_mm_srli_si128(s,8)));
    }
    REL_TARGET int choose(const State& d,Vec active,Vec tight)const {
        const bool pair=!clear(tight);
        Vec candidates=pair?tight:active;
        if constexpr(K>=4) if(!pair) {
            Vec all=d.col[0]&d.col[1]&d.col[2]&d.col[3];
            Vec smaller=active&~all;
            if constexpr(K==5) {
                Vec abc=d.col[0]&d.col[1], def=d.col[2]&d.col[3];
                Vec three=(abc&(d.col[2]|d.col[3])) | (def&(d.col[0]|d.col[1]));
                smaller=smaller&~(three&d.col[4]);
                if(clear(smaller))smaller=active&~(all&d.col[4]);
            }
            if(!clear(smaller)) candidates=smaller;
        }
        Mask c;
        _mm256_storeu_si256(reinterpret_cast<Vec*>(c.data.data()),candidates);
        int score=-1,answer=-1;
        for(int w=0;w<4;++w)for(Word avail=c.data[w];avail;) {
            int u=64*w+take(avail);
            const Row& r=rows[u];
            int value=pop(r.adjacent&active);
            if(pair && any(r.adjacent,tight)) {
                int total=0,peak=0;
                for(int a=0;a<K;++a) {
                    const int hits=any(d.col[a],r.self)?pop(r.forbid[a]&tight&d.col[a]):0;
                    total+=hits;peak=std::max(peak,hits);
                }
                value+=6*total-4*peak;
            }
            if(value>score){answer=u;score=value;}
        }
        return answer;
    }
    DomainMemo<K> memo{};
    WeightTrail trail{p};
    REL_TARGET Count recurse(State d,Vec active,unsigned mark=0) {
        unsigned used=mark;
        if(!(tick.nodes++&1023))tick.check();
        Vec tight;
        for(;;) {
            if(clear(active))return trail.finish(memo.leaf(),mark,used);
            Vec one=d.col[0]|d.col[1],dual=d.col[0]&d.col[1];
            Vec available,two,three;
            if constexpr(K==3) {
                available=one|d.col[2];two=dual|(one&d.col[2]);three=dual&d.col[2];
            }else{
                Vec a=d.col[2]|d.col[3],b=d.col[2]&d.col[3];
                available=one|a;two=dual|b|(one&a);three=(dual&a)|(b&one);
                if constexpr(K==5) {
                    three|=two&d.col[4];
                    two|=available&d.col[4];
                    available|=d.col[4];
                }
            }
            if(!clear(active^available))return 0;
            Vec unit=active&~two;
            if(clear(unit)){tight=active&~three;break;}
            Mask bits;
            _mm256_storeu_si256(reinterpret_cast<Vec*>(bits.data.data()),unit);
            const int v=bits.first();
            const auto& r=rows[v];
            for(int a=0;a<K;++a){
                const auto mask=__mmask8(-int(any(d.col[a],r.self)));
                if (p.priced[v] && mask) trail.bind(v,a,used);
                d.col[a]=_mm256_mask_andnot_epi64(d.col[a],mask,r.forbid[a]|r.self,d.col[a]);
            }
            active=active&~r.self;
        }
        auto compute=[&]() REL_TARGET {return branch(d,active,tight,used);};
        const bool cache=memo.enabled && trail.cacheable(used) && (!p.cost.empty() || pop(active)<=64);
        Count z=cache?memo.evaluate(d,compute):compute();
        return trail.finish(std::move(z),mark,used);
    }
    REL_TARGET Count branch(State d,Vec active,Vec tight,unsigned used) {
        const int u=choose(d,active,tight);
        const auto& r=rows[u];
        int idx[K],mult[K],num=0;
        for(int a=0;a<K;++a) if(any(d.col[a],r.self)) {
            d.col[a]=d.col[a]&~r.self;
            int k=0;
            for(;k<num;++k) {
                int b=idx[k];
                if(clear(d.col[a]^d.col[b]) && !any(exceptions[b][a],active))break;
            }
            if(k==num){idx[k]=a;mult[k]=0;++num;}
            ++mult[k];
        }
        Count total;
        active=active&~r.self;
        for(int k=0;k<num;++k) {
            int a=idx[k];Vec saved=d.col[a];d.col[a]=saved&~r.forbid[a];
            unsigned stop=used;
            if (p.priced[u]) trail.bind(u,a,stop);
            Count part=recurse(d,active,stop);
            if (stop!=used) part=trail.finish(std::move(part),used,stop);
            d.col[a]=saved;
            if (trail.hidden(used) && !part.zero()) return 1;
            total.add(part,mult[k]);
        }
        return total;
    }
    REL_TARGET Count start() {
        static_assert(K>=3 && K<=5);
        State d;
        rows.resize(p.layer.size());
        for(unsigned u=0;u<p.layer.size();++u) {
            rows[u].self=vec(p.flag[u]);rows[u].adjacent=vec(p.layer[u].adjacent);
            for(int a=0;a<K;++a) rows[u].forbid[a]=vec(p.layer[u].row[a][a]);
        }
        for(int a=0;a<K;++a) {
            d.col[a]=vec(p.initial[a]);
            for(int b=a+1;b<K;++b)exceptions[a][b]=vec(p.exception[a][b]);
        }
        return recurse(d,vec(p.active));
    }
};
inline bool can_pack(){
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("avx512f")
        && __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx512vpopcntdq")
        && __builtin_cpu_supports("bmi") && __builtin_cpu_supports("popcnt");
}
}
#undef REL_TARGET
#endif
