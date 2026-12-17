// SPDX-License-Identifier: MIT
// Internal to relation.hpp, in namespace Structural::relations.
// Enumerate projected assignments with complete equality checks on the
// visible bits. A key need not identify a unique extension to hidden bits.
using Action=std::array<unsigned char,5>;
using Choice=std::array<unsigned char,256>;

struct Projection {
    using Key=std::array<Word,4>;
    struct Hash {
        size_t operator()(const Key& k) const {
            Word h=0;
            for (Word x:k) h=std::rotl(h^x,25)*0x9e3779b97f4a7c15ULL;
            return h^(h>>32);
        }
    };
    struct Field {
        unsigned row,limb;
        std::array<Word,64> bits{};
    };
    Deadline end;
    const LabelWeights& cost;
    std::vector<std::array<unsigned char,64>> original;
    std::array<bool,256> visible{};
    std::vector<Field> fields;
    std::vector<unsigned> expensive;
    std::unordered_set<Key,Hash> seen;
    mpz_class answer;
    unsigned width=0,work=0;
    Projection(const LabelWeights& prices, Deadline stop)
        :end(stop),cost(prices),original(prices.size()) {
        for (auto& idx:original) std::iota(idx.begin(),idx.end(),0);
    }
    void add(unsigned u,Word true_on) {
        require(width<256 && u<original.size());
        const unsigned limb=width/64;
        if (!visible[u]) {
            visible[u]=true;
            if (std::any_of(cost[u].begin(),cost[u].end(),
                    [](const mpz_class& w){return w!=0 && w!=1;}))
                expensive.push_back(u);
        }
        if (fields.empty() || fields.back().row!=u || fields.back().limb!=limb)
            fields.push_back({u,limb});
        while (true_on) fields.back().bits[take(true_on)]|=bit(width%64);
        ++width;
    }
    void emit(const Choice& chosen,const Action* perm=nullptr) {
        if (!(++work&4095)) require(std::chrono::steady_clock::now()<end);
        auto label=[&](unsigned u) {
            unsigned a=chosen[u];
            return original[u][perm?(*perm)[a]:a];
        };
        Key k{};
        for (auto& f:fields) k[f.limb]|=f.bits[label(f.row)];
        if (!seen.insert(k).second) return;
        require(seen.size()<=8388608);
        // Every price here belongs to a visible bit. Any witness of
        // this key has the same factor, including after label alignment.
        mpz_class product=1;
        for (unsigned u:expensive) product*=cost[u][label(u)];
        answer+=product;
    }
};
