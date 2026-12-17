// SPDX-License-Identifier: MIT
// Track repeated disjunctions shared by locally constrained choices.
#pragma once
#include "../api.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <map>
#include <numeric>
#include <unordered_map>

namespace Structural::obligations {
using Word=std::uint64_t;
using Bits=std::uint32_t;
using Prices=std::vector<std::array<mpq_class,2>>;
using Entries=std::unordered_map<Word,mpz_class>;
struct Decline {};
inline void require(bool b) { if (!b) throw Decline{}; }
inline Word bit(int i) {return Word(1)<<i;}
inline int take(Word& b) {int i=std::countr_zero(b); b&=b-1; return i;}
// A feature is a disjunction of selected choices. Its truth is accumulated
// by OR. Each activation can be evaluated inside one component. An
// activation not yet met requires the corresponding feature in the future.
struct Effect {
    Bits give,want;
    Word key() const { return (Word(give)<<32)|want; }
    explicit Effect(Word k):give(Bits(k>>32)),want(Bits(k)) {}
    Effect(Bits g,Bits w):give(g),want(w&~g) {}
};
struct Component {
    struct Constraint {Word yes,no;};
    struct Demand {Word selected; Bits feature;};
    std::vector<int> vars;
    std::vector<Word> exclude;
    std::vector<Constraint> local;
    std::vector<Demand> needs;
    Entries options;
    Bits gives=0,wants=0,prerequisites=~Bits(0);
    int capacity=0,mandatory=0;
};
class Counter {
    Deadline end;
    unsigned work=0;
    size_t max_keys=262144;
    std::vector<Component> blocks;
    std::vector<Bits> offered;
    std::vector<std::array<mpz_class,2>> factors;
    mpz_class denominator=1;
    Bits required=0;
    unsigned features=0,links=0;
    void tick(unsigned k=1) {
        const auto old=work;
        work+=k;
        require(work<=60000000);
        if ((old^work)>=4096) require(std::chrono::steady_clock::now()<end);
    }

    // Orient each variable so every binary clause forbids simultaneous
    // selection. The graph need not be a union of cliques. All constraints
    // internal to its connected components are evaluated on every option.
    void compile(unsigned n,const Clauses& clauses,const Prices* weights) {
        std::vector<int> sign(n+1),initial(n+1),parent(n+1);
        std::iota(parent.begin(),parent.end(),0);
        auto root=[&](int v) {
            while (v!=parent[v]) {parent[v]=parent[parent[v]];v=parent[v];}
            return v;
        };
        unsigned binaries=0,longer=0;
        for (auto& row:clauses) {
            require(!row.empty() && row.size()<=128);
            tick(unsigned(row.size()));
            for (int x:row) {
                require(x && x>=-int(n) && x<=int(n));
                const int v=std::abs(x);
                if (!initial[v]) initial[v]=x;
                if (row.size()==2) {
                    require(!sign[v] || sign[v]==-x);
                    sign[v]=-x;
                }
            }
            if (row.size()==2) {
                parent[root(std::abs(row[0]))]=root(std::abs(row[1]));
                ++binaries;
            } else if (row.size()>2) ++longer;
        }
        require(binaries && longer>=2);
        // Variables outside the binary graph can use either orientation.
        std::vector<int> component(n+1,-1),index(n+1);
        for (unsigned v=1;v<=n;++v) {
            if (!sign[v]) sign[v]=initial[v]?initial[v]:int(v);
            int r=root(v);
            if (component[r]<0) {
                require(blocks.size()<128);
                component[r]=int(blocks.size());
                blocks.emplace_back();
            }
            component[v]=component[r];
            auto& block=blocks[component[v]];
            require(block.vars.size()<64);
            index[v]=int(block.vars.size());
            block.vars.push_back(v);
            block.exclude.push_back(0);
        }
        std::map<std::vector<int>,Bits> id;
        offered.resize(n+1);
        for (auto& row:clauses) {
            tick(unsigned(row.size()));
            int home=component[std::abs(row[0])];
            if (row.size()==2) {
                int i=index[std::abs(row[0])],j=index[std::abs(row[1])];
                require(i!=j);
                blocks[home].exclude[i]|=bit(j);
                blocks[home].exclude[j]|=bit(i);
                continue;
            }
            bool local=true;
            for (int x:row) local&=component[std::abs(x)]==home;
            Word yes=0,no=0;
            int owner=-1;
            std::vector<int> supporters;
            for (int x:row) {
                const int v=std::abs(x);
                if (sign[v]==x) {
                    if (local) yes|=bit(index[v]);
                    else supporters.push_back(v);
                } else {
                    if (owner<0) owner=component[v];
                    require(owner==component[v]);
                    no|=bit(index[v]);
                }
            }
            if (local) {
                blocks[home].local.push_back({yes,no});
                continue;
            }
            require(!supporters.empty());
            std::sort(supporters.begin(),supporters.end());
            auto& f=id[supporters];
            if (!f) {
                require(features<32);
                f=Bits(1)<<features++;
                for (int v:supporters) offered[v]|=f;
            } else ++links;
            if (owner<0) required|=f;
            else blocks[owner].needs.push_back({no,f});
        }
        // Without repeated supports, the ordinary finite-domain compiler
        // or an existing clause decomposition handles the graph directly.
        require(links && features);
        if (!weights) return;
        require(weights->size()==n);
        factors.resize(n+1);
        size_t volume=0;
        for (unsigned v=1;v<=n;++v) {
            const auto& row=(*weights)[v-1];
            for (const auto& p:row) {
                require(p.get_den()>0);
                volume+=mpz_sizeinbase(p.get_num_mpz_t(),2)+mpz_sizeinbase(p.get_den_mpz_t(),2);
                require(volume<=65536);
            }
            mpz_class lcm;
            mpz_lcm(lcm.get_mpz_t(),row[0].get_den_mpz_t(),row[1].get_den_mpz_t());
            denominator*=lcm;
            for (int a:{0,1}) {
                const auto& w=row[a^(sign[v]<0)];
                factors[v][a]=w.get_num()*(lcm/w.get_den());
            }
            tick(8);
        }
        max_keys=std::min(max_keys,(size_t(96)<<20)/(64+volume/8));
    }

    // Each independent set gives a complete local assignment. Empty
    // selections are also allowed unless excluded by a local condition.
    void choices(Component& c) {
        auto visit=[&](auto& self,Word left,Word selected,Bits give)->void {
            tick();
            if (left) {
                const int i=take(left);
                self(self,left,selected,give);
                self(self,left&~c.exclude[i],selected|bit(i),give|offered[c.vars[i]]);
                return;
            }
            tick(unsigned(c.local.size()+c.needs.size()));
            for (auto [yes,no]:c.local) if (!(selected&yes) && !(~selected&no)) return;
            Bits want=0;
            for (auto [active,f]:c.needs) if ((selected&active)==active) want|=f;
            const auto effect=Effect(give,want);
            auto& value=c.options[effect.key()];
            if (factors.empty()) ++value;
            else {
                mpz_class term=1;
                tick(unsigned(c.vars.size()));
                for (unsigned j=0;j<c.vars.size();++j)
                    term*=factors[c.vars[j]][bool(selected&bit(j))];
                value+=term;
            }
            require(c.options.size()<=8192);
        };
        visit(visit,c.vars.size()==64?~Word(0):bit(int(c.vars.size()))-1,0,0);
        std::erase_if(c.options,[](const auto& pair){return pair.second==0;});
        for (auto& [k,w]:c.options) {
            Effect option(k);
            c.gives|=option.give;
            c.wants|=option.want;
            c.capacity=std::max(c.capacity,std::popcount(option.give));
            if (option.give&required) {
                c.mandatory=std::max(c.mandatory,std::popcount(option.give&required));
                c.prerequisites&=option.want;
            }
        }
    }

    // Prefer components whose demands already have their providers.
    // Retire finished support bits before introducing unrelated ones.
    // Cycles remain sound since correctness does not depend on order.
    void order() {
        Bits opened=required;
        for (unsigned i=0;i<blocks.size();++i) {
            Bits pending=0;
            for (unsigned j=i;j<blocks.size();++j) pending|=blocks[j].gives;
            auto score=[&](const Component& c) {
                return std::array<int,3>{std::popcount(c.wants&pending),
                    std::popcount(c.gives&~opened),-std::popcount(c.wants)};
            };
            for (unsigned j=i+1;j<blocks.size();++j)
                if (score(blocks[j])<score(blocks[i])) std::swap(blocks[i],blocks[j]);
            opened|=blocks[i].gives;
        }
    }

public:
    explicit Counter(Deadline deadline):end(deadline) {}
    mpq_class run(unsigned n,const Clauses& clauses,const Prices* weights,std::string& detail) {
        compile(n,clauses,weights);
        for (auto& c:blocks) {
            choices(c);
            if (c.options.empty()) return 0;
        }
        order();
        Entries table;
        table.emplace(Effect(0,required).key(),1);
        size_t peak=1;
        for (unsigned i=0;i<blocks.size();++i) {
            Bits supply=0,demand=0,gates=0;
            int capacity=0,mandatory=0,providers=0;
            for (unsigned j=i+1;j<blocks.size();++j) {
                const auto& c=blocks[j];
                supply|=c.gives;
                demand|=c.wants;
                capacity+=c.capacity;
                mandatory+=c.mandatory;
                if (c.mandatory && std::has_single_bit(c.prerequisites))
                    gates|=c.prerequisites;
            }
            for (unsigned j=i+1;j<blocks.size();++j) {
                const auto& c=blocks[j];
                providers+=std::min(c.capacity,std::popcount(c.gives&gates));
            }
            Entries next;
            for (auto& [key,subtotal]:table) {
                if (!subtotal) continue;
                Effect prefix(key);
                for (auto& [effect,weight]:blocks[i].options) {
                    tick();
                    Effect option(effect);
                    Effect state(prefix.give|option.give,prefix.want|option.want);
                    if ((state.want&~supply) || std::popcount(state.want)>capacity) continue;
                    // A distinct unmet prerequisite costs at least one
                    // distinct component of mandatory capacity. Bound
                    // how many can be supplied by the remaining options.
                    const Bits missing=gates&~state.give;
                    const int lost=std::max(std::popcount(missing&~supply),
                                            std::popcount(missing)-providers);
                    if (std::popcount(state.want&required)>mandatory-lost) continue;
                    // A fulfilled obligation with no future consumer has
                    // no observable effect on any suffix of the product.
                    state.give&=demand;
                    next[state.key()]+=subtotal*weight;
                    require(next.size()<=max_keys);
                }
            }
            peak=std::max(peak,next.size());
            table.swap(next);
            if (table.empty()) break;
        }
        detail="shared obligations components="+std::to_string(blocks.size())+
            " supports="+std::to_string(features)+" repeated="+std::to_string(links)+
            " peak="+std::to_string(peak)+" work="+std::to_string(work);
        mpq_class result(table[0],denominator);
        result.canonicalize();
        return result;
    }
};
inline std::optional<mpq_class> solve(unsigned n,const Clauses& clauses,
    const Prices* weights,Deadline end,std::string& detail) {
    if (!n || n>4096 || clauses.size()>200000 || std::chrono::steady_clock::now()>=end) return {};
    try {
        auto z=Counter(end).run(n,clauses,weights,detail);
        if (std::chrono::steady_clock::now()<end) return z;
    } catch (const Decline&) {} catch (const std::bad_alloc&) {}
    return {};
}
} // namespace Structural::obligations
