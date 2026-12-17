// SPDX-License-Identifier: MIT
#pragma once
#include "cut_bdd.hpp"
#include "../equivalence.hpp"
#include <queue>

namespace Structural::circuit::witnesses {
using Prices=std::vector<std::array<mpq_class,2>>;

// At a decision for a hidden literal x, every OTHER variable in every
// clause containing x already has a value. If any row needs x it is
// forced. Otherwise choosing x false can only help the opposite rows.
// The narrower gate rule is allowed when (-x OR -y) is present for every
// other literal y of a defining row. In either case a satisfying extension
// still exists after the decision iff one existed before it. Cycles are
// broken by retaining existential inputs, never by assuming their values.
struct Rule {
    int x;
    V rows;
    V implied;
    int missing=0;
};
struct Plan {
    V chosen,free;
    std::vector<bool> certified;
    unsigned covered=0;
};

struct Planner {
    const Clauses& clauses;
    const std::vector<bool>& show;
    Budget& budget;
    std::vector<Rule> rules;
    std::vector<V> watchers;
    std::vector<bool> active;

    Planner(const Clauses& cs,const std::vector<bool>& visible,Budget& b)
        :clauses(cs),show(visible),budget(b),watchers(show.size()+1),active(show.size()+1) {
        std::vector<V> occ(2*show.size());
        std::map<std::pair<int,int>,int> binary;
        uint64_t volume=0;
        for (int i=0;i<int(cs.size());++i) {
            const auto& c=cs[i];
            volume+=c.size()*c.size();
            need(volume<=12000000);
            budget.add(c.size()+1);
            for (int x:c) {
                if (show[abs(x)-1]) continue;
                active[abs(x)]=true;
                occ[rewrite::code(x)].push_back(i);
            }
            if (c.size()==2) binary[std::minmax(c[0],c[1])]=i;
        }
        V last(show.size()+1,-1);
        auto add=[&](int x,V rows,V implied) {
            int id=int(rules.size());
            Rule& rule=rules.emplace_back(Rule{x,std::move(rows),std::move(implied)});
            for (int i:rule.rows) for (int y:cs[i]) {
                budget.add();
                int u=abs(y);
                if (x==y || !active[u] || last[u]==id) continue;
                last[u]=id;
                watchers[u].push_back(id);
                ++rule.missing;
            }
        };
        for (int v=1;v<int(active.size());++v) if (active[v]) {
            for (int x:{v,-v}) {
                const auto& side=occ[rewrite::code(x)];
                add(x,side,{});
                for (int i:side) {
                    const auto& c=cs[i];
                    if (c.size()<2) continue;
                    V proof;
                    for (int y:c) if (y!=x) {
                        auto it=binary.find(std::minmax(-x,-y));
                        if (it==binary.end()) break;
                        proof.push_back(it->second);
                    }
                    if (proof.size()+1==c.size()) add(x,{i},std::move(proof));
                }
            }
        }
    }

    Plan schedule(int policy) const {
        Plan p;
        p.certified.resize(clauses.size());
        auto open=active;
        int left=int(std::count(open.begin(),open.end(),true));
        V missing(rules.size());
        using Item=std::pair<int,int>;
        std::priority_queue<Item,std::vector<Item>,std::greater<Item>> ready;
        auto enqueue=[&](int i) {
            auto& r=rules[i];
            int cost=policy==0 ? int(r.rows.size()) : int((r.x>0)==(policy==1));
            ready.emplace(cost,i);
        };
        for (int i=0;i<int(rules.size());++i)
            if (!(missing[i]=rules[i].missing)) enqueue(i);
        auto cover=[&](int i) {
            if (!p.certified[i]) { p.certified[i]=true; ++p.covered; }
        };
        while (left) {
            budget.add();
            int v=0;
            if (!ready.empty()) {
                auto i=ready.top().second;
                ready.pop();
                const auto& r=rules[i];
                v=abs(r.x);
                if (!open[v]) continue;
                p.chosen.push_back(i);
                for (int j:r.rows) cover(j);
                for (int j:r.implied) cover(j);
            } else {
                need(p.free.size()<16);
                std::pair<int,int> best{-1,-1};
                for (int u=1;u<int(open.size());++u) if (open[u]) {
                    budget.add(watchers[u].size()+1);
                    int one=0;
                    for (int j:watchers[u]) one+=missing[j]==1 && open[abs(rules[j].x)];
                    std::pair<int,int> score{one,int(watchers[u].size())};
                    if (score>best) { best=score; v=u; }
                }
                need(v>0);
                p.free.push_back(v);
            }
            open[v]=false;
            --left;
            for (int i:watchers[v]) if (!--missing[i] && open[abs(rules[i].x)]) enqueue(i);
        }
        return p;
    }
};

// Intern a signed conjunction DAG before building diagrams. Unused
// witnesses and tautological constraints need no decision diagram at all.
struct Expressions {
    Budget& budget;
    int one;
    std::vector<V> nodes;
    std::map<V,int> unique;
    V value;
    int root=0;
    explicit Expressions(const Planner& m,const Plan& p)
        :budget(m.budget),one(int(m.show.size()+1)),nodes(one+1),value(one) {
        for (int v=1;v<one;++v) if (m.show[v-1]) value[v]=v;
        for (int v:p.free) value[v]=v;
        auto row=[&](int j,int omit) {
            V terms;
            for (int x:m.clauses[j]) if (x!=omit) {
                int edge=value[abs(x)];
                need(edge!=0);
                terms.push_back(x>0 ? -edge : edge);
            }
            return -conjunction(std::move(terms));
        };
        for (int i:p.chosen) {
            const auto& r=m.rules[i];
            V constraints;
            for (int j:r.rows) constraints.push_back(row(j,r.x));
            int all=conjunction(std::move(constraints));
            value[abs(r.x)]=r.x<0 ? all : -all;
        }
        V checks;
        for (int i=0;i<int(m.clauses.size());++i)
            if (!p.certified[i]) checks.push_back(row(i,0));
        root=conjunction(std::move(checks));
    }
    int conjunction(V terms) {
        budget.add(terms.size()+1);
        if (std::find(terms.begin(),terms.end(),-one)!=terms.end()) return -one;
        std::erase(terms,one);
        if (terms.empty()) return one;
        std::sort(terms.begin(),terms.end(),[](int a,int b){
            return abs(a)!=abs(b) ? abs(a)<abs(b) : a<b;
        });
        terms.erase(std::unique(terms.begin(),terms.end()),terms.end());
        if (terms.size()==1) return terms[0];
        if (std::adjacent_find(terms.begin(),terms.end(),[](int a,int b){return a==-b;})!=terms.end())
            return -one;
        auto [it,inserted]=unique.try_emplace(terms,int(nodes.size()));
        if (inserted) nodes.push_back(std::move(terms));
        return it->second;
    }
    mpq_class count(const Planner& m,const Plan& p,const Prices& weights,std::string& detail) {
        V refs(nodes.size());
        ++refs[abs(root)];
        for (int i=int(nodes.size())-1;i>one;--i)
            if (refs[i]) for (int x:nodes[i]) ++refs[abs(x)];
        V inputs;
        mpq_class scale=1;
        for (int v=1;v<one;++v) if (m.show[v-1]) {
            if (refs[v]) inputs.push_back(v);
            else if (weights.empty()) scale*=2;
            else scale*=weights[v-1][0]+weights[v-1][1];
        }
        unsigned shown=inputs.size();
        for (int v:p.free) if (refs[v]) inputs.push_back(v);
        std::vector<bool> hidden(inputs.size());
        Prices costs;
        cut::Diagram d(budget,int(inputs.size()),2100000,4000000);
        V edge(nodes.size(),-1);
        for (unsigned i=0;i<inputs.size();++i) {
            edge[inputs[i]]=d.variable(i);
            hidden[i]=i>=shown;
            if (!weights.empty()) costs.push_back(weights[inputs[i]-1]);
        }
        edge[one]=1;
        auto get=[&](int x) {
            need(edge[abs(x)]>=0);
            return edge[abs(x)]^(x<0);
        };
        size_t collect=650000;
        for (int i=one+1;i<int(nodes.size());++i) if (refs[i]) {
            int e=1;
            for (int x:nodes[i]) {
                if (e) e=d.land(e,get(x));
                if (!--refs[abs(x)]) edge[abs(x)]=-1;
                if (d.nodes.size()>=collect) {
                    edge[i]=e;
                    d.compact(edge);
                    collect=d.nodes.size()+500000;
                    e=edge[i];
                }
            }
            edge[i]=e;
        }
        int z=get(root);
        if (inputs.size()>shown) z=d.exists(z,hidden);
        detail="witness cut "+std::to_string(p.free.size())+" nodes "+std::to_string(d.nodes.size());
        return scale*d.measure(z,hidden,costs);
    }
};

inline std::optional<mpq_class> solve(const Clauses& rows,const std::vector<bool>& show,
                                     const Prices& weights,Deadline end,std::string& detail) try {
    if (show.size()>65536 || rows.size()>180000 || (!weights.empty() && weights.size()!=show.size()))
        return {};
    Budget budget{end};
    budget.check();
    Planner m(rows,show,budget);
    Plan p=m.schedule(0);
    for (int policy:{1,2}) {
        auto q=m.schedule(policy);
        if (q.covered>p.covered) p=std::move(q);
    }
    Expressions expressions(m,p);
    auto z=expressions.count(m,p,weights,detail);
    budget.check();
    return z;
} catch (const Miss&) { return {}; }
  catch (const Limit&) { return {}; }
  catch (const std::bad_alloc&) { return {}; }
} // namespace Structural::circuit::witnesses
