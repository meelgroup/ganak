// SPDX-License-Identifier: MIT
#pragma once
#include "cut_bdd.hpp"
#include "../truth_table.hpp"
#include <limits>
#include <queue>

// These counters take an unmodified, normalized formula. Projected variables
// and weights use zero-based vector indices, gate and literal IDs start at 1.
namespace Structural::circuit {
using WeightTable = std::vector<std::array<mpq_class, 2>>;

namespace functional {
struct Problem {
    int n;
    const Clauses& clauses;
    const std::vector<bool>& show;
    const WeightTable& weights;
    const WeightTable* imaginary=nullptr;
    bool projected(int v) const { return v<=n && (show.empty() || show[v-1]); }
    bool asymmetric(int v) const {
        return (!weights.empty() && weights[v-1][0]!=weights[v-1][1]) ||
               (imaginary && (*imaginary)[v-1][0]!=(*imaginary)[v-1][1]);
    }
    mpq_class weight(int v, bool value) const {
        return weights.empty() || v>n?mpq_class(1):weights[v-1][value];
    }
};

struct Definition {
    V inputs;
    Word table=0;
};
struct Part {
    V sources, gates, observe, pins;
};
struct Net {
    const Problem& problem;
    Budget& budget;
    std::vector<Definition> gates;
    V order, pins, fixed, residual;
    explicit Net(const Problem& p, Budget& b):problem(p),budget(b),gates(p.n+1) {}

    // Remove sink gates, leaving all output pins in place. Every live
    // occurrence must be covered by one cofactor proof. Consequently a
    // source tuple has precisely one extension before applying the pins.
    void peel(bool partial=false) {
        const auto& clauses=problem.clauses;
        std::vector<V> incident(problem.n+1);
        std::vector<bool> live(clauses.size(),true);
        V degree(problem.n+1),fanout(problem.n+1),distance(problem.n+1,problem.n);
        for (size_t j=0;j<clauses.size();++j) {
            const auto& c=clauses[j];
            budget.add(c.size()+1);
            need(!c.empty() && c.size()<=truth::inputs_per_word+1);
            if (c.size()==1) {
                pins.push_back(c.front());
                distance[std::abs(c.front())]=0;
                continue;
            }
            for (int l:c) {
                incident[std::abs(l)].push_back(int(j));
                ++degree[std::abs(l)];
            }
        }
        // A parity equation may have several valid orientations. Prefer a
        // narrow fanout output at the deepest known level. This keeps the
        // heavily reused inputs of arithmetic cones as sources when possible.
        using Candidate=std::tuple<bool,int,int,int,int>;
        std::priority_queue<Candidate,std::vector<Candidate>,std::greater<>> todo;
        auto enqueue=[&](int v) {
            if (degree[v]>=2 && degree[v]<=64)
                todo.emplace(problem.projected(v),fanout[v],-distance[v],degree[v],v);
        };
        for (int v=1;v<=problem.n;++v) enqueue(v);

        V last(problem.n+1);
        while (!todo.empty()) {
            auto [visible,uses,depth,old,v]=todo.top();
            todo.pop();
            budget.add();
            if (degree[v]!=old || degree[v]==last[v]) continue;
            last[v]=degree[v];
            budget.add(incident[v].size());
            V args, ids;
            for (int j:incident[v]) if (live[j]) {
                ids.push_back(j);
                for (int x:clauses[j]) if (std::abs(x)!=v) args.push_back(std::abs(x));
            }
            std::sort(args.begin(),args.end());
            args.erase(std::unique(args.begin(),args.end()),args.end());
            if (args.empty() || args.size()>truth::inputs_per_word) continue;
            truth::Cofactors rule(v,args);
            for (int j:ids) need(rule.include(clauses[j]));
            if (!rule.functional()) continue;
            gates[v]={std::move(args),rule.when_true};
            order.push_back(v);
            for (int j:ids) {
                live[j]=false;
                for (int x:clauses[j]) --degree[std::abs(x)];
            }
            for (int u:gates[v].inputs) {
                ++fanout[u];
                distance[u]=std::min(distance[u],distance[v]+1);
                enqueue(u);
            }
        }
        need(!order.empty());
        // Every unrecovered clause must now be a constraint on source
        // variables alone. A partial decomposition retains each of them.
        for (unsigned j=0;j<clauses.size();++j) if (live[j] && clauses[j].size()>1) {
            need(partial && clauses[j].size()<=truth::inputs_per_word);
            residual.push_back(j);
        }
    }

    // Factor a pin predicate by exact Cartesian products. Every accepted
    // tuple lies in the product of its projections. Equal cardinality is
    // therefore a complete proof that no cross-condition was lost.
    void predicate(const V& inputs,Word bits) {
        const unsigned n=unsigned(inputs.size()), full=(1u<<n)-1;
        if (bits==truth::valid(n)) return;
        need(bits && n);
        for (unsigned mask=1;mask<full;mask+=2) {
            budget.add(std::popcount(bits)*n);
            Word image[2]={};
            for (Word rows=bits;rows;rows&=rows-1) {
                unsigned k[2]={},value[2]={};
                const unsigned row=std::countr_zero(rows);
                for (unsigned j=0;j<n;++j) {
                    unsigned side=(mask>>j)&1;
                    value[side]|=((row>>j)&1)<<k[side]++;
                }
                for (unsigned i=0;i<2;++i) image[i]|=Word(1)<<value[i];
            }
            if (std::popcount(image[0])*std::popcount(image[1])!=std::popcount(bits)) continue;
            V args[2];
            for (unsigned j=0;j<n;++j) args[(mask>>j)&1].push_back(inputs[j]);
            for (unsigned i=0;i<2;++i) predicate(args[i],image[i]);
            return;
        }
        // A virtual predicate has a unique pinned output and no weight.
        pins.push_back(int(gates.size()));
        gates.push_back({inputs,bits});
    }

    bool split() {
        fixed.resize(problem.n+1);
        std::vector<V> incident(problem.n+1);
        for (int v:order) for (int a:gates[v].inputs) incident[a].push_back(v);
        V todo=order;
        for (int x:pins) {
            if (fixed[std::abs(x)]==-x) return false;
            fixed[std::abs(x)]=x;
        }
        pins.clear();
        // Keep only values which occur in a live row of the complete gate
        // table. Every new pin is implied by the original constraints.
        auto force=[&](int v,bool b) {
            if (fixed[v]) return;
            fixed[v]=b?v:-v;
            if (!gates[v].inputs.empty()) todo.push_back(v);
            for (int u:incident[v]) todo.push_back(u);
        };
        for (size_t i=0;i<todo.size();++i) {
            int v=todo[i];
            const auto& g=gates[v];
            budget.add(1+g.inputs.size());
            Word rows=truth::valid(unsigned(g.inputs.size()));
            if (fixed[v]) rows&=fixed[v]>0?g.table:~g.table;
            for (unsigned j=0;j<g.inputs.size();++j) {
                int x=fixed[g.inputs[j]];
                if (x) rows&=x>0?truth::variable(j):~truth::variable(j);
            }
            if (!rows) return false;
            if (!(rows&g.table) || !(rows&~g.table)) force(v,(rows&g.table)!=0);
            for (unsigned j=0;j<g.inputs.size();++j) {
                Word m=truth::variable(j);
                if (!(rows&m) || !(rows&~m)) force(g.inputs[j],(rows&m)!=0);
            }
        }
        // Condition all remaining tables on the fixed coordinates. A
        // pinned output becomes a predicate. Unpinned outputs stay unique.
        V surviving;
        for (int v:order) {
            const auto& g=gates[v];
            V args;
            for (int a:g.inputs) if (!fixed[a]) args.push_back(a);
            Word table=0;
            for (unsigned i=0;i<(1u<<args.size());++i) {
                unsigned row=0,k=0;
                for (unsigned j=0;j<g.inputs.size();++j) {
                    int x=fixed[g.inputs[j]];
                    row|=(x?unsigned(x>0):((i>>k++)&1))<<j;
                }
                table|=((g.table>>row)&1)<<i;
            }
            if (fixed[v]) {
                if (fixed[v]<0) table^=truth::valid(unsigned(args.size()));
                predicate(args,table);
            } else {
                need(!args.empty());
                gates[v]={std::move(args),table};
                surviving.push_back(v);
            }
        }
        for (int j:residual) {
            V args;
            bool satisfied=false;
            unsigned bad=0;
            for (int l:problem.clauses[j]) {
                int v=std::abs(l);
                need(gates[v].inputs.empty());
                if (fixed[v]) satisfied|=fixed[v]==l;
                else {
                    if (l<0) bad|=1u<<args.size();
                    args.push_back(v);
                }
            }
            if (satisfied) continue;
            if (args.empty()) return false;
            Word ok=truth::valid(unsigned(args.size()))^(Word(1)<<bad);
            pins.push_back(int(gates.size()));
            gates.push_back({std::move(args),ok});
        }
        order=pins;
        order.insert(order.end(),surviving.begin(),surviving.end());
        return true;
    }

    // Internal projected gates depending only on visible sources are
    // determined by the counted tuple. A gate which can see a hidden input
    // needs a separate visible bit. So does one with unequal literal weights.
    template<class Constant,class Unconstrained>
    std::vector<Part> components(Constant constant,Unconstrained unconstrained) {
        const int n=int(gates.size())-1;
        std::vector<bool> active(n+1),hidden(n+1),observe(n+1);
        for (int v=1;v<=problem.n;++v)
            if (fixed[v] && problem.projected(v)) constant(v,fixed[v]>0);
        for (int v=1;v<=n;++v)
            hidden[v]=gates[v].inputs.empty() && !problem.projected(v);
        for (auto it=order.rbegin();it!=order.rend();++it) {
            int v=*it;
            for (int a:gates[v].inputs) if (hidden[a]) hidden[v]=true;
            if (!problem.projected(v)) continue;
            if (hidden[v] || problem.asymmetric(v)) {
                hidden[v]=false; // The observed bit itself is now visible.
                observe[v]=true;
                active[v]=true;
            } else if (!problem.weights.empty()) constant(v,false);
        }
        for (int x:pins) active[std::abs(x)]=true;
        DisjointSets sets(n+1);
        for (int v:order) if (active[v]) {
            for (int a:gates[v].inputs) {
                active[a]=true;
                sets.join(v,a);
            }
        }
        std::vector<Part> parts;
        V id(n+1,-1);
        auto part=[&](int v)->Part& {
            auto& index=id[sets.root(v)];
            if (index<0) {
                index=int(parts.size());
                parts.emplace_back();
            }
            return parts[index];
        };
        for (int v=1;v<=problem.n;++v) if (!fixed[v] && gates[v].inputs.empty()) {
            budget.add();
            if (active[v]) part(v).sources.push_back(v);
            else if (problem.projected(v)) unconstrained(v);
        }
        for (auto it=order.rbegin();it!=order.rend();++it) {
            int v=*it;
            if (active[v]) part(v).gates.push_back(v);
            if (observe[v]) part(v).observe.push_back(v);
        }
        for (int x:pins) part(std::abs(x)).pins.push_back(x);
        return parts;
    }
    std::vector<Part> components(mpq_class& factor) {
        unsigned free=0;
        auto parts=components([&](int v,bool b){factor*=problem.weight(v,b);},
                              [&](int v) {
                                  if (problem.weights.empty()) ++free;
                                  else factor*=problem.weight(v,false)+problem.weight(v,true);
                              });
        factor<<=free;
        return parts;
    }
};
    // Shannon expansion also works when different arguments share sources.
    inline int value(cut::Diagram& dd,const V& inputs,unsigned count,Word bits) {
        if (!bits) return 0;
        if (bits==truth::valid(count)) return 1;
        need(count>0);
        --count;
        int e=inputs[count];
        int a=value(dd,inputs,count,bits&truth::valid(count));
        int b=value(dd,inputs,count,bits>>(1u<<count));
        if (a==b) return a;
        return dd.land(dd.land(e^1,a)^1,dd.land(e,b)^1)^1;
    }

struct DiagramCount {
    const Net& net;
    const Problem& problem;
    const Part& part;
    V levels;
    std::vector<bool> hidden;
    cut::Diagram dd;
    explicit DiagramCount(const Net& model,const Part& p)
        : net(model),problem(net.problem),part(p),levels(p.sources),
          dd(net.budget,int(p.sources.size()+p.observe.size())) {}

    // Nearby input bits often feed the same carry/threshold at similar
    // distances. Ordering affects the diagram size but never equivalence.
    void arrange() {
        V depth(net.gates.size(),int(net.gates.size()));
        for (int p:part.pins) depth[std::abs(p)]=0;
        for (int v:part.observe) depth[v]=0;
        for (auto it=part.gates.rbegin();it!=part.gates.rend();++it) {
            for (int a:net.gates[*it].inputs)
                depth[a]=std::min(depth[a],depth[*it]+1);
        }
        levels.insert(levels.end(),part.observe.begin(),part.observe.end());
        DisjointSets linked(unsigned(net.gates.size()));
        for (int v:part.pins) {
            const auto& g=net.gates[std::abs(v)];
            if (g.inputs.size()==2)
                linked.join(g.inputs[0],g.inputs[1]);
        }
        // Keep short equality and implication constraints close together.
        std::stable_sort(levels.begin(),levels.end(),
                         [&](int a,int b){
                             int u=linked.root(a),v=linked.root(b);
                             return std::pair{depth[u],u}<std::pair{depth[v],v};
                         });
    }

    mpq_class run() {
        arrange();
        V wires(net.gates.size(),-1),observed(net.gates.size(),-1);
        bool has_hidden=false;
        for (int i=0;i<int(levels.size());++i) {
            int v=levels[i];
            if (net.gates[v].inputs.empty()) wires[v]=dd.variable(i);
            else observed[v]=dd.variable(i);
            hidden.push_back(!problem.projected(v));
            has_hidden|=hidden.back();
        }
        int edge=1;
        for (int v:part.gates) {
            const auto& g=net.gates[v];
            V args;
            for (int u:g.inputs) {
                need(wires[u]>=0);
                args.push_back(wires[u]);
            }
            wires[v]=value(dd,args,unsigned(args.size()),g.table);
            if (observed[v]>=0) {
                edge=dd.land(edge,dd.combine(wires[v],observed[v],true)^1);
                wires[v]=observed[v];
            }
        }
        for (int p:part.pins) {
            int e=wires[std::abs(p)];
            need(e>=0);
            edge=dd.land(edge,e^(p<0));
        }
        if (has_hidden) edge=dd.exists(edge,hidden);
        WeightTable weights;
        if (!problem.weights.empty()) {
            weights.reserve(levels.size());
            for (int v:levels) weights.push_back(problem.weights[v-1]);
        }
        return dd.measure(edge,hidden,weights);
    }
};

// Count a constraint joining two independent domains. Enumerate the side
// with few admissible assignments and feed only its boundary signals to a
// diagram over the other side. The assignment multiplicity stays exact.
struct Boundary {
    using Support=cut::Support;
    const Net& net;
    const Part& part;
    Budget budget;
    std::vector<Support> deps;
    V distance;
    int goal=0;
    Support right;
    V left_vars,right_vars,left_gates,right_gates,pa,pb;
    explicit Boundary(const Net& model,const Part& p)
        : net(model),part(p),budget{net.budget.deadline,320000000},
          deps(net.gates.size()),distance(net.gates.size(),int(net.gates.size())) {}

    int side(int v) const {
        auto s=deps[std::abs(v)];
        return (s&right).none()?0:(s&~right).none()?1:2;
    }
    void partition() {
        need(net.problem.weights.empty() && part.observe.empty());
        need(part.sources.size()<=124 && part.sources.size()>=2);
        for (unsigned i=0;i<part.sources.size();++i) {
            int v=part.sources[i];
            need(net.problem.projected(v));
            deps[v].set(i);
        }
        for (int v:part.gates)
            for (int a:net.gates[v].inputs) deps[v]|=deps[a];
        for (int pin:part.pins) {
            auto s=deps[std::abs(pin)];
            if (s.count()==part.sources.size()) {
                need(!goal);
                goal=pin;
            } else if (s.count()>right.count()) right=s;
        }
        need(goal && right.any());
        for (int v:part.sources) (side(v)?right_vars:left_vars).push_back(v);
        need(left_vars.size()<=62 && right_vars.size()<=62);
        for (int pin:part.pins) if (pin!=goal) {
            need(side(pin)!=2);
            (side(pin)?pb:pa).push_back(pin);
        }
        for (int v:part.gates) (side(v)?right_gates:left_gates).push_back(v);
        distance[std::abs(goal)]=0;
        for (auto it=part.gates.rbegin();it!=part.gates.rend();++it) {
            int v=*it;
            if (side(v)!=2) continue;
            for (int a:net.gates[v].inputs)
                distance[a]=std::min(distance[a],distance[v]+1);
        }
    }

    // One choice of a private input can make the complete goal constant.
    // Count that branch without evaluating any other private functions.
    std::pair<int,bool> guard() const {
        const auto& g=net.gates[std::abs(goal)];
        Word all=truth::valid(unsigned(g.inputs.size()));
        Word table=g.table^(goal<0?all:0);
        for (unsigned j=0;j<g.inputs.size();++j) {
            int v=g.inputs[j];
            if (side(v)!=0) continue;
            for (int b=0;b<=1;++b) {
                Word mask=(b?truth::variable(j):~truth::variable(j))&all;
                if (!(mask&table) || !(mask&~table)) return {b?-v:v,(mask&table)!=0};
            }
        }
        return {0,false};
    }

    void compile(cut::Diagram& dd,V& wires,const V& order) {
        for (int v:order) {
            V args;
            const auto& g=net.gates[v];
            for (int a:g.inputs) {
                need(wires[a]>=0);
                args.push_back(wires[a]);
            }
            wires[v]=value(dd,args,unsigned(args.size()),g.table);
        }
    }
    int require_pins(cut::Diagram& dd,const V& wires,const V& pins) {
        int result=1;
        for (int p:pins) {
            int e=wires[std::abs(p)];
            need(e>=0);
            result=dd.land(result,e^(p<0));
        }
        return result;
    }
    static Word simulate(const Definition& g,const std::vector<Word>& wires) {
        Word result=0;
        for (Word rows=g.table;rows;rows&=rows-1) {
            unsigned row=std::countr_zero(rows);
            Word line=~Word(0);
            for (unsigned j=0;j<g.inputs.size();++j) {
                Word x=wires[g.inputs[j]];
                line&=((row>>j)&1)?x:~x;
            }
            result|=line;
        }
        return result;
    }

    mpq_class run() {
        partition();
        auto [admit,constant]=guard();
        V depth(net.gates.size(),int(net.gates.size())),active;
        if (admit) depth[std::abs(admit)]=0;
        for (int p:pa) depth[std::abs(p)]=0;
        for (auto it=left_gates.rbegin();it!=left_gates.rend();++it)
            for (int a:net.gates[*it].inputs)
                depth[a]=std::min(depth[a],depth[*it]+1);
        for (int v:left_gates) if (depth[v]<int(net.gates.size())) active.push_back(v);
        std::stable_sort(left_vars.begin(),left_vars.end(),
                         [&](int a,int b){return depth[a]<depth[b];});
        cut::Diagram small(budget,V(left_vars.size()));
        V wires(net.gates.size(),-1);
        for (unsigned i=0;i<left_vars.size();++i) wires[left_vars[i]]=small.variable(i);
        // If the whole left cube fits, filter its pins in the simulator.
        // This avoids compiling potentially large nonlinear subfunctions.
        bool direct=left_vars.size()<=20;
        int basic=1,admitted=1;
        if (!direct) {
            compile(small,wires,active);
            basic=require_pins(small,wires,pa);
            admitted=admit?small.land(basic,require_pins(small,wires,{admit})):basic;
        }
        Word nl=small.models(basic);
        Word live=small.models(admitted);
        need(live<=2000000 && (left_gates.size()+1)*(live/64+1)<90000000);

        V priority(net.gates.size(),-1),variables=right_vars;
        for (int v:right_gates) if (side(v)==2) {
            for (int a:net.gates[v].inputs) {
                if (side(a)==0) {
                    if (priority[a]<0) variables.push_back(a);
                    priority[a]=std::max(priority[a],distance[v]+1);
                } else if (side(a)==1) {
                    for (int u:right_vars) if ((deps[u]&deps[a]).any())
                        priority[u]=std::max(priority[u],distance[v]+1);
                }
            }
        }
        need(variables.size()<=192);
        std::stable_sort(variables.begin(),variables.end(),
                         [&](int a,int b){return priority[a]<priority[b];});
        V params=variables;
        for (int& v:params) if (side(v)==1) v=0;
        cut::Diagram joint(budget,params);
        std::fill(wires.begin(),wires.end(),-1);
        for (unsigned i=0;i<variables.size();++i) wires[variables[i]]=joint.variable(i);
        compile(joint,wires,right_gates);
        int base=require_pins(joint,wires,pb);
        std::vector<Word> words(net.gates.size());
        Word nr=joint.models(base,words);
        int target=joint.land(base,require_pins(joint,wires,{goal}));
        mpz_class answer=0;
        if (constant) answer=mpz_class(static_cast<unsigned long>(nl-live))*static_cast<unsigned long>(nr);
        unsigned filled=0;
        auto consume=[&](){
            budget.check();
            for (int v:left_gates) words[v]=simulate(net.gates[v],words);
            Word mask=filled==64?~Word(0):(Word(1)<<filled)-1;
            for (int p:pa) mask&=p<0?~words[-p]:words[p];
            for (;mask;mask&=mask-1)
                answer+=static_cast<unsigned long>(joint.models(target,words,std::countr_zero(mask)));
            for (int v:left_vars) words[v]=0;
            filled=0;
        };
        auto store=[&](Word bits){
            for (unsigned j=0;j<left_vars.size();++j)
                words[left_vars[j]]|=((bits>>j)&1)<<filled;
            if (++filled==64) consume();
        };
        small.enumerate(admitted,0,0,store);
        if (filled) consume();
        return answer;
    }
};

// Some small but highly nonlinear supports give large intermediate BDDs.
// Compile the already proved functions to signed AND/XOR instructions, then
// simulate blocks of assignments. Collapse constants again on each prefix.
struct Packed {
    struct Op {int a,b; bool parity;};
    using Plane=std::array<Word,256>;
    struct alignas(64) Block { Plane bits; };
    std::vector<Op> ops;
    const Net& net;
    const Part& part;
    const int width;
    int output=0;
    Packed(const Net& model,const Part& p):net(model),part(p),width(int(p.sources.size())) {}

    // Wire 0 is false. A low-bit tag negates an edge. A generated wire is
    // either a source, an earlier instruction, or an alias of either.
    static int gate(std::vector<Op>& out,int base,int a,int b,bool parity) {
        if (parity) {
            if (a<2) return a^b;
            if (b<2) return b^a;
            if (a/2==b/2) return a^b;
        } else {
            if (!a || !b || a==(b^1)) return 0;
            if (a==1 || a==b) return b;
            if (b==1) return a;
        }
        out.push_back({a,b,parity});
        return 2*(base+int(out.size()));
    }
    int value(const V& inputs,unsigned count,Word bits) {
        if (!bits) return 0;
        if (bits==truth::valid(count)) return 1;
        need(count>0);
        --count;
        int e=inputs[count];
        int a=value(inputs,count,bits&truth::valid(count));
        int b=value(inputs,count,bits>>(1u<<count));
        if (a==b) return a;
        if (a==(b^1)) return gate(ops,width,e,a,true);
        a=gate(ops,width,e^1,a,false);
        b=gate(ops,width,e,b,false);
        return gate(ops,width,a^1,b^1,false)^1;
    }
    void compile() {
        need(width>=1 && width<=34 && part.observe.empty());
        const auto& p=net.problem;
        for (int v:part.sources) need(p.projected(v) && !p.asymmetric(v));
        V wires(net.gates.size(),-1),usage(width);
        std::vector<Word> support(net.gates.size());
        for (int i=0;i<width;++i) support[part.sources[i]]=Word(1)<<i;
        for (int v:part.gates) {
            for (int a:net.gates[v].inputs) support[v]|=support[a];
            for (int i=0;i<width;++i) usage[i]+=int((support[v]>>i)&1);
        }
        // Keep low-impact inputs in the packed block. High fanout inputs
        // become prefix constants and can simplify many instructions.
        V ids(width);
        std::iota(ids.begin(),ids.end(),0);
        std::stable_sort(ids.begin(),ids.end(),[&](int a,int b){return usage[a]<usage[b];});
        for (int i=0;i<width;++i) wires[part.sources[ids[i]]]=2*(i+1);
        for (int v:part.gates) {
            const auto& g=net.gates[v];
            V args;
            for (int u:g.inputs) {
                need(wires[u]>=0);
                args.push_back(wires[u]);
            }
            wires[v]=value(args,unsigned(args.size()),g.table);
            need(ops.size()<=50000);
        }
        output=1;
        for (int x:part.pins) {
            int e=wires[std::abs(x)];
            need(e>=0);
            output=gate(ops,width,output,e^(x<0),false);
        }
        need((Word(1)<<width)*ops.size()<=Word(1)<<45);
    }
    static void execute(const Op& op,const std::vector<Block>& memory,Plane& dst) {
        const auto& a=memory[op.a/2].bits;
        const auto& b=memory[op.b/2].bits;
        const Word x=Word(0)-(op.a&1), y=Word(0)-(op.b&1);
        if (op.parity) {
            for (size_t j=0;j<dst.size();++j) dst[j]=(a[j]^b[j])^(x^y);
        } else {
            for (size_t j=0;j<dst.size();++j) dst[j]=(a[j]^x)&(b[j]^y);
        }
    }

    mpq_class run() {
        compile();
        static constexpr int k=std::countr_zero(std::tuple_size_v<Plane>)+6;
        int low=std::min(width,k);
        std::vector<Block> memory(1+low+ops.size());
        for (int i=0;i<low;++i)
            for (size_t j=0;j<memory[i+1].bits.size();++j)
                memory[i+1].bits[j]=truth::variable(i,64*j);
        V index(1+width+ops.size());
        for (int i=1;i<=low;++i) index[i]=2*i;
        auto map=[&](int e){return index[e/2]^(e&1);};
        Word sum=0;
        std::vector<Op> reduced;
        reduced.reserve(ops.size());
        for (Word prefix=0;prefix<(Word(1)<<(width-low));++prefix) {
            net.budget.check();
            for (int i=low;i<width;++i) index[i+1]=int((prefix>>(i-low))&1);
            reduced.clear();
            int id=width;
            for (const auto& op:ops)
                index[++id]=gate(reduced,low,map(op.a),map(op.b),op.parity);
            int edge=map(output);
            if (edge<2) {sum+=Word(edge)<<k;continue;}
            id=low;
            for (const auto& op:reduced) execute(op,memory,memory[++id].bits);
            const auto& plane=memory[edge/2].bits;
            Word mask=Word(0)-(edge&1);
            for (Word v:plane) sum+=std::popcount(v^mask);
        }
        // Small formulas repeat equally in all the unused coordinates.
        if (width<k) sum>>=k-width;
        mpq_class result=mpz_class(static_cast<unsigned long>(sum));
        for (int v:part.sources) result*=net.problem.weight(v,false);
        return result;
    }
};

inline mpq_class count(Net& net,std::string& detail,bool allow_packed) {
    auto& budget=net.budget;
    const auto& p=net.problem;
    if (!net.split()) {
        detail="inconsistent gate pins";
        return mpq_class(0);
    }
    mpq_class answer=1;
    auto parts=net.components(answer);
    need(parts.size()*net.gates.size()<=100000000);
    int packed=0,cuts=0;
    for (const auto& part:parts) {
        if (answer==0) break;
        budget.check();
        if (part.gates.empty() && part.sources.size()==1 && part.pins.size()==1) {
            int v=part.sources.front();
            if (p.projected(v)) answer*=p.weight(v,part.pins.front()>0);
            continue;
        }
        try {
            answer*=DiagramCount(net,part).run();
        } catch (const Miss&) {
            need(sizeof(unsigned long)>=8);
            try {
                answer*=Boundary(net,part).run();
                ++cuts;
            } catch (const Miss&) {
                need(allow_packed);
                answer*=Packed(net,part).run();
                ++packed;
            }
        }
    }
    budget.check();
    detail="functional gates="+std::to_string(net.order.size())+
           " parts="+std::to_string(parts.size())+" packed="+std::to_string(packed)+" cuts="+std::to_string(cuts);
    return answer;
}

inline std::optional<mpq_class> solve(const Problem& p,Deadline end,std::string& detail) try {
    need(p.n>0 && p.n<=65536 && !p.clauses.empty() && p.clauses.size()<=250000);
    need((p.show.empty() || p.show.size()==size_t(p.n)) &&
         (p.weights.empty() || p.weights.size()==size_t(p.n)));
    Budget budget{end};
    budget.check();
    size_t bits=0;
    for (const auto& pair:p.weights) for (const auto& q:pair) {
        if (q==1) continue;
        bits+=mpz_sizeinbase(q.get_num_mpz_t(),2)+mpz_sizeinbase(q.get_den_mpz_t(),2);
        need(bits<=131072);
    }
    Net net(p,budget);
    net.peel();
    return count(net,detail,true);
} catch (const Miss&) {return {};}
  catch (const Limit&) {return {};}
  catch (const std::bad_alloc&) {return {};}
} // namespace functional

// The exact AND/XOR recognizer can find a different acyclic orientation
// from sink peeling. Translate its signed definitions once and share all
// subsequent propagation, decomposition and counting.
namespace cut {
inline Result solve(const Network& input,Deadline end,std::string& detail) try {
    if (sizeof(unsigned long)<8 || input.other.empty() || input.n>16000 ||
        input.gates.size()+input.xors.size()+128<size_t(input.n)) return {};
    Budget budget{std::min(end,std::chrono::steady_clock::now()+std::chrono::seconds(20)),
                  320000000};
    budget.check();
    Circuit model(input.n,budget);
    model.parse(input);
    functional::Problem p{input.n,{},{},{}};
    functional::Net net(p,budget);
    net.pins=std::move(model.pins);
    for (auto it=model.order.rbegin();it!=model.order.rend();++it) {
        int v=*it;
        auto [a,b,x,f]=model.gate[v];
        if (!a) continue;
        Word u=truth::variable(0)^(a<0?~Word(0):0);
        Word w=truth::variable(1)^(b<0?~Word(0):0);
        Word table=(x?u^w:u&w)^(f?~Word(0):0);
        net.gates[v]={{std::abs(a),std::abs(b)},table&truth::valid(2)};
        net.order.push_back(v);
    }
    mpq_class z=functional::count(net,detail,false);
    need(z.get_den()==1 && z>=0 && z<=(mpz_class(1)<<input.n));
    detail="oriented "+detail;
    return z.get_num();
} catch (const Miss&) {return {};}
  catch (const Limit&) {return {};}
  catch (const std::bad_alloc&) {return {};}
} // namespace cut

inline std::optional<mpq_class> projected(unsigned n,const Clauses& clauses,
    const std::vector<bool>& show,const WeightTable& weights,Deadline end,std::string& detail) {
    return functional::solve({int(n),clauses,show,weights},end,detail);
}
inline Result functional_count(unsigned n,const Clauses& clauses,Deadline end,std::string& detail) {
    if (auto z=projected(n,clauses,{},{},end,detail)) return z->get_num();
    return {};
}
} // namespace Structural::circuit
