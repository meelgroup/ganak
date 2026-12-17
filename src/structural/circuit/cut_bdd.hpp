// SPDX-License-Identifier: MIT
#pragma once
#include "network.hpp"
#include <bitset>
#include <tuple>

// Shared complemented-edge diagrams and the AND/XOR orientation pass.
namespace Structural::circuit::cut {
using Vec = std::vector<int>;
using Support = std::bitset<128>;
struct Node {
    int level, low, high;
    bool operator==(const Node&) const = default;
};
struct Hash {
    size_t operator()(Node n) const noexcept {
        Word a = Word(n.level) * 0x9e3779b9u + n.low;
        return size_t((a * 0x85ebca6b) ^ Word(n.high) * 0xc2b2ae35);
    }
};
// Edge 0 is false. A complemented edge has its low bit set.
class Diagram {
    Budget& budget;
    std::unordered_map<Node, int, Hash> table;
    std::unordered_map<Word, int> cache;
    unsigned node_limit=300000, cache_limit=850000;
    Vec positions;
    std::vector<Word> mass;
    std::vector<unsigned> stamp;
    unsigned epoch = 0;
    int make(int level, int lo, int hi) {
        if (lo == hi) return lo;
        int flip = lo & 1;
        Node n{level, lo ^ flip, hi ^ flip};
        auto [it, new_node] = table.emplace(n, 2 * int(nodes.size()));
        if (new_node) {
            need(nodes.size() < node_limit);
            nodes.push_back(n);
        }
        return it->second ^ flip;
    }
    int branch(int edge, int at, bool high) const {
        auto n = nodes[edge / 2];
        if (n.level != at) return edge;
        return (high ? n.high : n.low) ^ (edge & 1);
    }
    // suffix[i] counts only original summed inputs. When the diagram
    // skips a parameter, its value is already fixed by the left simulation.
    Word count(int edge, int begin, const std::vector<Word>& values, int lane) {
        if (edge < 2) return Word(edge) << suffix[begin];
        int i = edge / 2;
        const auto n = nodes[i];
        if (stamp[i] != epoch) {
            budget.add();
            int wire = positions[n.level];
            if (wire) {
                int pick = (values[wire] >> lane) & 1 ? n.high : n.low;
                mass[i] = count(pick, n.level + 1, values, lane);
            } else {
                mass[i] =
                    count(n.low, n.level + 1, values, lane) + count(n.high, n.level + 1, values, lane);
            }
            stamp[i] = epoch;
        }
        Word answer = mass[i] << (suffix[begin] - suffix[n.level]);
        return edge & 1 ? (Word(1) << suffix[begin]) - answer : answer;
    }

public:
    std::vector<Node> nodes;
    Vec suffix;
    explicit Diagram(Budget& b, Vec wires) : budget(b), positions(std::move(wires)) {
        int n = int(positions.size());
        nodes.push_back({n, 0, 0});
        suffix.resize(n + 1);
        for (int i = n; i-- > 0;) suffix[i] = suffix[i + 1] + (positions[i] == 0);
        need(suffix[0] <= 62 && n <= 192);
    }
    // A pure Boolean diagram can have more levels than fit in the
    // word-sized cut counter. Its caller supplies the summation domain.
    Diagram(Budget& b, int levels, unsigned node_cap=300000, unsigned cache_cap=850000)
        : budget(b), node_limit(node_cap), cache_limit(cache_cap) {
        need(node_limit>0 && node_limit<=100000000);
        need(levels>=0 && levels<=2048);
        nodes.push_back({levels, 0, 0});
    }
    // Between operations, reclaim every node unreachable from the
    // caller's live edges. Parent IDs follow child IDs. Renumber in
    // that order and preserve the complement bit on every reference.
    void compact(Vec& edges) {
        need(suffix.empty());
        Vec remap(nodes.size(),0);
        for (int e:edges) if (e>1) remap[e/2]=1;
        for (size_t i=nodes.size();i-- > 1;) if (remap[i]) {
            remap[nodes[i].low/2]=1;
            remap[nodes[i].high/2]=1;
        }
        remap[0]=0;
        cache.clear();
        table.clear();
        auto fix=[&](int e){return remap[e/2]^(e&1);};
        size_t used=1;
        for (size_t i=1;i<nodes.size();++i) if (remap[i]) {
            budget.add();
            auto node=nodes[i];
            node.low=fix(node.low);
            node.high=fix(node.high);
            remap[i]=int(2*used);
            nodes[used++]=node;
            table.emplace(node,remap[i]);
        }
        nodes.resize(used);
        for (auto& e:edges) if (e>=0) e=fix(e);
    }
    int exists(int edge,const std::vector<bool>& hidden) {
        need(hidden.size()==size_t(nodes.front().level));
        // Quantification does not commute with complementation. Cache each
        // signed edge separately and use only IDs from the original DAG.
        Vec memo(2*nodes.size(),-1);
        auto visit=[&](auto&& self,int e)->int {
            if (e<2) return e;
            int& result=memo[e];
            if (result>=0) return result;
            budget.add();
            const auto node=nodes[e/2];
            int a=self(self,node.low^(e&1)), b=self(self,node.high^(e&1));
            return result=hidden[node.level]?(land(a^1,b^1)^1):make(node.level,a,b);
        };
        return visit(visit,edge);
    }
    // Sum a projected diagram with exact signed literal weights. Call
    // exists() first if the edge still depends on a hidden level. Each
    // skipped visible level contributes w(false)+w(true), which can vanish
    // even when both branches have nonzero weight.
    mpq_class measure(int edge, const std::vector<bool>& hidden,
                      const std::vector<std::array<mpq_class,2>>& weights) {
        const int n=nodes.front().level;
        need((hidden.empty() || hidden.size()==size_t(n)) &&
             (weights.empty() || weights.size()==size_t(n)));
        auto visible=[&](int i){return hidden.empty() || !hidden[i];};
        Vec levels(n+1),zeros(n+1);
        std::vector<mpq_class> prefix(n+1,1);
        for (int i=0;i<n;++i) {
            levels[i+1]=levels[i]+int(visible(i));
            if (weights.empty()) continue;
            mpq_class total=1;
            if (visible(i)) total=weights[i][0]+weights[i][1];
            zeros[i+1]=zeros[i]+(total==0);
            prefix[i+1]=prefix[i];
            if (total!=0) prefix[i+1]*=total;
        }
        auto skip=[&](int a,int b)->mpq_class {
            if (a==b) return 1;
            if (weights.empty()) return mpq_class(1)<<(levels[b]-levels[a]);
            if (zeros[a]!=zeros[b]) return 0;
            return prefix[b]/prefix[a];
        };
        std::vector<mpq_class> memo(nodes.size());
        std::vector<bool> known(nodes.size());
        size_t storage=0;
        auto count=[&](auto&& self,int e,int start)->mpq_class {
            budget.add();
            if (!e) return 0;
            if (e==1) return skip(start,n);
            const int v=e/2;
            const auto node=nodes[v];
            int i=node.level;
            need(visible(i) && i>=start);
            if (!known[v]) {
                mpq_class low=self(self,node.low,i+1);
                mpq_class high=self(self,node.high,i+1);
                if (weights.empty()) memo[v]=low+high;
                else memo[v]=low*weights[i][0]+high*weights[i][1];
                storage+=mpz_sizeinbase(memo[v].get_num_mpz_t(),2)
                        +mpz_sizeinbase(memo[v].get_den_mpz_t(),2);
                need(storage<=536870912);
                known[v]=true;
            }
            mpq_class subtotal=skip(start,i)*memo[v];
            if (e&1) return skip(start,n)-subtotal;
            return subtotal;
        };
        return count(count,edge,0);
    }
    int variable(int i) { return make(i, 0, 1); }
    int land(int a, int b) {
        budget.add();
        if (a > b) std::swap(a, b);
        if (!a || a == (b ^ 1)) return 0;
        if (a == 1 || a == b) return b;
        Word key = (Word(a) << 32) | unsigned(b);
        auto it = cache.find(key);
        if (it != cache.end()) return it->second;
        int at = std::min(nodes[a / 2].level, nodes[b / 2].level);
        int l = land(branch(a, at, false), branch(b, at, false));
        int h = land(branch(a, at, true), branch(b, at, true));
        int edge = make(at, l, h);
        need(cache.size() < cache_limit);
        cache.emplace(key, edge);
        return edge;
    }
    int combine(int a, int b, bool parity) {
        if (!parity) return land(a, b);
        return land(land(a, b ^ 1) ^ 1, land(a ^ 1, b) ^ 1) ^ 1;
    }
    Word models(int edge, const std::vector<Word>& values = {}, int lane = 0) {
        need(!suffix.empty());
        if (mass.size() != nodes.size()) {
            stamp.resize(nodes.size());
            mass.resize(nodes.size());
        }
        ++epoch;
        return count(edge, 0, values, lane);
    }
    template <class Emit> void enumerate(int edge, int i, Word bits, Emit& emit) {
        if (!edge) return;
        if (i == int(positions.size())) {
            emit(bits);
            return;
        }
        enumerate(branch(edge, i, false), i + 1, bits, emit);
        enumerate(branch(edge, i, true), i + 1, bits | (Word(1) << i), emit);
    }
};
struct Gate {
    int a = 0, b = 0;
    bool parity = false, flip = false;
};
using Triple = std::array<int, 3>;
struct Circuit {
    Budget& time;
    int n;
    std::vector<Gate> gate;
    Vec fanout, pins, order;
    explicit Circuit(int count, Budget& t)
        : time(t), n(count), gate(n + 1), fanout(n + 1) {}
    void define(int x, Gate g) {
        need(!gate[x].a);
        gate[x] = g;
        ++fanout[abs(g.a)];
        ++fanout[abs(g.b)];
    }
    // A one-sided orientation heuristic only. Every accepted orientation is
    // checked for totality and acyclicity below.
    bool ancestor(int x, int v) {
        Vec todo{v};
        std::vector<bool> seen(n + 1);
        while (!todo.empty()) {
            time.add();
            int u = todo.back();
            todo.pop_back();
            if (u == x) return true;
            if (seen[u]) continue;
            seen[u] = true;
            if (gate[u].a) {
                todo.push_back(abs(gate[u].a));
                todo.push_back(abs(gate[u].b));
            }
        }
        return false;
    }
    void parse(const Network& net) {
        for (const auto& row : net.other) {
            need(row.size() == 1);
            pins.push_back(row.front());
        }
        need(!pins.empty() && net.xors.size() <= 192);
        for (const auto& [v, g] : net.gates) {
            need(g.inputs.size() == 2 && !g.parity);
            define(v, {g.inputs[0], g.inputs[1], false, g.output < 0});
        }
        std::vector<std::pair<Triple, bool>> parity;
        for (const auto& equation : net.xors) {
            bool bit = equation.count(0) != 0;
            need(equation.size() == 3 + unsigned(bit));
            Triple row{};
            std::copy_if(equation.begin(), equation.end(), row.begin(), [](int v) { return v != 0; });
            parity.emplace_back(row, bit);
        }
        // Preserve simple one-sided constraints when a symmetric pair is
        // also available as output. This affects cost only. Any orientation
        // must still pass the acyclicity and full coverage checks.
        Vec signs(n + 1);
        for (auto g : gate)
            if (g.a)
                for (int y : {g.a, g.b}) signs[abs(y)] |= y < 0 ? 2 : 1;
        auto score = [&](int v) { return std::tuple(fanout[v] != 0, signs[v] != 3, fanout[v]); };
        while (!parity.empty()) {
            // For an ambiguous parity chain, orient starting at an external
            // input. Prefer a cheap output that leaves a widely used input
            // free. Choosing by row order alone can block the next equation.
            int index = -1, pivot = -1;
            std::tuple<int, decltype(score(0)), int> best;
            for (int i = 0; i < int(parity.size()); i++) {
                Triple t = parity[i].first;
                int opts = 0, choice = -1, peak = 0;
                for (int j = 0; j < 3; j++) {
                    int x = t[j];
                    if (gate[x].a || ancestor(x, t[(j + 1) % 3]) || ancestor(x, t[(j + 2) % 3]))
                        continue;
                    opts++;
                    peak = std::max(peak, fanout[x]);
                    if (choice < 0 || score(x) < score(t[choice])) choice = j;
                }
                need(opts > 0);
                auto rank = std::tuple(opts, score(t[choice]), -peak);
                if (index < 0 || rank < best) {
                    best = rank;
                    index = i;
                    pivot = choice;
                }
                if (opts == 1) break;
            }
            auto [t, bit] = parity[index];
            define(t[pivot], {t[(pivot + 1) % 3], t[(pivot + 2) % 3], true, bit});
            parity.erase(parity.begin() + index);
        }
        std::vector<Vec> children(n + 1);
        Vec degree(n + 1);
        for (int v = 1; v <= n; v++) {
            auto g = gate[v];
            if (!g.a) {
                order.push_back(v);
                continue;
            }
            degree[v] = 2;
            children[abs(g.a)].push_back(v);
            children[abs(g.b)].push_back(v);
        }
        for (size_t i = 0; i < order.size(); i++)
            for (int w : children[order[i]])
                if (!--degree[w]) order.push_back(w);
        need(order.size() == size_t(n));
    }
};
} // namespace Structural::circuit::cut
