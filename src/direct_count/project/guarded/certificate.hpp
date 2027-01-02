// SPDX-License-Identifier: MIT
#pragma once

#include "moments.hpp"
#include "wiring.hpp"

namespace GanakInt::guarded::detail::schedule {
// A bounded ROBDD checker. Every claim about a guessed bit wiring or
// transducer must hold identically over *all* values of the free inputs.
struct BDD {
    struct Node { int var, lo, hi; };
    std::vector<Node> nodes{{INT_MAX,0,0},{INT_MAX,1,1}};
    Row inverse{1,0};
    std::unordered_map<uint64_t,int> unique, cache;
    uint64_t work = 0;
    Metrics &metrics;
    explicit BDD(Metrics &m) : metrics(m) {}
    void charge(uint64_t n = 1) {
        metrics.charge(metrics.bdd, n);
        work += n;
        require(work <= 30'000'000, "bdd-work-limit");
    }
    int make(int v, int lo, int hi) {
        if (lo == hi) return lo;
        uint64_t key = (uint64_t(v)<<40) | (uint64_t(lo)<<20) | hi;
        auto [it, fresh] = unique.emplace(key, int(nodes.size()));
        if (fresh) {
            require(nodes.size() < 800'000, "bdd-nodes");
            nodes.push_back({v,lo,hi});
            inverse.push_back(-1);
        }
        return it->second;
    }
    int neg(int a) {
        if (inverse[a] >= 0) return inverse[a];
        charge();
        auto x = nodes[a];
        int b = make(x.var, neg(x.lo), neg(x.hi));
        inverse[a] = b;
        inverse[b] = a;
        return b;
    }
    int both(int a, int b) {
        charge();
        if (a > b) std::swap(a,b);
        if (a == 0 || a == b || inverse[a] == b) return a == b ? a : 0;
        if (a == 1) return b;
        uint64_t key = (uint64_t(a)<<20) | b;
        if (auto it = cache.find(key); it != cache.end()) return it->second;
        auto x = nodes[a], y = nodes[b];
        int v = std::min(x.var,y.var);
        int lo = both(x.var==v ? x.lo:a, y.var==v ? y.lo:b);
        int hi = both(x.var==v ? x.hi:a, y.var==v ? y.hi:b);
        require(cache.size() < 2'000'000, "bdd-cache-limit");
        return cache[key] = make(v,lo,hi);
    }
    int either(int a, int b) { return neg(both(neg(a),neg(b))); }
    bool evaluate(int u, const Row &values) const {
        while (u >= 2) {
            const auto &x = nodes[u];
            u = values[x.var] ? x.hi : x.lo;
        }
        return u;
    }
};

struct Certificate : BDD {
    const Wiring &r;
    Row val;
    int vars = 0;
    Row results;
    int read(int x) {
        int a = val[abs(x)];
        require(a >= 0, "unforced-wire");
        return x > 0 ? a : neg(a);
    }
    int formula(const Clauses &cs) {
        int all = 1;
        for (const auto &cl : cs) {
            int any = 0;
            for (int x : cl) any = either(any, read(x));
            all = both(all, any);
        }
        return all;
    }
    int equal(const Row &a, const Row &b) {
        int same = 1;
        for (int i = 0; i < r.w; ++i) {
            int x = read(a[i]), y = read(b[i]);
            same = both(same, either(both(x,y),both(neg(x),neg(y))));
        }
        return same;
    }
    // A gate can be forced by different short implications in disjoint
    // input regions. Keep sound sufficient regions for both polarities
    // even before their union covers every input. An implication fires
    // only where every other literal is already known false.
    void propagate_regions() {
        std::vector<const Row *> pending;
        for (const auto &cl : r.c.base)
            if (std::any_of(cl.begin(),cl.end(),[&](int x) { return val[abs(x)] < 0; }))
                pending.push_back(&cl);
        if (pending.empty()) return;
        Row pos(r.c.n+1), negs(r.c.n+1);
        for (int round = 0; round < 128; ++round) {
            bool changed = false;
            for (auto cl : pending) {
                charge(cl->size()+1);
                for (int x : *cl) if (val[abs(x)] < 0) {
                    int region = 1;
                    for (int y : *cl) if (y != x) {
                        int v = abs(y);
                        region = both(region, val[v] >= 0 ? read(-y) : (y > 0 ? negs : pos)[v]);
                        if (!region) break;
                    }
                    auto &part = (x > 0 ? pos : negs)[abs(x)];
                    int updated = either(region,part);
                    changed |= updated != part;
                    part = updated;
                }
            }
            if (!changed) break;
        }
        for (int v = 1; v <= r.c.n; ++v)
            if (val[v] < 0 && inverse[pos[v]] == negs[v]) val[v] = pos[v];
    }
    Certificate(const Wiring &wiring, Metrics &m) : BDD(m), r(wiring), val(r.c.n+2,-1) {
        const auto &c = r.c;
        auto input = [&](int x) {
            require(val[abs(x)] == -1);
            int p = make(vars++, 0, 1);
            val[abs(x)] = x > 0 ? p : neg(p);
        };
        val[c.n+1] = 1;
        for (int i = 0; i < r.w; ++i) {
            if (!r.latent.empty()) {
                input(r.latent[i]);
                results.push_back(make(vars++,0,1));
            }
            for (const auto &a : r.input) input(a[i]);
        }
        // Each one-unknown clause forces a polarity on the region where
        // all its known literals are false. Complementary regions prove
        // uniqueness. The final tautology checks prove existence.
        size_t scan = c.n + c.base.size();
        for (const auto &cl : c.base) scan += cl.size();
        for (int round = 0; round < 128; ++round) {
            metrics.charge(metrics.bdd, scan);
            Row pos(c.n+1), negs(c.n+1);
            for (const auto &cl : c.base) {
                int unit = 0, free = 0;
                for (int x : cl) if (val[abs(x)] < 0) { unit = x; ++free; }
                if (free != 1) continue;
                int region = 1;
                for (int x : cl) if (x != unit) region = both(region,read(-x));
                auto &f = (unit > 0 ? pos : negs)[abs(unit)];
                f = either(f,region);
            }
            bool changed = false;
            for (int x = 1; x <= c.n; ++x) if (val[x] < 0 && inverse[pos[x]] == negs[x]) {
                val[x] = pos[x];
                changed = true;
            }
            if (!changed) break;
        }
        propagate_regions();
        require(formula(c.base) == 1, "restricted-inputs");
        if (m.count_all) {
            // Also cover inactive tests, including impossible self-links.
            for (const auto &cs : c.test) for (const auto &cl : cs)
                for (int x : cl) require(val[abs(x)] >= 0, "unforced-wire");
        }
    }
    // A permutation of signed CNF IDs has no meaning across components.
    // Compare the recovered order in the common coordinates of each
    // operator's ports. A reduced BDD node depends on its tested variable
    // and the union of both children's supports. Children precede parents.
    // Two carry chains with opposite orders therefore disagree even when
    // sorting either chain's probe scores alone would give w, ..., 1.
    std::vector<uint64_t> lane_dependencies() {
        std::vector<uint64_t> result;
        for (int j = 0; j < r.c.l.inputs(); ++j) {
            metrics.charge(metrics.bdd, nodes.size() + vars);
            std::vector<uint64_t> lane(vars), support(nodes.size());
            for (int i = 0; i < r.w; ++i)
                lane[nodes[val[abs(r.input[j][i])]].var] = uint64_t(1) << i;
            for (size_t i = 2; i < nodes.size(); ++i) {
                const auto &v = nodes[i];
                support[i] = lane[v.var] | support[v.lo] | support[v.hi];
            }
            for (int x : r.output[r.c.l.owner[j]]) {
                int id = val[abs(x)]; // negation preserves support
                require(id >= 0, "unforced-wire");
                result.push_back(support[id]);
            }
        }
        return result;
    }
    void check_links() {
        const auto &c = r.c;
        const auto &l = c.l;
        auto verify = [&](int g,const Row &a,const Row &b) {
            if (g == Layout::forbidden) return;
            if (g == Layout::unconditional) {
                require(equal(a,b) == 1);
                return;
            }
            require(!l.always[g]);
            // Avoid constructing a large BDD if the bit equalities are
            // already present literally, including aliases and constants.
            std::set<Row> expected;
            auto clause = [&](int x, int y) {
                if (x == c.n+1 || y == c.n+1 || x == -y) return;
                Row cl;
                if (x != -c.n-1) cl.push_back(x);
                if (y != -c.n-1 && y != x) cl.push_back(y);
                std::sort(cl.begin(),cl.end());
                expected.insert(cl);
            };
            for (int i = 0; i < r.w; ++i) {
                clause(-a[i],b[i]);
                clause(a[i],-b[i]);
            }
            const auto &cs = c.test[g];
            if (expected != std::set<Row>(cs.begin(),cs.end()))
                require(formula(cs) == equal(a,b), "link-mismatch");
        };
        for (int i = 0; i < l.inputs(); ++i) {
            for (int j = 0; j < i; ++j)
                verify(l.operand_link(i,j), r.input[i], r.input[j]);
            for (int k = 0; k < l.count(); ++k) if (l.owner[i] != k)
                verify(l.result_link(i,k), r.input[i], r.output[k]);
        }
        for (int k = 0; k < l.count(); ++k)
            verify(l.output[k], r.output[k], r.goal);
    }

    // Verify that fixing this particular latent input forces every goal
    // bit. Refuse the shortcut if any other wire still occurs on the path.
    bool witnesses(uint64_t input, uint64_t output) {
        Row values(vars, -1);
        for (int i = 0; i < r.w; ++i)
            values[nodes[read(r.latent[i])].var] = (input>>i) & 1;
        for (int i = 0; i < r.w; ++i) {
            int u = read(r.goal[i]);
            while (u >= 2) {
                const auto &x = nodes[u];
                if (values[x.var] < 0) return false;
                u = values[x.var] ? x.hi : x.lo;
            }
            if (unsigned(u) != ((output>>i)&1)) return false;
        }
        return true;
    }

    // Build the exact target relation. Order fresh output variables
    // immediately after the associated input bit. When advancing a
    // layer, any dependency on operand wires makes the check fail.
    Goal goal_relation() {
        require(!r.latent.empty());
        int eq = 1;
        for (int i = 0; i < r.w; ++i) {
            int x = results[i], y = read(r.goal[i]);
            eq = both(eq, either(both(x,y),both(neg(x),neg(y))));
        }
        auto restrict_bit = [&](int f, int variable, bool bit) {
            const auto &node = nodes[f];
            require(node.var >= variable);
            if (node.var > variable) return f;
            return bit ? node.hi : node.lo;
        };
        Goal goal;
        Row current{eq};
        for (int i = 0; i < r.w; ++i) {
            auto &layer = goal.steps.emplace_back();
            int a = nodes[read(r.latent[i])].var;
            int b = nodes[results[i]].var;
            Row next;
            for (size_t j = 0; j < current.size(); ++j) {
                for (int pair = 0; pair < 4; ++pair) {
                    int residual = restrict_bit(current[j],a,pair & 2);
                    residual = restrict_bit(residual,b,pair & 1);
                    auto &dest = layer[j][pair];
                    if (residual == 0) { dest = Goal::reject; continue; }
                    auto it = std::find(next.begin(),next.end(),residual);
                    dest = uint8_t(it - next.begin());
                    if (it == next.end()) next.push_back(residual);
                    require(next.size() <= layer.size());
                }
            }
            current = std::move(next);
        }
        require(current == Row{1});
        return goal;
    }
    uint64_t constant(const Row &word) {
        uint64_t value = 0;
        for (int i = 0; i < r.w; ++i) {
            int bit = read(word[i]);
            require(bit <= 1);
            value |= uint64_t(bit) << i;
        }
        return value;
    }
    Op infer(const Row &word, const Row &ports) {
        require(r.w >= 3);
        Op op;
        op.arity = unsigned(ports.size());
        std::vector<Row> args;
        for (int i : ports) args.push_back(r.input[i]);
        if (args.empty()) { require(!r.latent.empty()); args.push_back(r.latent); }
        unsigned choices = 1u << args.size();
        // Discover the two states by the truth table of their next
        // output. This step only conjectures a transition function.
        auto signature = [&](const Row &prefix) {
            Row values(vars);
            auto put = [&](size_t i, int bits) {
                for (size_t j = 0; j < args.size(); ++j)
                    values[nodes[read(args[j][i])].var] = (bits >> j) & 1;
            };
            for (size_t i = 0; i < prefix.size(); ++i) put(i,prefix[i]);
            int table = 0;
            for (unsigned u = 0; u < choices; ++u) {
                put(prefix.size(),u);
                table |= int(evaluate(read(word[prefix.size()]),values)) << u;
            }
            return table;
        };
        Row sig{signature({})};
        Clauses prefix(1);
        for (size_t s = 0; s < sig.size(); ++s) {
            for (unsigned u = 0; u < choices; ++u) {
                Row p = prefix[s];
                p.push_back(int(u));
                int x = signature(p);
                if (sig.size() == 1 && x != sig[0]) {
                    sig.push_back(x);
                    prefix.push_back(p);
                }
                unsigned t = x != sig[0];
                require(sig[t] == x);
                op.step[s][u] = 2*t + ((sig[s] >> u)&1);
            }
        }
        // Replay the recurrence symbolically, including all carry bits.
        int carry = 0;
        for (int i = 0; i < r.w; ++i) {
            int bit = 0, next = 0;
            for (unsigned s : {0u,1u}) for (unsigned u = 0; u < choices; ++u) {
                int region = s ? carry : neg(carry);
                for (size_t j = 0; j < args.size(); ++j)
                    region = both(region,read(((u>>j)&1) ? args[j][i] : -args[j][i]));
                if (op.step[s][u] & 1) bit = either(bit,region);
                if (op.step[s][u] & 2) next = either(next,region);
            }
            require(bit == read(word[i]));
            carry = next;
        }
        return op;
    }
};
} // namespace GanakInt::guarded::detail::schedule
