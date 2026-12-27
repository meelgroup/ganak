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
    ~BDD() { metrics.bdd += work; }
    int make(int v, int lo, int hi) {
        if (lo == hi) return lo;
        uint64_t key = (uint64_t(v)<<40) | (uint64_t(lo)<<20) | hi;
        auto [it, fresh] = unique.emplace(key, int(nodes.size()));
        if (fresh) {
            require(nodes.size() < 800'000);
            nodes.push_back({v,lo,hi});
            inverse.push_back(-1);
        }
        return it->second;
    }
    int neg(int a) {
        if (inverse[a] >= 0) return inverse[a];
        auto x = nodes[a];
        int b = make(x.var, neg(x.lo), neg(x.hi));
        inverse[a] = b;
        inverse[b] = a;
        return b;
    }
    int both(int a, int b) {
        require(++work <= 30'000'000);
        if (a > b) std::swap(a,b);
        if (a == 0 || a == b || inverse[a] == b) return a == b ? a : 0;
        if (a == 1) return b;
        uint64_t key = (uint64_t(a)<<20) | b;
        if (auto it = cache.find(key); it != cache.end()) return it->second;
        auto x = nodes[a], y = nodes[b];
        int v = std::min(x.var,y.var);
        int lo = both(x.var==v ? x.lo:a, y.var==v ? y.lo:b);
        int hi = both(x.var==v ? x.hi:a, y.var==v ? y.hi:b);
        require(cache.size() < 2'000'000);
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
    int read(int x) {
        int a = val[abs(x)];
        require(a >= 0);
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
    Certificate(const Wiring &wiring, Metrics &m) : BDD(m), r(wiring), val(r.c.n+2,-1) {
        const auto &c = r.c;
        auto input = [&](int x) {
            require(val[abs(x)] == -1);
            int p = make(vars++, 0, 1);
            val[abs(x)] = x > 0 ? p : neg(p);
        };
        val[c.n+1] = 1;
        for (int i = 0; i < r.w; ++i) {
            input(r.latent[i]);
            for (const auto &a : r.input) input(a[i]);
        }
        // Each one-unknown clause forces a polarity on the region where
        // all its known literals are false. Complementary regions prove
        // uniqueness. The final tautology checks prove existence.
        for (int round = 0; round < 128; ++round) {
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
        require(formula(c.base) == 1);
    }
    void check_links() {
        const auto &c = r.c;
        const auto &l = c.l;
        auto verify = [&](int g,const Row &a,const Row &b) {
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
                require(formula(cs) == equal(a,b));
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

    Op infer(const Row &word, const Row &ports) {
        require(r.w >= 3);
        Op op;
        op.arity = unsigned(ports.size());
        std::vector<Row> args;
        for (int i : ports) args.push_back(r.input[i]);
        if (args.empty()) args.push_back(r.latent);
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
