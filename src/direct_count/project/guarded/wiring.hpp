// SPDX-License-Identifier: MIT
#pragma once

#include "domain.hpp"

namespace GanakInt::guarded::detail::schedule {
// Infer a permutation of instructions. Operand selectors must range over
// every earlier slot, with replacement. Equalities are read from the
// tables, so a separate permutation of each domain is harmless.
struct Layout {
    Row producers, operands;
    Row output, owner;
    std::vector<Row> ports;
    std::vector<Row> links;
    Mask always;
    int count() const { return int(producers.size()); }
    int inputs() const { return int(operands.size()); }
    static int index(const Mask &a) {
        require(a.count() == 1);
        for (int j = 0; j < int(a.size()); ++j) if (a[j]) return j;
        throw Decline{};
    }
    static Row values(Domain d) {
        Row v;
        for (; d; d &= d-1) v.push_back(std::countr_zero(d));
        return v;
    }
    explicit Layout(const CSP &p) : links(p.n(), Row(p.n(), -1)) {
        Row other;
        std::map<int,Row> groups;
        for (int i = 0; i < p.n(); ++i) {
            int active = 0;
            for (int a : values(p.domain[i])) active += p.unary[i][a].any();
            if (active == 1) groups[std::popcount(p.domain[i])].push_back(i);
        }
        for (const auto &[n,g] : groups)
            if (n == int(g.size()) && n >= 3 && n <= 14) producers = g;
        int n = count();
        require(n >= 3);
        auto allowed = [&](int i, int j, int a, int b) {
            return (p.pairs[i][j].allow[a] >> b) & 1;
        };
        auto mask = [&](int i, int j, int a, int b) {
            const auto &edge = p.pairs[i][j];
            return edge.guarded ? edge.guards[a][b] : Mask{};
        };
        auto producer = [&](int i) {
            return std::find(producers.begin(), producers.end(), i) != producers.end();
        };
        for (int i = 0; i < p.n(); ++i) if (!producer(i)) {
            if (std::popcount(p.domain[i]) == n) operands.push_back(i);
            else other.push_back(i);
        }
        require(inputs() >= 3 && other.size() <= 1);
        int root = producers.front();
        std::vector<Row> order(p.n());
        order[root] = values(p.domain[root]);
        Row active = producers;
        active.insert(active.end(), operands.begin(), operands.end());
        for (int i : active) if (i != root) {
            Domain used = 0;
            for (int a : order[root]) {
                int match = -1;
                for (int b : values(p.domain[i])) {
                    bool eq = producer(i) ? !allowed(root,i,a,b) : mask(root,i,a,b).any();
                    if (eq) { require(match < 0); match = b; }
                }
                require(match >= 0);
                used |= Domain(1) << match;
                order[i].push_back(match);
            }
            require(used == p.domain[i]);
        }
        // A possible extra selector may have a single private slot.
        // Every other value must conflict with whichever instruction
        // occupies a particular position of the permutation.
        for (int i : other) {
            bool forced = false;
            for (int b : values(p.domain[i])) {
                bool impossible = false, unrestricted = true;
                for (int t = 0; t < n; ++t) {
                    bool all = true;
                    for (int j : producers) all &= !allowed(i,j,b,order[j][t]);
                    impossible |= all;
                    for (int j : active)
                        unrestricted &= allowed(i,j,b,order[j][t]) && mask(i,j,b,order[j][t]).none();
                }
                if (!impossible) {
                    require(unrestricted && !forced);
                    forced = true;
                    always |= p.unary[i][b];
                }
            }
            require(forced);
        }
        Row rank;
        for (int i : producers) for (int j : producers) if (i != j) {
            for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) {
                require(allowed(i,j,order[i][a],order[j][b]) == unsigned(a != b));
                if (a != b) require(mask(i,j,order[i][a],order[j][b]).none());
            }
        }
        ports.resize(n);
        for (int i : operands) {
            for (int a : order[i]) require(p.unary[i][a].none());
            int src = -1;
            for (int j : active) if (j != i) {
                int guard = -1;
                Row sizes(n);
                for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) {
                    int x = order[i][a], y = order[j][b];
                    auto g = mask(i,j,x,y);
                    if (a == b) {
                        if (guard < 0) guard = index(g);
                        else require(guard == index(g));
                    } else require(g.none());
                    sizes[b] += allowed(i,j,x,y);
                }
                links[i][j] = guard;
                if (std::all_of(sizes.begin(), sizes.end(), [n](int k) { return k == n; })) continue;
                require(producer(j) && src < 0);
                src = int(std::find(producers.begin(), producers.end(), j) - producers.begin());
                if (rank.empty()) {
                    rank = sizes;
                    Row sorted = sizes;
                    std::sort(sorted.begin(), sorted.end());
                    for (int v = 0; v < n; ++v) require(sorted[v] == v);
                }
                for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b)
                    require(allowed(i,j,order[i][a],order[j][b]) == unsigned(rank[a] < rank[b]));
            }
            require(src >= 0);
            ports[src].push_back(inputsIndex(i));
            require(ports[src].size() <= 2);
            owner.push_back(src);
        }
        for (int i : producers) {
            for (int a = 0; a < n; ++a) {
                auto g = p.unary[i][order[i][a]];
                if (rank[a] == n-1) output.push_back(index(g));
                else require(g.none());
            }
        }
    }
    int inputsIndex(int i) const {
        return int(std::find(operands.begin(),operands.end(),i) - operands.begin());
    }
    int operand_link(int i, int j) const { return links[operands[i]][operands[j]]; }
    int result_link(int i, int k) const { return links[operands[i]][producers[k]]; }
};

struct Circuit {
    const Layout &l;
    Clauses base;
    std::vector<Clauses> test;
    int n;
    Circuit(const Layout &layout, const CSP &c, int vars, Metrics &metrics)
        : l(layout), test(c.assumptions.size()), n(vars) {
        Aliases a(n + 1);
        auto raw = c.residual;
        for (size_t j = 0; j < test.size(); ++j)
            if (l.always[j]) raw.push_back({c.assumptions[j]});
        Formula fixed(n, std::move(raw), a);
        CSP tmp;
        tmp.residual.assign(fixed.rows.begin(), fixed.rows.end());
        Row ids;
        for (size_t j = 0; j < test.size(); ++j) if (!l.always[j]) {
            int x = a.get(c.assumptions[j]);
            require(abs(x) <= n);
            ids.push_back(int(j));
            tmp.assumptions.push_back(x);
        }
        Residual r(tmp, n, true);
        metrics.resolution += r.work;
        for (const auto &cl : r.pool) if (!cl.empty()) {
            if (cl.front() < -n) {
                int j = ids[-cl.front()-n-1];
                test[j].emplace_back(cl.begin()+1, cl.end());
            } else base.push_back(cl);
        }
    }
};

struct Wiring {
    const Circuit &c;
    int w;
    std::vector<Row> input, output;
    Row latent, goal;
    static Row units(const Clauses &cs) {
        Row r;
        for (const auto &cl : cs) { require(cl.size() == 1); r.push_back(-cl[0]); }
        return r;
    }
    // Read a candidate right-hand word from clauses asserting equality.
    // These are guesses only. The circuit checker verifies every bit.
    static Row rhs(const Row &lhs, const Clauses &cs, int one) {
        Row r;
        for (int x : lhs) {
            int y = 0;
            for (const auto &cl : cs) {
                if (std::find(cl.begin(),cl.end(),x) != cl.end()) {
                    if (cl.size() == 1) y = one;
                    else if (cl.size() == 2) y = -(cl[0] == x ? cl[1] : cl[0]);
                }
                if (cl.size() == 1 && cl[0] == -x) y = -one;
            }
            if (!y) return {};
            r.push_back(y);
        }
        return r;
    }
    Wiring(const Circuit &data, int zero, uint64_t &work) : c(data) {
        const auto &l = c.l;
        Aliases ties(c.n);
        for (int i = 0; i < l.inputs(); ++i) {
            input.push_back(units(c.test[l.result_link(i,zero)]));
            for (int j = 0; j < i; ++j)
                for (const auto &cl : c.test[l.operand_link(i,j)])
                    if (cl.size() == 2) ties.join(cl[0], -cl[1]);
        }
        w = int(input.front().size());
        require(w > 0 && w <= 64);
        for (auto &row : input) {
            require(int(row.size()) == w);
            std::sort(row.begin(), row.end(), [&](int a, int b) { return ties.get(a) < ties.get(b); });
        }
        for (int k = 0; k < l.count(); ++k) {
            Row word;
            for (int i = 0; i < l.inputs() && word.empty(); ++i)
                if (l.owner[i] != k)
                    word = rhs(input[i], c.test[l.result_link(i,k)], c.n+1);
            require(!word.empty());
            if (abs(word[0]) <= c.n) {
                if (l.ports[k].empty() && latent.empty()) latent = word;
                if (!l.ports[k].empty() && goal.empty()) goal = rhs(word, c.test[l.output[k]], c.n+1);
            }
            output.push_back(std::move(word));
        }
        require(!latent.empty() && !goal.empty());
        // A bad guess at lane order can only cause a decline. Look
        // for carry dependencies. Earlier lanes can affect more output
        // bits when we toggle one input bit at a time.
        Row order(w), score(w);
        std::iota(order.begin(), order.end(), 0);
        auto probe = [&](const Row &in, const Row &out, bool ones) {
            auto evaluate = [&](int bit) {
                Row val(c.n+2);
                val[c.n+1] = 1;
                for (int x : latent) val[abs(x)] = -sign(x);
                for (const auto &row : input)
                    for (int x : row) val[abs(x)] = ones ? sign(x) : -sign(x);
                for (int i = 0; i < w; ++i) val[abs(in[i])] = (i == bit ? 1 : -1) * sign(in[i]);
                for (int round = 0; round < 128; ++round) {
                    bool changed = false;
                    for (const auto &cl : c.base) {
                        work += 1 + cl.size();
                        require(work <= 200'000'000);
                        int free = 0, unit = 0;
                        for (int x : cl) {
                            if (val[abs(x)] == sign(x)) { free = 2; break; }
                            if (!val[abs(x)]) { unit = x; ++free; }
                        }
                        if (free == 1) { val[abs(unit)] = sign(unit); changed = true; }
                    }
                    if (!changed) break;
                }
                Row result;
                for (int x : out) result.push_back(sign(x) * val[abs(x)]);
                return result;
            };
            auto base = evaluate(-1);
            std::set<int> distinct;
            for (int bit = 0; bit < w; ++bit) {
                auto values = evaluate(bit);
                score[bit] = 0;
                for (int i = 0; i < w; ++i) score[bit] += values[i] != base[i];
                if (!distinct.insert(score[bit]).second) return false;
            }
            return true;
        };
        bool ordered = probe(latent,goal,false);
        for (int i = 0; i < l.inputs() && !ordered; ++i) {
            const auto &out = output[l.owner[i]];
            ordered = probe(input[i],out,false) || probe(input[i],out,true);
        }
        if (ordered) std::sort(order.begin(),order.end(),[&](int a, int b) { return score[a] > score[b]; });
        auto permute = [&](Row &r) {
            Row t;
            for (int i : order) t.push_back(r[i]);
            r = std::move(t);
        };
        for (auto &r : input) permute(r);
        for (auto &r : output) permute(r);
        permute(latent);
        permute(goal);
    }
};
} // namespace GanakInt::guarded::detail::schedule
