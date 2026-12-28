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
    std::vector<Row> slots;
    static constexpr int forbidden = -2, unconditional = -1;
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
        // A selector links every other selector and every instruction.
        // Producers link only selectors. The checks below verify the guess.
        Row degree(p.n());
        for (int i = 0; i < p.n(); ++i)
            for (const auto &edge : p.pairs[i]) degree[i] += edge.guarded;
        int maximum = *std::max_element(degree.begin(),degree.end());
        for (int i = 0; i < p.n(); ++i) {
            if (!degree[i]) other.push_back(i);
            else if (degree[i] == maximum) operands.push_back(i);
            else producers.push_back(i);
        }
        int n = count();
        require(n >= 3 && n <= 14 && inputs() >= 3 && other.size() <= 1);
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
        // A source has no operands and hence every selector can link
        // to it. Use one complete selector as the common reference
        // even when a unary table excludes the source from the last slot.
        auto it = std::find_if(producers.begin(), producers.end(), [&](int i) {
            return degree[i] == inputs();
        });
        require(it != producers.end());
        int root = *it, anchor = operands.front();
        Row active = producers;
        active.insert(active.end(), operands.begin(), operands.end());
        std::vector<Row> order(p.n());
        order[anchor] = values(p.domain[anchor]);
        require(int(order[anchor].size()) == n);
        auto align = [&](int ref, int i) {
            Domain used = 0;
            bool distinct = producer(ref) && producer(i);
            for (int a : order[ref]) {
                int match = -1;
                for (int b = 0; b < p.size(i); ++b) {
                    if (!producer(i) && !(p.domain[i] & (Domain(1) << b))) continue;
                    bool eq = distinct ? !allowed(ref,i,a,b) : mask(ref,i,a,b).any();
                    if (eq) { require(match < 0); match = b; }
                }
                require(match >= 0);
                used |= Domain(1) << match;
                order[i].push_back(match);
            }
            require(std::popcount(used) == n);
            // Extra domain values must lack support in a hard relation.
            for (int b : values(p.domain[i] & ~used)) {
                bool impossible = false;
                for (int j : active) if (i != j)
                    impossible |= !(p.pairs[i][j].allow[b] & p.domain[j]);
                require(impossible);
            }
        };
        align(anchor, root);
        for (int i : active) if (i != root && i != anchor) align(root, i);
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
                    if (a != b) require(g.none());
                    else if (allowed(i,j,x,y)) {
                        // A selector's link to its own instruction
                        // can disappear, since that slot is never earlier.
                        if (guard < 0) guard = index(g);
                        else require(guard == index(g));
                    }
                    sizes[b] += allowed(i,j,x,y);
                }
                links[i][j] = guard;
                if (std::all_of(sizes.begin(), sizes.end(), [n](int k) { return k == n; })) {
                    require(guard >= 0);
                    continue;
                }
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
        // Only the final instruction may be precluded by a unary table.
        // Record the full correspondence for comparison across examples.
        slots.resize(p.n());
        for (int i : active) {
            slots[i].resize(n);
            for (int a = 0; a < n; ++a) {
                int value = order[i][a];
                slots[i][rank[a]] = value;
                bool allowed_value = (p.domain[i] >> value) & 1;
                auto g = p.unary[i][value];
                if (producer(i) && rank[a] == n-1)
                    output.push_back(!allowed_value ? forbidden : g.none() ? unconditional : index(g));
                else require(allowed_value && g.none());
            }
        }
    }
    bool aligned(const Layout &peer) const {
        return producers == peer.producers && operands == peer.operands &&
               ports == peer.ports && slots == peer.slots;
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
        Formula fixed(n, std::move(raw), a, metrics);
        CSP tmp;
        tmp.residual.assign(fixed.rows.begin(), fixed.rows.end());
        Row ids;
        for (size_t j = 0; j < test.size(); ++j) if (!l.always[j]) {
            int x = a.get(c.assumptions[j]);
            if (abs(x) > n) {
                if (x < 0) test[j].push_back({});
                continue;
            }
            ids.push_back(int(j));
            tmp.assumptions.push_back(x);
        }
        Residual r(tmp, n, metrics, true);
        if (metrics.count_all) {
            // Alias substitution and resolution can leave an entire
            // unconstrained class. No original wire may silently vanish.
            std::vector<bool> represented = r.eliminated;
            for (const auto &cl : r.pool)
                for (int x : cl) if (abs(x) <= n) represented[abs(x)] = true;
            auto check = [&](int x) {
                int v = abs(a.get(x));
                require(v == n+1 || represented[v], "unrepresented-wire");
            };
            for (int x : c.assumptions) check(x);
            for (const auto &cl : c.residual) for (int x : cl) check(x);
        }
        for (const auto &cl : r.pool) if (!cl.empty()) {
            if (cl.front() < -n) {
                int j = ids[-cl.front()-n-1];
                test[j].emplace_back(cl.begin()+1, cl.end());
            } else base.push_back(cl);
        }
        expand_parities(metrics);
    }

    // Some equality tests share an XOR in opposite polarities. That
    // XOR survives resolution. Under the complete four-clause equation,
    // a test for -x in a clause (x or a or b) is exactly a != b.
    // Replace just the test. The defining equation remains in base.
    void expand_parities(Metrics &metrics) {
        std::set<Row> rows(base.begin(), base.end());
        Row count(n+1);
        for (const auto &cl : rows) {
            metrics.charge(metrics.wiring, cl.size()+1);
            for (int x : cl) ++count[abs(x)];
        }
        for (const auto &cs : test) for (const auto &cl : cs) if (cl.size() > 1)
            for (int x : cl) ++count[abs(x)];
        std::map<int,Row> expand;
        for (const auto &cl : rows) if (cl.size() == 3 && parity_definition(rows, cl)) {
            for (int i = 0; i < 3; ++i) if (count[abs(cl[i])] == 4)
                expand[-cl[i]] = {cl[(i+1)%3], cl[(i+2)%3]};
        }
        for (auto &cs : test) {
            size_t len = cs.size();
            for (size_t j = 0; j < len; ++j) if (cs[j].size() == 1) {
                auto it = expand.find(cs[j][0]);
                if (it == expand.end()) continue;
                auto pair = it->second;
                std::sort(pair.begin(), pair.end());
                cs[j] = pair;
                cs.push_back({-pair[1],-pair[0]});
            }
        }
    }
};

struct Wiring {
    const Circuit &c;
    int w;
    std::vector<Row> input, output;
    Row latent, goal;
    // Components have disjoint variable IDs. Name each lane by the
    // distinct number of affected output bits in the successful probe,
    // never by its position in a signed-ID sort.
    Row order;
    bool ordered = false;
    int source = -1;
    static Row units(const Clauses &cs) {
        Row r;
        for (const auto &cl : cs) { require(cl.size() == 1); r.push_back(-cl[0]); }
        return r;
    }
    // Read a candidate right-hand word from clauses asserting equality.
    // These are guesses only. The circuit checker verifies every bit.
    static Row rhs(const Row &lhs, const Clauses &cs, int one, Metrics &m) {
        size_t scan = cs.size();
        for (const auto &cl : cs) scan += cl.size();
        m.charge(m.wiring, lhs.size() * scan);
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
    Wiring(const Circuit &data, int zero, Metrics &metrics) : c(data) {
        auto &work = metrics.wiring;
        const auto &l = c.l;
        metrics.charge(work, c.n);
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
                    word = rhs(input[i], c.test[l.result_link(i,k)], c.n+1, metrics);
            require(!word.empty());
            if (abs(word[0]) <= c.n) {
                if (l.ports[k].empty() && latent.empty()) { latent = word; source = k; }
                if (!l.ports[k].empty() && goal.empty() && l.output[k] >= 0) goal = rhs(word, c.test[l.output[k]], c.n+1, metrics);
            }
            output.push_back(std::move(word));
        }
        require(!goal.empty());
        // A bad guess at lane order can only cause a decline. Look
        // for carry dependencies. Earlier lanes can affect more output
        // bits when we toggle one input bit at a time.
        Row permutation(w), score(w);
        std::iota(permutation.begin(), permutation.end(), 0);
        // A queue visits only clauses losing a literal. The XOR of
        // their remaining signed literals identifies a unit immediately.
        struct Pending { int count, parity; };
        std::vector<Row> watch(2*(c.n+1));
        std::vector<Pending> initial;
        auto bucket = [](int x) { return 2*abs(x) + (x<0); };
        for (const auto &cl : c.base) {
            metrics.charge(work, 1 + cl.size());
            require(cl.size() >= 2);
            int parity = 0;
            for (int x : cl) {
                watch[bucket(-x)].push_back(int(initial.size()));
                parity ^= x;
            }
            initial.push_back({int(cl.size()),parity});
        }
        auto probe = [&](const Row &in, const Row &out, bool ones) {
            auto evaluate = [&](int bit) {
                Row val(c.n+2), queue;
                auto pending = initial;
                val[c.n+1] = 1;
                auto set = [&](int x) {
                    if (!val[abs(x)]) {
                        val[abs(x)] = sign(x);
                        queue.push_back(x);
                    }
                };
                for (int i = 0; i < w; ++i) set(i == bit ? in[i] : -in[i]);
                for (int x : latent) set(-x);
                for (const auto &row : input)
                    for (int x : row) set(ones ? x : -x);
                metrics.charge(work, val.size() + pending.size());
                for (size_t head = 0; head < queue.size(); ++head) {
                    int x = queue[head];
                    auto &list = watch[bucket(x)];
                    metrics.charge(work, list.size());
                    require(work <= 200'000'000, "wiring-limit");
                    for (int id : list) {
                        auto &cl = pending[id];
                        cl.parity ^= -x;
                        if (--cl.count == 1) set(cl.parity);
                    }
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
        // Prefer shared operators. A symbolic-only goal can have the
        // same lane ordering but a different sensitivity (e.g. w-1..0
        // instead of w..1); a fixed example has no latent goal to probe.
        for (int i = 0; i < l.inputs() && !ordered; ++i) {
            const auto &out = output[l.owner[i]];
            ordered = probe(input[i],out,false) || probe(input[i],out,true);
        }
        if (!ordered && !latent.empty()) ordered = probe(latent,goal,false);
        if (ordered) {
            std::sort(permutation.begin(),permutation.end(),[&](int a, int b) { return score[a] > score[b]; });
            for (int i : permutation) order.push_back(score[i]);
        }
        auto permute = [&](Row &r) {
            Row t;
            for (int i : permutation) t.push_back(r[i]);
            r = std::move(t);
        };
        for (auto &r : input) permute(r);
        for (auto &r : output) permute(r);
        if (!latent.empty()) permute(latent);
        permute(goal);
    }
};
} // namespace GanakInt::guarded::detail::schedule
