// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/formula.hpp"
#include <array>
#include <bit>
#include <cmath>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <unordered_map>

namespace GanakInt::labels::path_order {
using circuit::Budget;
using V = uint64_t;
using E = __uint128_t;
inline V vertex(unsigned i) { return V(1) << i; }
inline E edge(unsigned i) { return E(1) << i; }
inline unsigned first(E x) {
    return uint64_t(x) ? std::countr_zero(uint64_t(x)) : 64 + std::countr_zero(uint64_t(x >> 64));
}
inline unsigned size(E x) {
    return std::popcount(uint64_t(x)) + std::popcount(uint64_t(x >> 64));
}

struct Graph {
    unsigned n = 0, start = 0, finish = 0, directions = 0;
    std::vector<V> neighbours;
};

// The high-level variables compare unordered pairs of vertices, with
// unknown signs. Selecting a graph edge uv makes u and v agree in
// every comparison with a third vertex. Thus every selected path is
// totally ordered along it, in one of two directions. Indeed, each
// consecutive triple has all three comparisons agreeing along the
// path, and the same equality propagates to more distant vertices.
// A cycle is impossible: its closing edge would have to agree on a
// comparison with an interior vertex. Exact degrees 1,1,2,...,2 now
// force one spanning path. Conversely both orientations of a spanning
// path give unique assignments, subject to the given endpoint pins.
struct Decoder {
    using Triple = std::array<unsigned,3>;
    struct Pair { unsigned a, b; };
    struct Rule { unsigned guard, left, right; int parity; };
    std::map<Triple,unsigned> flags;
    std::vector<Rule> rules;
    std::vector<int> inactive, index, sign;
    std::vector<Pair> endpoints, comparison;
    std::vector<E> stars;
    unsigned m = 0, q = 0;
    Budget &budget;

    explicit Decoder(Budget &b) : budget(b) {}

    template<class Row>
    Triple key(const Row &r) const {
        Triple t{r[0].var(),r[1].var(),r[2].var()};
        std::sort(t.begin(),t.end());
        return t;
    }

    // Two ternaries with exactly two flipped signs are a guarded
    // equivalence. The common literal is the inactive guard polarity.
    template<class Rows>
    bool guards(unsigned n, const Rows &rows) {
        budget.charge(n);
        inactive.assign(n,-1);
        index.assign(n,-1);
        for (const auto &row : rows) {
            budget.charge(1 + row.size());
            if (row.empty() || row.size() > 63) return false;
            for (auto l : row) if (l.var() >= n) return false;
            if (row.size() != 3) continue;
            auto t = key(row);
            if (t[0] == t[1] || t[1] == t[2]) return false;
            unsigned pattern = 0;
            for (auto l : row) {
                unsigned i = l.var() == t[0] ? 0 : (l.var() == t[1] ? 1 : 2);
                pattern |= unsigned(l.sign()) << i;
            }
            budget.charge(1 + 2 * std::bit_width(flags.size()));
            flags[t] |= 1u << pattern;
        }
        for (auto &[t,f] : flags) {
            if (std::popcount(f) != 2) continue;
            unsigned p = std::countr_zero(f), diff = p ^ std::countr_zero(f & (f-1));
            if (std::popcount(diff) != 2) continue;
            unsigned i = std::countr_zero(diff ^ 7u), j = (i+1)%3, k = (i+2)%3;
            int polarity = (p >> i) & 1;
            if (inactive[t[i]] >= 0 && inactive[t[i]] != polarity) return false;
            inactive[t[i]] = polarity;
            rules.push_back({t[i],t[j],t[k],int(1 ^ ((p>>j)&1) ^ ((p>>k)&1))});
            f = 0; // this entire support has been accounted for
        }
        for (unsigned i = 0; i < n; ++i) if (inactive[i] >= 0) index[i] = m++;
        if (m < 3 || m > 128) return false;
        // At q=4 complementary vertex pairs have identical cuts.
        for (q = 5; q <= 63 && q*(q-1)/2 < n-m; ++q) {}
        return q <= 63 && q != 6 && q*(q-1)/2 == n-m && rules.size() == m*(q-2);
    }

    // A guard touches precisely the comparisons crossing its two
    // endpoints. Two touching sets intersect in q-2 positions for
    // incident edges, four for disjoint edges (ambiguous at q=6).
    // Start from three edges constrained by one at-most-two clause.
    // Once a star is known, each of its edges gives the opposite star.
    template<class Rows>
    bool incidence(unsigned n, const Rows &rows) {
        std::vector<E> touches(n), adjacent(m);
        std::vector<unsigned> arity(m), common(m*m);
        for (auto [x,a,b,parity] : rules) {
            if (index[a] >= 0 || index[b] >= 0 || ++arity[index[x]] > q-2) return false;
            touches[a] |= edge(index[x]);
            touches[b] |= edge(index[x]);
        }
        budget.charge(m*m + q*q);
        for (auto mask : touches) {
            budget.charge(size(mask)*size(mask));
            for (auto a = mask; a; a &= a-1)
                for (auto b = mask; b; b &= b-1) ++common[first(a)*m + first(b)];
        }
        for (unsigned i = 0; i < m; ++i) for (unsigned j = 0; j < m; ++j) if (i != j) {
            auto k = common[i*m+j];
            if (k == q-2) adjacent[i] |= edge(j);
            else if (k != 4) return false;
        }
        for (const auto &row : rows) if (row.size() == 3) {
            E seed = 0, extra = ~E(0);
            for (auto l : row) {
                if (inactive[l.var()] != int(l.sign())) break;
                unsigned i = index[l.var()];
                seed |= edge(i);
                extra &= adjacent[i];
            }
            if (size(seed) == 3) {
                stars.push_back(seed | extra);
                break;
            }
        }
        for (size_t j = 0; j < stars.size(); ++j) {
            E s = stars[j];
            for (E e = s; e; e &= e-1) {
                budget.charge(stars.size());
                unsigned i = first(e);
                E other = (adjacent[i] & ~s) | edge(i);
                if (std::find(stars.begin(),stars.end(),other) == stars.end()) stars.push_back(other);
                if (stars.size() > q) return false;
            }
        }
        if (stars.size() != q) return false;
        endpoints.assign(m,Pair{q,q});
        std::map<E,Pair> signatures;
        for (unsigned i = 0; i < q; ++i) {
            for (E s = stars[i]; s; s &= s-1) {
                auto &e = endpoints[first(s)];
                if (e.a == q) e.a = i;
                else if (e.b == q) e.b = i;
                else return false;
            }
            for (unsigned j = i+1; j < q; ++j)
                if (!signatures.emplace(stars[i]^stars[j],Pair{i,j}).second) return false;
        }
        comparison.resize(n);
        for (unsigned i = 0; i < n; ++i) if (index[i] < 0) {
            auto it = signatures.find(touches[i]);
            if (it == signatures.end()) return false;
            comparison[i] = it->second;
            signatures.erase(it);
        }
        return signatures.empty();
    }

    bool orient(unsigned n, Graph &graph) {
        graph.n = q;
        graph.neighbours.resize(q);
        for (auto [a,b] : endpoints) {
            if (b == q || (graph.neighbours[a] & vertex(b))) return false;
            graph.neighbours[a] |= vertex(b);
            graph.neighbours[b] |= vertex(a);
        }
        std::vector<std::vector<std::pair<unsigned,int>>> links(n);
        auto mask = [](Pair p){return vertex(p.a)|vertex(p.b);};
        // There are exactly q-2 distinct clause pairs per guard.
        // Match every one to the prescribed endpoints and third vertex.
        for (auto [x,i,j,p] : rules) {
            auto a = comparison[i], b = comparison[j];
            if ((mask(a) ^ mask(b)) != mask(endpoints[index[x]])) return false;
            V common = mask(a) & mask(b);
            int parity = p ^ int(bool(vertex(a.a)&common) != bool(vertex(b.a)&common));
            links[i].emplace_back(j,parity);
            links[j].emplace_back(i,parity);
        }
        std::vector<unsigned> queue{rules.front().left};
        sign.assign(n,-1);
        sign[queue.front()] = 0;
        for (size_t j = 0; j < queue.size(); ++j) {
            auto i = queue[j];
            for (auto [v,p] : links[i]) {
                if (sign[v] < 0) {
                    sign[v] = sign[i] ^ p;
                    queue.push_back(v);
                } else if (sign[v] != (sign[i] ^ p)) return false;
            }
        }
        return queue.size() == n-m;
    }

    template<class Rows>
    bool verify(const Rows &rows, Graph &graph) {
        std::set<E> positive, negative, want_pos, want_neg;
        std::vector<Pair> units;
        budget.charge(rows.size() * (1 + std::bit_width(rows.size())));
        for (const auto &row : rows) {
            E pos = 0, neg = 0;
            V from = 0, to = 0;
            Pair pin{};
            for (auto l : row) {
                unsigned v = l.var();
                if (index[v] >= 0) {
                    (inactive[v] == int(l.sign()) ? neg : pos) |= edge(index[v]);
                } else {
                    pin = comparison[v];
                    if (sign[v] != int(l.sign())) std::swap(pin.a,pin.b);
                    from |= vertex(pin.a);
                    to |= vertex(pin.b);
                }
            }
            if (from && (pos|neg)) {
                if (row.size() != 3 || flags.at(key(row))) return false;
            } else if (from) {
                if (row.size() == 1) units.push_back(pin);
                // Additional transitivity clauses are implied by a
                // spanning path. Verify the three arcs form a cycle.
                else if (row.size() != 3 || from != to || std::popcount(from) != 3) return false;
            } else {
                if ((pos && neg) || size(pos|neg) != row.size()) return false;
                (pos ? positive : negative).insert(pos|neg);
            }
        }
        std::vector<unsigned> ends;
        for (unsigned i = 0; i < q; ++i) {
            E s = stars[i];
            unsigned d = size(s);
            budget.charge(d*d*d + d*d + 1);
            bool terminal = d == 1;
            for (E a = s; a; a &= a-1) for (E b = a&(a-1); b; b &= b-1)
                terminal |= negative.count((a&-a)|(b&-b)) != 0;
            if (terminal) {
                ends.push_back(i);
                want_pos.insert(s);
            }
            for (E a = s; a; a &= a-1) {
                if (!terminal) want_pos.insert(s ^ (a&-a));
                for (E b = a&(a-1); b; b &= b-1) {
                    E pair = (a&-a)|(b&-b);
                    if (terminal) want_neg.insert(pair);
                    else for (E c = b&(b-1); c; c &= c-1) want_neg.insert(pair|(c&-c));
                }
            }
        }
        if (ends.size() != 2 || positive != want_pos || negative != want_neg) return false;
        graph.start = ends[0];
        graph.finish = ends[1];
        bool forward = true, reverse = true;
        for (auto [a,b] : units) {
            bool follows = a == graph.start || b == graph.finish;
            bool opposes = a == graph.finish || b == graph.start;
            if (!follows && !opposes) return false;
            forward &= follows;
            reverse &= opposes;
        }
        graph.directions = unsigned(forward) + unsigned(reverse);
        return true;
    }
};

// Choose a linear order with small frontiers. Seed it from differences
// of graph distances, then try insertion moves. The order affects only
// the number of cache entries.
inline std::vector<unsigned> order(const Graph &g, Budget &budget) {
    unsigned n = g.n;
    std::vector<unsigned> seq(n);
    std::iota(seq.begin(),seq.end(),0);
    auto score = [&]() {
        budget.charge(n);
        V reached = vertex(g.start)|vertex(g.finish), prefix = 0;
        uint64_t cost = 0;
        for (auto v : seq) {
            reached |= g.neighbours[v];
            prefix |= vertex(v);
            cost += vertex(std::min(55,2*std::popcount(reached & ~prefix)));
        }
        return std::log(double(cost));
    };
    auto best = seq;
    double minimum = score();
    std::vector<std::vector<unsigned>> dist(n,std::vector<unsigned>(n,64));
    budget.charge(n*n*n*(2 + std::bit_width(n)));
    for (unsigned i = 0; i < n; ++i) {
        dist[i][i] = 0;
        for (V t = g.neighbours[i]; t; t &= t-1) dist[i][std::countr_zero(t)] = 1;
    }
    for (unsigned k = 0; k < n; ++k)
        for (unsigned i = 0; i < n; ++i)
            for (unsigned j = 0; j < n; ++j)
                dist[i][j] = std::min(dist[i][j],dist[i][k]+dist[k][j]);
    for (unsigned i = 0; i < n; ++i) for (unsigned j = 0; j < n; ++j) if (i != j) {
        std::sort(seq.begin(),seq.end(),[&](unsigned u, unsigned v) {
            auto a = dist[i][u]+dist[j][v], b = dist[i][v]+dist[j][u];
            return a != b ? a < b : u < v;
        });
        double value = score();
        if (value < minimum) { minimum = value; best = seq; }
    }
    std::mt19937 rng(1);
    seq = best;
    double last = minimum;
    auto insert = [&](unsigned i, unsigned j) {
        budget.charge(1 + std::max(i,j)-std::min(i,j));
        if (i < j) std::rotate(seq.begin()+i,seq.begin()+i+1,seq.begin()+j+1);
        else std::rotate(seq.begin()+j,seq.begin()+i,seq.begin()+i+1);
    };
    unsigned pass = 8*n*n;
    for (unsigned k = 0; k < 4*pass; ++k) {
        unsigned i = rng()%n, j = rng()%n;
        insert(i,j);
        double value = score(), temperature = 0.15*std::exp2(-9.0*(k%pass)/pass);
        if (value > last && (rng()+0.5)/(rng.max()+1.0) > std::exp((last-value)/temperature)) insert(j,i);
        else {
            last = value;
            if (value < minimum) { minimum = value; best = seq; }
        }
    }
    return best;
}

// Close the two endpoints by one virtual edge. Each remaining vertex
// needs one or two links. A vertex needing just one is paired with the
// opposite open end of its partial path. A premature cycle is illegal.
struct State {
    V live = 0, paired = 0;
    std::array<unsigned char,64> mate{};

    void join(unsigned i, unsigned j) {
        unsigned a = paired & vertex(i) ? mate[i] : i;
        unsigned b = paired & vertex(j) ? mate[j] : j;
        V ends = vertex(i)|vertex(j);
        live ^= ends & paired;
        paired ^= ends;
        mate[a] = b;
        mate[b] = a;
    }

    std::string key() const {
        // Greedily pair the least remaining open end with each stored
        // partner. This representation is injective; stale mates of
        // saturated vertices are irrelevant.
        std::string result(reinterpret_cast<const char*>(&live),sizeof(live));
        result.append(reinterpret_cast<const char*>(&paired),sizeof(paired));
        for (V t = paired; t; t &= t-1) {
            unsigned i = std::countr_zero(t);
            if (mate[i] > i) result.push_back(char(mate[i]));
        }
        return result;
    }
};

struct Search {
    const Graph &g;
    Budget &budget;
    std::array<unsigned,64> rank{};
    // All completions are subsets of at most 128 real edges. Even at
    // 128, at least the empty set fails, so the sum fits in E.
    std::unordered_map<std::string,E> memo;

    explicit Search(const Graph &graph, Budget &b) : g(graph), budget(b) {
        auto seq = order(g,b);
        for (unsigned i = 0; i < seq.size(); ++i) rank[seq[i]] = i;
    }

    E visit(State state) {
        unsigned chosen = 0;
        V options = 0;
        for (;;) {
            budget.charge();
            if (std::popcount(state.live) == 2) {
                unsigned i = std::countr_zero(state.live);
                return (g.neighbours[i] & state.live) != 0;
            }
            unsigned best = g.n;
            bool forced = false;
            for (V t = state.live; t; t &= t-1) {
                budget.charge();
                unsigned i = std::countr_zero(t);
                V choices = g.neighbours[i] & state.live;
                bool one = state.paired & vertex(i);
                if (one) choices &= ~vertex(state.mate[i]);
                int need = one ? 1 : 2;
                if (std::popcount(choices) < need) return 0;
                if (std::popcount(choices) == need) {
                    chosen = i;
                    options = choices;
                    forced = true;
                    break;
                }
                if (rank[i] < best) { best = rank[i]; chosen = i; options = choices; }
            }
            if (!forced) break;
            for (V t = options; t; t &= t-1) {
                unsigned j = std::countr_zero(t);
                if ((state.paired & vertex(chosen)) && state.mate[chosen] == j)
                    return std::popcount(state.live) == 2;
                state.join(chosen,j);
            }
        }
        budget.charge(1 + std::popcount(state.paired));
        auto key = state.key();
        if (auto it = memo.find(key); it != memo.end()) return it->second;
        E answer = 0;
        for (V t = options; t; t &= t-1) {
            State child = state;
            child.join(chosen,std::countr_zero(t));
            if (!(child.live & vertex(chosen))) answer += visit(child);
            else for (V p = t & (t-1); p; p &= p-1) {
                unsigned j = std::countr_zero(p);
                if (child.mate[chosen] == j) continue;
                State next = child;
                next.join(chosen,j);
                answer += visit(next);
            }
        }
        // Each key holds two 64-bit masks and at most 31 partners.
        // Leave headroom for hash buckets, rehashing and CNF storage.
        if (memo.size() == (1u << 22)) throw circuit::OutOfBudget{};
        memo.emplace(std::move(key),answer);
        return answer;
    }

    mpz_class count() {
        State initial;
        initial.live = vertex(g.n)-1;
        initial.join(g.start,g.finish);
        E ways = visit(initial);
        mpz_class value;
        mpz_import(value.get_mpz_t(),1,1,sizeof(ways),0,0,&ways);
        return value * g.directions;
    }
};

template<class Rows>
std::optional<mpz_class> count(unsigned n, const Rows &rows, Budget &budget) try {
    budget.charge();
    // 63 vertices, 128 guards, at most 63 choose 2 comparisons.
    if (n < 9 || n > 128+63*62/2 || rows.size() < n || rows.size() > (1u << 18)) return {};
    Decoder d(budget);
    Graph graph;
    if (!d.guards(n,rows) || !d.incidence(n,rows) || !d.orient(n,graph) || !d.verify(rows,graph)) return {};
    if (!graph.directions) return mpz_class(0);
    return Search(graph,budget).count();
} catch (const circuit::OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::labels::path_order
