// Generalized set-valued coloring for a whole ordinary CNF.
// C++20, GMP. A failure to recognize or a work limit always returns nullopt.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <functional>
#include <gmpxx.h>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <tuple>
#include <vector>
namespace GanakInt::setcover {
using Mask = uint64_t;
struct Decline {};
inline void check(bool ok) {
    if (!ok)
        throw Decline{};
}
inline Mask bit(int i) { return Mask(1) << i; }
inline Mask mask(int n) { return n == 64 ? ~Mask(0) : bit(n) - 1; }
inline mpz_class pow2(int n) {
    mpz_class z = 1;
    z <<= n;
    return z;
}
struct Budget {
    uint64_t left = 15000000;
    uint64_t dp = 0, search = 0, iso = 0, terms = 0;
    void pay(uint64_t n = 1) {
        check(n <= left);
        left -= n;
    }
};
struct Problem {
    int n = 0, q = 0;
    std::vector<std::vector<int>> adj;
    std::vector<Mask> eligible; // any nonempty subset of labels
};
// Recognize arbitrary renumberings by aligning connected negative-edge
// components to a fully observed component. Positive ORs pin row identities.
// Different completions of the partial alignment are isomorphic descriptions,
// never additional solutions. Validate every pair before accepting.
template <class Clauses>
Problem decode(uint32_t nv, const Clauses &clauses, Budget &budget, bool polar = false) {
    check(nv >= 2 && nv <= 16384 && clauses.size() <= 1000000);
    std::vector<int> balance(nv, 0);
    // Every valid clause is monochromatic in the recovered polarity.
    // Infer parity constraints across literals. A nonbinary clause is positive,
    // and a repeated sign at a vertex must be negative (one positive OR at most).
    if (polar) {
        std::vector<std::vector<std::pair<int, int>>> eq(nv);
        std::vector<std::array<unsigned, 2>> use(nv);
        std::vector<int> signs(nv, -1), queue;
        auto put = [&](int v, int val) {
            if (signs[v] != -1) {
                check(signs[v] == val);
                return;
            }
            signs[v] = val;
            queue.push_back(v);
        };
        for (const auto &cl : clauses) {
            check(cl.size() && cl.size() <= 64);
            auto start = cl[0];
            check(start.var() < nv);
            for (auto x : cl) {
                check(x.var() < nv);
                int v = x.var(), s = x.sign();
                if (cl.size() != 2)
                    put(v, s);
                if (++use[v][s] >= 2)
                    put(v, 1 - s);
                if (v != int(start.var())) {
                    int p = s ^ int(start.sign());
                    eq[start.var()].push_back({v, p});
                    eq[v].push_back({int(start.var()), p});
                }
            }
        }
        auto propagate = [&]() {
            while (!queue.empty()) {
                int u = queue.back();
                queue.pop_back();
                for (auto [v, x] : eq[u])
                    put(v, signs[u] ^ x);
            }
        };
        propagate();
        for (uint32_t v = 0; v < nv; v++)
            if (signs[v] < 0) {
                put(v, 0);
                propagate();
            }
        balance.swap(signs);
    }
    std::vector<std::vector<int>> graph(nv);
    std::vector<int> owner(nv, -1), cid(nv, -1);
    int n = 0;
    for (const auto &cl : clauses) {
        check(cl.size() && cl.size() <= 64);
        auto neg = [&](auto x) {
            check(x.var() < nv);
            return bool(x.sign()) != (balance[x.var()] > 0);
        };
        if (neg(cl[0])) {
            check(cl.size() == 2 && neg(cl[1]));
            int u = cl[0].var(), v = cl[1].var();
            check(u != v);
            graph[u].push_back(v);
            graph[v].push_back(u);
        } else {
            for (auto x : cl) {
                check(!neg(x) && owner[x.var()] == -1);
                owner[x.var()] = n;
            }
            check(++n <= 256);
        }
    }
    check(n >= 2 && nv % n == 0 && nv / n <= 64);
    int q = nv / n;
    std::vector<std::vector<int>> layers;
    int ref = -1;
    for (auto &row : graph) {
        std::sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
    }
    for (int s = 0; s < int(nv); s++)
        if (cid[s] < 0) {
            int j = layers.size();
            check(j < q);
            std::vector<int> comp{s};
            cid[s] = j;
            std::vector<bool> used(n);
            int seen = 0;
            for (size_t i = 0; i < comp.size(); i++) {
                int v = comp[i];
                if (owner[v] >= 0) {
                    check(!used[owner[v]]);
                    used[owner[v]] = true;
                    seen++;
                }
                for (int w : graph[v])
                    if (cid[w] < 0) {
                        comp.push_back(w);
                        cid[w] = j;
                        check(int(comp.size()) <= n);
                    }
            }
            check(int(comp.size()) == n);
            if (seen == n)
                ref = j;
            layers.push_back(std::move(comp));
        }
    check(int(layers.size()) == q && ref >= 0);
    std::vector<std::vector<unsigned char>> A(n, std::vector<unsigned char>(n));
    Problem p{n, q, std::vector<std::vector<int>>(n), std::vector<Mask>(n)};
    for (int x : layers[ref])
        for (int y : graph[x]) {
            int i = owner[x], j = owner[y];
            A[i][j] = 1;
            p.adj[i].push_back(j);
        }
    auto edge = [&](int a, int b) { return std::binary_search(graph[a].begin(), graph[a].end(), b); };
    for (int layer = 0; layer < q; layer++) {
        const auto &nodes = layers[layer];
        std::vector<int> forward(n, -1), back(n, -1);
        for (int i = 0; i < n; i++)
            if (int r = owner[nodes[i]]; r >= 0) {
                forward[i] = r;
                back[r] = i;
                p.eligible[r] |= bit(layer);
            }
        auto compatible = [&](int i, int r) {
            if (graph[nodes[i]].size() != p.adj[r].size())
                return false;
            for (int k = 0; k < n; k++)
                if (forward[k] >= 0) {
                    budget.pay();
                    if (edge(nodes[i], nodes[k]) != bool(A[r][forward[k]]))
                        return false;
                }
            return true;
        };
        for (int i = 0; i < n; i++)
            if (forward[i] >= 0)
                check(compatible(i, forward[i]));
        auto align = [&](auto &&self) -> bool {
            budget.pay();
            budget.iso++;
            int best = -1;
            std::vector<int> choices;
            for (int i = 0; i < n; i++)
                if (forward[i] < 0) {
                    std::vector<int> options;
                    for (int r = 0; r < n; r++)
                        if (back[r] < 0 && compatible(i, r))
                            options.push_back(r);
                    if (options.empty())
                        return false;
                    if (best < 0 || choices.size() > options.size()) {
                        best = i;
                        choices = std::move(options);
                    }
                    if (choices.size() == 1)
                        break;
                }
            if (best < 0)
                return true;
            for (int r : choices) {
                forward[best] = r;
                back[r] = best;
                if (self(self))
                    return true;
                back[r] = -1;
                forward[best] = -1;
            }
            return false;
        };
        check(align(align));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < i; j++)
                check(edge(nodes[i], nodes[j]) == bool(A[forward[i]][forward[j]]));
    }
    for (Mask e : p.eligible)
        check(e != 0);
    return p;
}
// An anchor clique uses all labels and each vertex in it has a singleton set.
inline std::vector<int> anchor(const Problem &p, Budget &b) {
    int n = p.n, q = p.q;
    std::vector<std::vector<unsigned char>> A(n, std::vector<unsigned char>(n));
    for (int i = 0; i < n; i++)
        for (int j : p.adj[i])
            A[i][j] = 1;
    std::vector<int> best;
    int score = -1;
    for (int seed = 0; seed < n; seed++) {
        if (int(p.adj[seed].size()) < q - 1)
            continue;
        std::vector<int> K{seed}, X = p.adj[seed];
        while (!X.empty() && int(K.size()) < q) {
            if (K.size() + X.size() < size_t(q))
                break;
            int pick = -1, degree = -1;
            for (int x : X) {
                b.pay(X.size());
                int s = 0;
                for (int y : X)
                    s += A[x][y];
                if (s > degree) {
                    pick = x;
                    degree = s;
                }
            }
            K.push_back(pick);
            X.erase(std::remove_if(X.begin(), X.end(), [&](int j) { return !A[pick][j]; }), X.end());
        }
        if (int(K.size()) == q) {
            int s = 0;
            for (int v : K)
                s += int(p.adj[v].size());
            if (s > score) {
                best = K;
                score = s;
            }
            if (p.n > 64 && seed >= 12)
                break;
        }
    }
    check(!best.empty());
    return best;
}
// Each fixed rule requires the image of its slot set to meet the eligible
// labels. A free rule counts all submasks meeting the same condition.
struct Rule {
    Mask eligible, slots;
    bool free;
    auto operator<=>(const Rule &) const = default;
};
using Term = std::vector<Rule>;
using Polynomial = std::map<Term, mpz_class>;
inline bool subset(Mask a, Mask b) { return !(a & ~b); }
inline void simplify(Term &t) {
    std::sort(t.begin(), t.end());
    Term kept;
    for (const Rule &r : t) {
        if (!r.free && std::any_of(kept.begin(), kept.end(), [&](const Rule &s) {
                return !s.free && subset(s.slots, r.slots) && subset(s.eligible, r.eligible);
            }))
            continue;
        kept.push_back(r);
    }
    t = std::move(kept);
}
struct Symbolic {
    const Problem &p;
    Budget &b;
    using Domains = std::vector<Mask>;
    void multiply(Polynomial &a, const Polynomial &rhs) {
        Polynomial ret;
        check(a.size() * rhs.size() <= 50000);
        for (const auto &[x, m] : a)
            for (const auto &[y, w] : rhs) {
                b.pay(1 + x.size() + y.size());
                Term u = x;
                u.insert(u.end(), y.begin(), y.end());
                simplify(u);
                ret[u] += m * w;
                check(ret.size() <= 8000);
            }
        a.swap(ret);
    }
    Polynomial rec(Domains d) {
        b.pay(1 + p.n);
        b.search++;
        std::vector<int> forced;
        for (int u = 0; u < p.n; u++)
            if (std::has_single_bit(d[u]))
                forced.push_back(u);
        Term fixed;
        mpz_class factor = 1;
        while (!forced.empty()) {
            int u = forced.back();
            forced.pop_back();
            Mask s = d[u];
            d[u] = 0;
            if (p.eligible[u] != mask(p.q))
                fixed.push_back({p.eligible[u], s, false});
            for (int v : p.adj[u])
                if (d[v] & s) {
                    d[v] &= ~s;
                    if (!d[v])
                        return {};
                    if (std::has_single_bit(d[v]))
                        forced.push_back(v);
                }
        }
        std::vector<std::vector<int>> components;
        std::vector<bool> seen(p.n);
        for (int u = 0; u < p.n; u++)
            if (d[u] && !seen[u]) {
                std::vector<int> comp{u};
                seen[u] = true;
                for (size_t j = 0; j < comp.size(); j++) {
                    int x = comp[j];
                    b.pay(p.adj[x].size());
                    for (int v : p.adj[x])
                        if (!seen[v] && (d[v] & d[x])) {
                            comp.push_back(v);
                            seen[v] = true;
                        }
                }
                if (comp.size() > 1)
                    components.push_back(std::move(comp));
                else if (p.eligible[u] == mask(p.q))
                    factor *= pow2(std::popcount(d[u])) - 1;
                else
                    fixed.push_back({p.eligible[u], d[u], true});
            }
        simplify(fixed);
        Polynomial result{{fixed, factor}};
        for (const auto &c : components) {
            Domains loc(p.n);
            int pick = -1;
            std::tuple<int, int, int> best;
            for (int u : c) {
                loc[u] = d[u];
                int hits = 0;
                for (int v : p.adj[u])
                    hits += std::popcount(d[u] & d[v]);
                auto score = std::tuple{std::popcount(d[u]), -hits, -std::popcount(p.eligible[u])};
                if (pick < 0 || score < best) {
                    pick = u;
                    best = score;
                }
            }
            Mask avail = loc[pick];
            check(std::popcount(avail) <= 16);
            Polynomial z;
            loc[pick] = 0;
            for (Mask sel = avail; sel; sel = (sel - 1) & avail) {
                b.pay();
                Domains next = loc;
                bool ok = true;
                for (int v : p.adj[pick])
                    if (next[v] && !(next[v] &= ~sel)) {
                        ok = false;
                        break;
                    }
                if (!ok)
                    continue;
                Polynomial local = rec(std::move(next));
                for (auto &[key, v] : local) {
                    Term t = key;
                    if (p.eligible[pick] != mask(p.q)) {
                        t.push_back({p.eligible[pick], sel, false});
                        simplify(t);
                    }
                    z[t] += v;
                    check(z.size() <= 8000);
                }
            }
            multiply(result, z);
            if (result.empty())
                break;
        }
        return result;
    }
};
// Sum over permutations of anchored slots. A state retains only counts in
// active constraints and multiplicities of currently interchangeable slots.
using State = std::vector<uint16_t>;
inline mpz_class assign(int q, Term t, Budget &b) {
    int nr = int(t.size());
    std::vector<int> order(q), last(nr);
    std::iota(order.begin(), order.end(), 0);
    std::vector<int> uses(q);
    for (auto &r : t)
        for (int j = 0; j < q; j++)
            uses[j] += bool(r.eligible & bit(j));
    std::stable_sort(order.begin(), order.end(), [&](int a, int d) { return uses[a] > uses[d]; });
    for (int i = 0; i < nr; i++)
        for (int k = 0; k < q; k++)
            if (t[i].eligible & bit(order[k]))
                last[i] = k;
    // Key layout: nr running hit counts followed by one multiplicity at the
    // representative index of each class (all other slot positions zero).
    auto reps = [&](int depth) {
        std::vector<int> rep(q);
        std::map<State, int> first;
        for (int j = 0; j < q; j++) {
            State sig;
            for (int i = 0; i < nr; i++)
                if (last[i] >= depth)
                    sig.push_back(bool(t[i].slots & bit(j)));
            rep[j] = first.emplace(sig, j).first->second;
        }
        return rep;
    };
    State initial(nr + q);
    for (int j : reps(0))
        initial[nr + j]++;
    std::map<State, mpz_class> dp{{initial, 1}};
    for (int k = 0; k < q; k++) {
        std::map<State, mpz_class> next;
        auto newrep = reps(k + 1);
        for (auto &[state, w] : dp) {
            b.dp++;
            b.pay(q);
            for (int j = 0; j < q; j++)
                if (state[nr + j]) {
                    b.pay(q + nr);
                    State dst = state;
                    mpz_class mult = state[nr + j];
                    dst[nr + j]--;
                    for (int i = 0; i < nr; i++)
                        if (last[i] >= k) {
                            auto &r = t[i];
                            if ((r.eligible & bit(order[k])) && (r.slots & bit(j)))
                                dst[i]++;
                            if (last[i] == k) {
                                if (!dst[i]) {
                                    mult = 0;
                                    break;
                                }
                                if (r.free) {
                                    int d = std::popcount(r.slots);
                                    mult *= pow2(d) - pow2(d - dst[i]);
                                }
                                dst[i] = 0;
                            }
                        }
                    if (!mult)
                        continue;
                    for (int h = 0; h < q; h++)
                        if (h != newrep[h]) {
                            dst[nr + newrep[h]] += dst[nr + h];
                            dst[nr + h] = 0;
                        }
                    next[dst] += w * mult;
                    check(next.size() <= 100000);
                }
        }
        dp.swap(next);
    }
    mpz_class ans = 0;
    for (auto &x : dp)
        ans += x.second;
    return ans;
}
inline mpz_class solve(const Problem &p, Budget &b) {
    auto K = anchor(p, b);
    std::vector<Mask> d(p.n, mask(p.q));
    for (int i = 0; i < p.q; i++)
        d[K[i]] = bit(i);
    auto poly = Symbolic{p, b}.rec(std::move(d));
    b.terms = poly.size();
    mpz_class sum = 0;
    for (auto &[t, m] : poly)
        sum += m * assign(p.q, t, b);
    return sum;
}
template <class Clauses> std::optional<mpz_class> try_count(uint32_t nv, const Clauses &clauses, Budget &b) {
    try {
        Problem p;
        try {
            p = decode(nv, clauses, b);
        } catch (const Decline &) {
            p = decode(nv, clauses, b, true);
        }
        return solve(p, b);
    } catch (const Decline &) {
        return {};
    } catch (const std::bad_alloc &) {
        return {};
    }
}
} // namespace GanakInt::setcover
