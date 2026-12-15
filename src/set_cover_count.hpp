// Generalized set-valued coloring: the anchored symbolic counter on an
// already verified Problem. Recognition and dispatch are in set_cover.hpp.
// C++20, GMP. A work limit throws Decline.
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
    uint64_t dp = 0, search = 0, terms = 0;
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
} // namespace GanakInt::setcover
