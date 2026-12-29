// SPDX-License-Identifier: MIT
// Independent TW verifier. The front end has cleared one common denominator
// for each variable. With positive integer literal weights, zero is UNSAT.
// Input: n m budget, n pairs (negative, positive), m signed triples.
// Output: feasibility, numerator, work. No solver includes or search hints.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <gmpxx.h>

namespace {
constexpr int N = 96, M = 320;
using Row = std::array<unsigned char, 3>;
using Integer = mpz_class;
struct Formula {
    int n = 0, m = 0;
    unsigned char vars[N];
    Row rows[M];
};
struct Search {
    uint64_t limit = 0, spent = 0;
    Integer price[2*N + 2], marginal[N + 1];

    void charge(uint64_t amount) {
        if (amount > limit - spent) throw std::runtime_error("work limit " + std::to_string(limit));
        spent += amount;
    }

    // Literal codes 2v and 2v+1 are complementary, zero pads binary rows.
    // Substitute the chosen literal. A unit arising anywhere is compulsory,
    // so repeat until every remaining row has at least two unassigned bits.
    Integer branch(const Formula &f, int lit) {
        int8_t mark[2*N + 2]{};
        mark[lit] = 1;
        mark[lit ^ 1] = -1;
        mark[0] = -1;
        Formula g;
        int m = f.m;
        const Row *rows = f.rows;
        bool changed;
        do {
            changed = false;
            g.m = 0;
            charge(m);
            for (int j = 0; j < m; ++j) {
                auto [a,b,c] = rows[j];
                if (mark[a] > 0 || mark[b] > 0 || mark[c] > 0) continue;
                if (mark[a]) { a = c; c = 0; }
                if (mark[b]) { b = c; c = 0; }
                if (mark[c]) c = 0;
                if (mark[a] && mark[b]) return 0;
                if (mark[a] || mark[b]) {
                    int unit = mark[a] ? b : a;
                    mark[unit] = 1;
                    mark[unit ^ 1] = -1;
                    changed = true;
                } else g.rows[g.m++] = {a,b,c};
            }
            rows = g.rows;
            m = g.m;
        } while (changed);
        for (int i = 0; i < f.n; ++i) {
            unsigned char v = f.vars[i];
            if (!mark[2*v]) g.vars[g.n++] = v;
        }
        Integer total = solve(g);
        if (total != 0)
            for (int i = 0; i < f.n; ++i) {
                int x = 2 * f.vars[i];
                if (mark[x]) total *= price[x + (mark[x] < 0)];
            }
        return total;
    }

    // On sparse residuals, attempt a bounded exact sum-product pass. Each
    // vertex sends its table to the first later neighbour. Fill edges ensure
    // that all other arguments of the table also occur in that bucket.
    // The total workspace for table entries is N * 2^width GMP integers.
    // Width seven caps each output table at 128 entries, so even all
    // N message arrays together occupy fewer than 13,000 integers.
    static constexpr int width = 7;
    Integer table[N+1][1 << width], term;
    bool eliminate(const Formula &f, Integer &total, int &best, const int *score) {
        using Mask = uint64_t;
        if (f.n > 64 || f.m > 2*f.n) return false;
        int pos[N+1], order[N], rank[N+1];
        Mask edges[N]{}, scope[N+1];
        for (int i = 0; i < f.n; ++i) pos[f.vars[i]] = i;
        charge(f.n + f.m);
        for (int i = 0; i < f.m; ++i) {
            auto [a,b,c] = f.rows[i];
            int x = pos[a/2], y = pos[b/2], z = c ? pos[c/2] : x;
            Mask clique = (Mask{1} << x) | (Mask{1} << y) | (Mask{1} << z);
            edges[x] |= clique;
            edges[y] |= clique;
            edges[z] |= clique;
        }
        auto first = [](Mask m) { return __builtin_ctzll(m); };
        Mask live = ~Mask{0} >> (64-f.n);
        for (int i = 0; i < f.n; ++i) {
            int chosen = -1, size = width+2;
            for (Mask t = live; t; t &= t-1) {
                int j = first(t), k = __builtin_popcountll(edges[j] & live);
                if (k < size) {
                    size = k;
                    chosen = j;
                    if (k <= 3) break;
                }
            }
            if (chosen < 0) {
                int best_score = -1;
                for (Mask t = live; t; t &= t-1) {
                    int j = first(t), v = f.vars[j], a = score[2*v], b = score[2*v+1];
                    int value = (a+2)*(b+2) * __builtin_popcountll(edges[j] & live);
                    if (value > best_score) { best_score = value; best = v; }
                }
                return false;
            }
            int v = f.vars[chosen];
            order[i] = v;
            rank[v] = i;
            live ^= Mask{1} << chosen;
            scope[v] = edges[chosen] & live;
            for (Mask t = scope[v]; t; t &= t-1) edges[first(t)] |= scope[v];
        }
        int rows[N+1]{}, next[M+1], child[N+1]{}, sibling[N+1];
        for (int i = 0; i < f.m; ++i) {
            auto [a,b,c] = f.rows[i];
            int v = order[std::min({rank[a/2], rank[b/2], c ? rank[c/2] : f.n})];
            next[i+1] = rows[v];
            rows[v] = i+1;
        }
        int bit[N+1]{};
        for (int i = 0; i < f.n; ++i) {
            int v = order[i], parent = f.n;
            int arity = 0;
            bit[v] = 1;
            for (Mask t = scope[v]; t; t &= t-1) {
                int u = f.vars[first(t)];
                parent = std::min(parent,rank[u]);
                bit[u] = 2 << arity++;
            }
            unsigned length = 2u << arity;
            charge(length);

            for (unsigned j = 0; j < length; ++j) {
                auto &entry = table[v][j/2];
                if (!(j&1)) entry = 0;
                auto truth = [&](int lit) { return lit && (bool(j & bit[lit/2]) == bool(lit & 1)); };
                bool valid = true;
                for (int k = rows[v]; k; k = next[k]) {
                    auto [a,b,c] = f.rows[k-1];
                    if (!(truth(a) || truth(b) || truth(c))) {
                        valid = false;
                        break;
                    }
                }
                if (!valid) continue;
                term = price[2*v + (j&1)];
                for (int u = child[v]; u; u = sibling[u]) {
                    unsigned index = 0, step = 1;
                    for (Mask t = scope[u]; t; t &= t-1, step <<= 1)
                        if (j & bit[f.vars[first(t)]]) index += step;
                    term *= table[u][index];
                }
                entry += term;
            }
            if (parent == f.n) total *= table[v][0];
            else {
                int u = order[parent];
                sibling[v] = child[u];
                child[u] = v;
            }
        }
        return true;
    }

    // Rebuild the incidence components after propagation. Count distinct
    // components independently, including free variables as singleton sums.
    Integer solve(Formula &f) {
        charge(f.n + f.m + 1);
        int parent[N+1]{}, score[2*N+2]{};
        auto find = [&](int v) {
            while (parent[v] != v) v = parent[v] = parent[parent[v]];
            return v;
        };
        for (int i = 0; i < f.n; ++i) {
            int v = f.vars[i];
            parent[v] = v;
        }
        for (int i = 0; i < f.m; ++i) {
            auto [a,b,c] = f.rows[i];
            int p = find(a/2);
            parent[find(b/2)] = p;
            if (c) parent[find(c/2)] = p;
            score[a] += c ? 1 : 6;
            score[b] += c ? 1 : 6;
            score[c]++;
        }
        int best = 0, best_score = 0, first = 0;
        bool split = false;
        int live = 0;
        Integer factor = 1;
        for (int i = 0; i < f.n; ++i) {
            int v = f.vars[i], a = score[2*v], b = score[2*v+1];
            if (!(a+b)) { factor *= marginal[v]; continue; }
            f.vars[live++] = v;
            int root = parent[v] = find(v);
            if (!first) first = root;
            split |= first != root;
            int value = (a+1)*(b+1);
            if (value > best_score) { best_score = value; best = v; }
        }
        f.n = live;
        if (!best) return factor;
        if (eliminate(f, factor, best, score)) return factor;
        if (split) {
            for (int i = 0; i < f.n; ++i) {
                int v = f.vars[i];
                if (parent[v] != v) continue;
                Formula part;
                charge(f.m + f.n);
                for (int j = 0; j < f.n; ++j)
                    if (parent[f.vars[j]] == v) part.vars[part.n++] = f.vars[j];
                for (int j = 0; j < f.m; ++j)
                    if (parent[f.rows[j][0]/2] == v) part.rows[part.m++] = f.rows[j];
                factor *= solve(part);
                if (factor == 0) break;
            }
            return factor;
        }
        return factor * (branch(f, 2*best) + branch(f, 2*best+1));
    }
};
}

int main() try {
    Formula f;
    Search s;
    if (!(std::cin >> f.n >> f.m >> s.limit) || f.n < 1 || f.n > N || f.m < 1 || f.m > M)
        throw std::runtime_error("bad TW header");
    for (int v = 1; v <= f.n; ++v) {
        f.vars[v-1] = v;
        auto &a = s.price[2*v], &b = s.price[2*v+1];
        if (!(std::cin >> a >> b) || a <= 0 || b <= 0)
            throw std::runtime_error("TW requires positive weights");
        s.marginal[v] = a+b;
    }
    for (int i = 0; i < f.m; ++i) {
        Row &r = f.rows[i];
        for (auto &x : r) {
            int l;
            if (!(std::cin >> l) || !l || l < -f.n || l > f.n)
                throw std::runtime_error("bad TW literal");
            x = 2*std::abs(l) + (l > 0);
        }
        if (r[0]/2 == r[1]/2 || r[0]/2 == r[2]/2 || r[1]/2 == r[2]/2)
            throw std::runtime_error("repeated TW variable");
    }
    std::string extra;
    if (std::cin >> extra) throw std::runtime_error("trailing TW input");
    auto result = s.solve(f);
    std::cout << (result != 0) << ' ' << result << ' ' << s.spent << '\n';
    return 0;
} catch (const std::exception &e) {
    std::cerr << "TW: " << e.what() << '\n';
    return 1;
}
