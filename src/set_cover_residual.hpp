// Alternate counter for a verified set-valued labelling with a q-clique,
// n <= 64 rows and 2 <= q <= 8 labels. Branches on rows until the residual
// components have at most 12 rows, then counts each by inclusion-exclusion
// over independent sets, summing over label permutations of the anchor.
// Any structural or work limit throws Decline.
#pragma once
#include "set_cover_count.hpp"
#if defined(__SIZEOF_INT128__)
#include <unordered_map>
#define GANAK_SET_COVER_RESIDUAL 1
namespace GanakInt::setcover::residual {
using Wide = __uint128_t;
using Label = std::array<int, 8>;
using Domains = std::array<Mask, 64>;
inline int take(Mask &m) {
    int u = std::countr_zero(m);
    m &= m - 1;
    return u;
}

// Arithmetic is mod 2^128. A component of at most 12 rows and 8 labels has
// at most 2^96 models, so the exact nonnegative result is recovered.
struct Component {
    int q, n;
    uint16_t allowed[8]{}, hits[8][8]{};
    unsigned char code[8][8]{};
    std::vector<uint16_t> indep;
    std::unordered_map<unsigned, Wide> memo;
    Component(const Problem &p, const Domains &adj, const Domains &d, Mask rows, Budget &b)
        : q(p.q), n(std::popcount(rows)), indep(size_t(1) << n) {
        check(n <= 12);
        b.pay(indep.size());
        uint16_t edges[12]{};
        int v[12];
        for (int i = 0; i < n; ++i)
            v[i] = take(rows);
        for (int i = 0; i < n; ++i) {
            for (int k = 0; k < n; ++k)
                if (adj[v[i]] & bit(v[k]))
                    edges[i] |= uint16_t(1u << k);
            for (int j = 0; j < q; ++j)
                if (d[v[i]] & bit(j)) {
                    allowed[j] |= uint16_t(1u << i);
                    for (int c = 0; c < q; ++c)
                        if (p.eligible[v[i]] & bit(c))
                            hits[j][c] |= uint16_t(1u << i);
                }
        }
        // Labels with the same effect share a memo key.
        for (int j = 0; j < q; ++j)
            for (int c = 0; c < q; ++c) {
                int k = 0;
                while (hits[j][k] != hits[j][c])
                    ++k;
                code[j][c] = k;
            }
        indep[0] = 1;
        for (unsigned s = 1; s < indep.size(); ++s) {
            unsigned r = s & (s - 1);
            indep[s] = indep[r] + indep[r & ~edges[std::countr_zero(s)]];
        }
    }
    // Slot j carries label perm[j]. Rows in s are forced to miss every
    // eligible label; signed sum over s.
    Wide count(const Label &perm, Budget &b) {
        unsigned key = 0;
        for (int j = 0; j < q; ++j)
            key = (key << 3) | code[j][perm[j]];
        if (auto it = memo.find(key); it != memo.end())
            return it->second;
        uint16_t bad[8];
        for (int j = 0; j < q; ++j)
            bad[j] = hits[j][perm[j]];
        b.pay(indep.size() * q);
        ++b.terms;
        Wide sum = 0;
        for (unsigned s = 0; s < indep.size(); ++s) {
            Wide prod = 1;
            for (int j = 0; j < q; ++j)
                prod *= indep[allowed[j] & ~(s & bad[j])];
            if (std::popcount(s) & 1)
                sum -= prod;
            else
                sum += prod;
        }
        memo.emplace(key, sum);
        return sum;
    }
};

struct Engine {
    const Problem &p;
    Budget &b;
    Domains adj{};
    Mask anchor_rows = 0, tight = 0;
    Label labels{};
    unsigned long multiplicity = 1;
    mpz_class answer = 0;
    // Rows of any q-clique choose singletons. The first clique names the
    // slots, whose labels are assigned by the permutation sum.
    void cliques(Mask cand, Mask chosen, int left) {
        b.pay();
        if (!left) {
            tight |= chosen;
            if (!anchor_rows)
                anchor_rows = chosen;
            return;
        }
        while (std::popcount(cand) >= left) {
            int u = take(cand);
            cliques(cand & adj[u], chosen | bit(u), left - 1);
        }
    }
    // Residual conflicts only matter between rows sharing an open slot.
    std::vector<Mask> split(Mask live, const Domains &d) {
        std::vector<Mask> parts;
        while (live) {
            Mask todo = live & -live, part = todo;
            live ^= todo;
            while (todo) {
                int u = take(todo);
                for (Mask a = adj[u] & live; a;) {
                    int v = take(a);
                    if (d[u] & d[v]) {
                        todo |= bit(v);
                        part |= bit(v);
                        live ^= bit(v);
                    }
                }
            }
            parts.push_back(part);
        }
        return parts;
    }
    // Live rows may use any nonempty subset of their domain; decided rows use
    // exactly their domain.
    void evaluate(Mask live, const std::vector<Mask> &parts, const Domains &d) {
        std::vector<Component> children;
        std::vector<int> fixed, isolated;
        for (int u = 0; u < p.n; u++)
            if (!(live & bit(u)) && p.eligible[u] != mask(p.q))
                fixed.push_back(u);
        for (auto part : parts) {
            if (std::has_single_bit(part))
                isolated.push_back(std::countr_zero(part));
            else
                children.emplace_back(p, adj, d, part, b);
        }
        Label perm = labels;
        mpz_class subtotal = 0, tmp;
        do {
            b.pay(1 + fixed.size() + isolated.size() + children.size());
            ++b.dp;
            auto hit = [&](int u) {
                int k = 0;
                for (Mask x = d[u]; x;)
                    if (p.eligible[u] & bit(perm[take(x)]))
                        ++k;
                return k;
            };
            bool ok = true;
            for (int u : fixed)
                if (!hit(u)) {
                    ok = false;
                    break;
                }
            if (!ok)
                continue;
            mpz_class prod = 1;
            for (int u : isolated) {
                int width = std::popcount(d[u]), h = hit(u);
                if (!h) {
                    ok = false;
                    break;
                }
                prod *= (1UL << width) - (1UL << (width - h));
            }
            if (!ok)
                continue;
            for (auto &child : children) {
                Wide z = child.count(perm, b);
                if (!z) {
                    ok = false;
                    break;
                }
                mpz_import(tmp.get_mpz_t(), 1, 1, sizeof(z), 0, 0, &z);
                prod *= tmp;
            }
            if (ok)
                subtotal += prod;
        } while (std::next_permutation(perm.begin(), perm.begin() + p.q));
        answer += subtotal * multiplicity;
    }
    void rec(Mask live, Domains d, Mask forced) {
        b.pay(p.n);
        ++b.search;
        while (forced) {
            int u = take(forced);
            live ^= bit(u);
            for (Mask a = adj[u] & live; a;) {
                int v = take(a);
                d[v] &= ~d[u];
                if (!d[v])
                    return;
                if (std::has_single_bit(d[v]))
                    forced |= bit(v);
            }
        }
        int u = -1;
        if (live & tight) {
            for (Mask a = live & tight; a;) {
                int v = take(a);
                if (u < 0 || std::popcount(d[v]) < std::popcount(d[u]))
                    u = v;
            }
        } else {
            auto parts = split(live, d);
            Mask largest = 0;
            for (auto part : parts)
                if (std::popcount(part) > std::popcount(largest))
                    largest = part;
            if (std::popcount(largest) <= 12) {
                evaluate(live, parts, d);
                return;
            }
            // Branch on an articulation row if any, else on a small domain.
            std::pair<int, int> best{100, 100};
            for (Mask a = largest; a;) {
                int v = take(a), width = 0;
                b.pay(uint64_t(p.n) * p.n);
                for (auto part : split(largest ^ bit(v), d))
                    width = std::max(width, std::popcount(part));
                auto score = std::pair(width, std::popcount(d[v]));
                if (score < best) {
                    best = score;
                    u = v;
                }
            }
        }
        Mask available = d[u];
        for (Mask sub = available; sub; sub = (sub - 1) & available) {
            if ((tight & bit(u)) && !std::has_single_bit(sub))
                continue;
            d[u] = sub;
            rec(live, d, bit(u));
        }
    }
    mpz_class run() {
        check(p.n >= 1 && p.n <= 64 && p.q >= 2 && p.q <= 8);
        for (int u = 0; u < p.n; ++u)
            for (int v : p.adj[u])
                adj[u] |= bit(v);
        cliques(mask(p.n), 0, p.q);
        check(anchor_rows != 0);
        // Labels with equal eligibility columns are interchangeable: enumerate
        // one permutation per class and multiply.
        std::map<Mask, std::vector<int>> classes;
        for (int c = 0; c < p.q; ++c) {
            Mask col = 0;
            for (int u = 0; u < p.n; ++u)
                if (p.eligible[u] & bit(c))
                    col |= bit(u);
            classes[col].push_back(c);
        }
        int i = 0;
        for (const auto &[col, v] : classes)
            for (unsigned j = 0; j < v.size(); ++j) {
                labels[i++] = v[0];
                multiplicity *= j + 1;
            }
        std::sort(labels.begin(), labels.begin() + p.q);
        Domains d;
        d.fill(mask(p.q));
        i = 0;
        for (Mask a = anchor_rows; a;)
            d[take(a)] = bit(i++);
        rec(mask(p.n), d, anchor_rows);
        return answer;
    }
};
inline mpz_class solve(const Problem &p, Budget &b) { return Engine{p, b}.run(); }
} // namespace GanakInt::setcover::residual
#endif
