// SPDX-License-Identifier: MIT
// Standalone check for an unweighted, unprojected CNF with positive selector
// bridges and binary guards. No Ganak includes, linkage, or search trace.
// g++ -std=c++20 -O3 -march=x86-64-v3 check_incidence.cpp -lgmpxx -lgmp
// ./a.out < instance.cnf
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>
#include <gmpxx.h>

namespace {
using namespace std;
using W = uint64_t;
using U = __uint128_t;
using Histogram = map<W, W>;

void require(bool ok) {
    if (!ok) throw runtime_error("unsupported formula or arithmetic bound");
}

// Identify bridge variables syntactically, then partition everything left
// by graph traversal. Check every local assignment against the actual rows.
struct Input {
    unsigned k = 0, rows = 0;
    Histogram h;
    Input() {
        int n = 0, m = 0;
        vector<vector<int>> clauses;
        for (string line; getline(cin, line);) {
            istringstream in(line);
            string token;
            if (!(in >> token)) continue;
            if (token == "c") {
                if (in >> token) require(token != "p" && (token != "t" || (in >> token && token == "mc")));
                continue;
            }
            if (token == "p") {
                require(!n && (in >> token >> n >> m) && token == "cnf" && n > 0 && n <= 10000 && m > 0);
                continue;
            }
            istringstream row(line);
            auto &c = clauses.emplace_back();
            int x;
            while (row >> x && x) {
                require(x >= -n && x <= n);
                c.push_back(x);
            }
            require(row && !c.empty() && !(row >> token));
        }
        require(int(clauses.size()) == m);
        vector<int> bridge(n + 1, -1), local(n + 1, -1);
        vector<vector<int>> graph(n + 1);
        for (const auto &c : clauses)
            if (c.size() > 2 && *min_element(c.begin(), c.end()) > 0) {
                if (!k) k = unsigned(c.size());
                require(c.size() == k);
                for (int x : c) {
                    require(bridge[x] < 0);
                    bridge[x] = int(rows);
                }
                ++rows;
            }
        require(k >= 3 && k <= 6 && rows >= 2 && rows <= 42);
        vector<vector<int>> local_clauses;
        for (const auto &c : clauses) {
            if (c.size() > 2 && *min_element(c.begin(), c.end()) > 0) continue;
            for (int x : c)
                if (bridge[abs(x)] >= 0) {
                    require(c.size() == 2 && x < 0 && bridge[abs(c[0] + c[1] - x)] < 0);
                }
            local_clauses.push_back(c);
            for (int x : c) {
                graph[abs(x)].push_back(abs(c.front()));
                graph[abs(c.front())].push_back(abs(x));
            }
        }
        vector<int> block(n + 1);
        unsigned blocks = 0;
        for (int root = 1; root <= n; ++root) {
            if (block[root]) continue;
            int id = int(++blocks);
            vector<int> queue{root};
            block[root] = id;
            unsigned width = 0;
            W seen = 0;
            for (size_t i = 0; i < queue.size(); ++i) {
                int x = queue[i];
                if (bridge[x] < 0) local[x] = int(width++);
                else {
                    W bit = W(1) << bridge[x];
                    require(!(seen & bit));
                    seen |= bit;
                }
                for (int y : graph[x])
                    if (!block[y]) {
                        block[y] = id;
                        queue.push_back(y);
                    }
            }
            require(width <= 20 && seen == (W(1) << rows) - 1);
            vector<vector<int>> private_rows;
            for (auto &c : local_clauses)
                if (block[abs(c[0])] == id) private_rows.push_back(c);
            Histogram g;
            for (unsigned assignment = 0; assignment < (1u << width); ++assignment) {
                W enabled = seen;
                bool ok = true;
                for (const auto &c : private_rows) {
                    bool sat = false;
                    int guard = -1;
                    for (int x : c) {
                        if (bridge[abs(x)] >= 0) guard = bridge[abs(x)];
                        else sat |= bool(assignment >> local[abs(x)] & 1) == (x > 0);
                    }
                    if (sat) continue;
                    if (guard < 0) {
                        ok = false;
                        break;
                    }
                    enabled &= ~(W(1) << guard);
                }
                if (ok) ++g[enabled];
            }
            if (blocks == 1) h = g;
            require(h == g);
        }
        require(blocks == k && !h.empty());
    }
};

// For a set T of rows not forced false, F(T) is the private count including
// all selector choices. Each assignment with support S gives 2^|S intersect T|.
// The finite difference of F^k across all rows counts full covers. Choose two
// nonempty disjoint axes never met by one support, so F = A + B at fixed Z.
struct Split {
    W left = 0, right = 0, rest = 0;
    Split(const Input &in) {
        W all = (W(1) << in.rows) - 1;
        auto opposite = [&](W p) {
            W q = all ^ p;
            for (auto [s, w] : in.h)
                if (s & p) q &= ~s;
            return q;
        };
        set<W> masks{all};
        for (unsigned i = 0; i < in.rows; ++i) {
            W q = opposite(W(1) << i);
            auto previous = masks;
            for (W s : previous) masks.insert(q & s);
            require(masks.size() <= 65536);
        }
        W best = ~W(0);
        for (W a : masks) {
            W b = opposite(a);
            if (!a || !b || popcount(a) > 6 || popcount(b) > 6) continue;
            W z = all ^ a ^ b;
            if (popcount(z) > 30) continue;
            W cost = ((W(1) << popcount(a)) + (W(1) << popcount(b))) << popcount(z);
            if (cost >= best) continue;
            left = a;
            right = b;
            rest = z;
            best = cost;
        }
        require(left && right);
        cerr << "Axis cells " << best << ", split " << popcount(left) << " + "
             << popcount(right) << " + " << popcount(rest) << '\n';
    }
};

// All arithmetic modulo 2^192, with an independent upper bound on the result.
struct Wide {
    U lo = 0;
    W hi = 0;
    void add(Wide x) {
        lo += x.lo;
        hi += x.hi + (lo < x.lo);
    }
    void sub(Wide x) {
        hi -= x.hi + (lo < x.lo);
        lo -= x.lo;
    }
    void mul(W x) {
        U a = U(W(lo)) * x;
        U b = U(W(lo >> 64)) * x + (a >> 64);
        hi = hi * x + W(b >> 64);
        lo = (b << 64) | W(a);
    }
    Wide times(Wide y) const {
        U a = U(W(lo)) * W(y.lo);
        U b = U(W(lo >> 64)) * W(y.lo) + (a >> 64);
        W c = hi * W(y.lo) + W(b >> 64) + W(lo) * y.hi + W(lo >> 64) * W(y.lo >> 64);
        b = U(W(lo)) * W(y.lo >> 64) + W(b);
        return {(b << 64) | W(a), c + W(b >> 64)};
    }
    mpz_class integer() const {
        mpz_class z;
        W a[] = {W(lo), W(lo >> 64), hi};
        mpz_import(z.get_mpz_t(), 3, -1, sizeof(W), 0, 0, a);
        return z;
    }
};

unsigned pack(W mask, W axis) {
    unsigned r = 0, bit = 1;
    while (axis) {
        if (mask & (axis & -axis)) r |= bit;
        axis &= axis - 1;
        bit <<= 1;
    }
    return r;
}

struct Table {
    struct Term {
        unsigned high, pos;
        W weight;
    };
    vector<Term> terms;
    alignas(64) array<W, 4096> a;
    unsigned bits, width;
    W maximum = 0;
    explicit Table(W axis) : bits(popcount(axis)), width(1u << bits) {}
    void add(W s, W axis, W rest, W w) {
        unsigned t = pack(s, rest);
        terms.push_back({t >> 6, (t % 64) * width + pack(s, axis), w});
        U bound = U(maximum) + (U(w) << popcount(s));
        require(bound <= ~W(0));
        maximum = W(bound);
    }
    // One small tensor product for the axis and six separator bits.
    void compute(unsigned high, unsigned size) {
        fill_n(a.begin(), size, W(0));
        for (auto t : terms) a[t.pos] += t.weight << popcount(t.high & high);
        for (unsigned step = 1; step < size; step *= 2)
            for (unsigned base = 0; base < size; base += 2 * step)
                for (unsigned i = base; i < base + step; ++i) {
                    a[i] += a[i + step];
                    a[i + step] += a[i];
                }
    }
    array<Wide, 6> moments(unsigned offset) const {
        const W *v = a.data() + offset * width;
        array<Wide, 6> result{};
        // Axis differences count covers of just that axis, hence are
        // nonnegative. At most 64 summands of <2^(24*j) fit the chosen
        // 64-bit or 128-bit accumulator for powers j=1..5.
        if (v[width - 1] < (W(1) << 24)) {
            W p1 = 0, p2 = 0;
            U p3 = 0, p4 = 0, p5 = 0;
            for (unsigned i = 0; i < width; i += 2) {
                unsigned pos = i | ((popcount(i) ^ bits) & 1);
                W x = v[pos], y = v[pos ^ 1];
                W xx = x * x, yy = y * y;
                U u = U(xx) * xx, w = U(yy) * yy;
                p1 += x - y;
                p2 += xx - yy;
                p3 += U(x) * xx - U(y) * yy;
                p4 += u - w;
                p5 += u * x - w * y;
            }
            result[1].lo = p1;
            result[2].lo = p2;
            result[3].lo = p3;
            result[4].lo = p4;
            result[5].lo = p5;
        } else {
            for (unsigned i = 0; i < width; ++i) {
                Wide p{1};
                for (unsigned j = 1; j <= 5; ++j) {
                    p.mul(v[i]);
                    if ((popcount(i) ^ bits) & 1) result[j].sub(p);
                    else result[j].add(p);
                }
            }
        }
        return result;
    }
};

mpz_class check(const Input &input) {
    Split s(input);
    Table a(s.left), b(s.right);
    for (auto [m, w] : input.h) {
        require(!(m & s.left) || !(m & s.right));
        if (m & s.right) b.add(m, s.right, s.rest, w);
        else a.add(m, s.left, s.rest, w);
    }
    // At least one block must come from each side, since each
    // axis is nonempty and only one side can touch its rows.
    mpz_class bound = mpz_class(min(a.maximum, b.maximum)) * input.k;
    W binomial[7]{1};
    for (unsigned i = 1; i < input.k; ++i) {
        bound *= mpz_class(a.maximum) + b.maximum;
        binomial[i] = binomial[i - 1] * (input.k + 1 - i) / i;
    }
    require(bound < (mpz_class(1) << 192));
    unsigned total = 1u << popcount(s.rest);
    unsigned width = min(64u, total);
    Wide answer;
    for (unsigned base = 0; base < total; base += width) {
        a.compute(base >> 6, width * a.width);
        b.compute(base >> 6, width * b.width);
        for (unsigned t = 0; t < width; ++t) {
            auto x = a.moments(t), y = b.moments(t);
            Wide subtotal;
            for (unsigned i = 1; i < input.k; ++i) {
                Wide p = x[i].times(y[input.k - i]);
                p.mul(binomial[i]);
                subtotal.add(p);
            }
            if ((popcount(base + t) ^ popcount(s.rest)) & 1) answer.sub(subtotal);
            else answer.add(subtotal);
        }
        if ((base + width) % (1u << 25) == 0) cerr << base + width << " separators\n";
    }
    require(answer.integer() <= bound);
    return answer.integer();
}
} // namespace

int main() try {
    cout << check(Input{}) << '\n';
} catch (const exception &e) {
    cerr << e.what() << '\n';
    return 1;
}
