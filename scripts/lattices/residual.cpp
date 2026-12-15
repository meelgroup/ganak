// Ordinary model count for any small binary CNF via forced-set caching.
// Compile: g++ -O3 -march=native -std=c++17 residual.cpp -lgmpxx -lgmp -o residual
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <iostream>
#include <sstream>
#include <fstream>
#include <chrono>
#include <gmpxx.h>
#include <sys/resource.h>
using namespace std;
using u = uint64_t;
struct Unsupported {
    string why;
};
struct Binary {
    int n = -1, m = -1;
    vector<pair<int, int>> clauses;
    vector<int> unit;
    bool unsat = false;
    vector<vector<int>> edges;
    vector<int> pinned, live;
    vector<vector<int>> closure;
    vector<vector<int>> graph;
    Binary(string f) {
        ifstream file(f);
        if (!file)
            throw Unsupported{"cannot read file"};
        string row;
        vector<int> ls;
        int count = 0;
        while (getline(file, row)) {
            istringstream is(row);
            string s;
            if (!(is >> s))
                continue;
            if (s == "c") {
                if (is >> s) {
                    if (s == "ind" || s == "p" || s == "weight" || s == "project" || s == "show" ||
                        (s == "t" && (!(is >> s) || s != "mc")))
                        throw Unsupported{"semantics"};
                }
                continue;
            }
            if (s == "p") {
                if (n != -1 || !(is >> s >> n >> m) || s != "cnf" || n < 0 || m < 0 || n > 4096 || (is >> s))
                    throw Unsupported{"header"};
                continue;
            }
            if (n < 0)
                throw Unsupported{"header"};
            do {
                size_t used = 0;
                auto x = stoll(s, &used);
                if (used != s.size() || x > n || x < -n)
                    throw Unsupported{"range"};
                if (x) {
                    ls.push_back(int((labs(x) - 1) * 2 + (x < 0)));
                    continue;
                }
                count++;
                sort(ls.begin(), ls.end());
                ls.erase(unique(ls.begin(), ls.end()), ls.end());
                if (ls.empty())
                    unsat = true;
                else if (ls.size() == 1)
                    unit.push_back(ls[0]);
                else if (ls.size() == 2) {
                    if ((ls[0] ^ 1) != ls[1])
                        clauses.emplace_back(ls[0], ls[1]);
                } else
                    throw Unsupported{"nonbinary"};
                ls.clear();
            } while (is >> s);
        }
        if (!ls.empty() || n < 0 || m != count)
            throw Unsupported{"count"};
        if (unsat)
            return;
        edges.resize(n * 2);
        pinned.resize(n, -1);
        closure.resize(n * 2);
        graph.resize(n);
        for (auto [i, j] : clauses) {
            edges[i ^ 1].push_back(j);
            edges[j ^ 1].push_back(i);
            graph[i / 2].push_back(j / 2);
            graph[j / 2].push_back(i / 2);
        }
        vector<int> seen(2 * n, -1);
        for (int i = 0; i < 2 * n; i++) {
            auto &q = closure[i];
            q.push_back(i);
            seen[i] = i;
            for (size_t p = 0; p < q.size(); p++) {
                int x = q[p];
                if (seen[x ^ 1] == i) {
                    unit.push_back(i ^ 1);
                    break;
                }
                for (int y : edges[x])
                    if (seen[y] != i) {
                        seen[y] = i;
                        q.push_back(y);
                    }
            }
        }
        for (int i : unit)
            for (int j : closure[i]) {
                if (pinned[j / 2] == (j ^ 1)) {
                    unsat = true;
                    return;
                }
                pinned[j / 2] = j;
            }
        for (int i = 0; i < n; i++)
            if (pinned[i] < 0)
                live.push_back(i);
    }
};
template <int W> struct Bits {
    array<u, W> z = {};
    bool operator==(const Bits &o) const { return z == o.z; }
    inline void set(int x) { z[x >> 6] |= u(1) << (x & 63); }
    inline void clear(int x) { z[x >> 6] &= ~(u(1) << (x & 63)); }
    inline int first() const {
        for (int i = 0; i < W; i++)
            if (z[i])
                return 64 * i + __builtin_ctzll(z[i]);
        return W * 64;
    }
    inline int pop() const {
        int c = 0;
        for (int i = 0; i < W; i++)
            c += __builtin_popcountll(z[i]);
        return c;
    }
    inline bool any() const {
        u h = 0;
        for (int i = 0; i < W; i++)
            h |= z[i];
        return h;
    }
    inline u hash() const {
        u h = 0;
        for (int i = 0; i < W; i++)
            h += z[i] * (0x9e3779b97f4a7c15ull + u(i) * 0xd6e8feb86659fd92ull);
        h ^= h >> 29;
        h *= 0x319642b2d24d8ec3ull;
        return h ^ (h >> 32);
    }
    inline Bits operator&(Bits b) const {
        for (int i = 0; i < W; i++)
            b.z[i] &= z[i];
        return b;
    }
    inline Bits operator-(Bits b) const {
        for (int i = 0; i < W; i++)
            b.z[i] = z[i] & ~b.z[i];
        return b;
    }
    inline Bits operator|(Bits b) const {
        for (int i = 0; i < W; i++)
            b.z[i] |= z[i];
        return b;
    }
    inline Bits &operator|=(const Bits &b) {
        for (int i = 0; i < W; i++)
            z[i] |= b.z[i];
        return *this;
    }
};
template <int W> struct Counter {
    using B = Bits<W>;
    array<B, W * 64> neigh, reach0, reach1;
    array<int, W * 64> priority;
    struct Slot {
        B key;
        mpz_class answer;
    };
    size_t mask;
    vector<Slot> tab;
    B all;
    int style;
    uint64_t calls = 0, hits = 0, caches = 0, probes = 0;
    Counter(const Binary &a, int bits, int style0, const vector<int> &order)
        : mask((u(1) << bits) - 1), tab(mask + 1), style(style0) {
        vector<int> mapping(a.n, -1);
        for (int i = 0; i < int(a.live.size()); i++) {
            mapping[a.live[i]] = i;
            all.set(i);
            priority[i] = 1;
        }
        for (int i = 0; i < int(a.live.size()); i++) {
            int v = a.live[i];
            for (int j : a.graph[v])
                if (mapping[j] >= 0)
                    neigh[i].set(mapping[j]);
            for (int j : a.closure[2 * v])
                if (mapping[j / 2] >= 0)
                    reach0[i].set(mapping[j / 2]);
            for (int j : a.closure[2 * v + 1])
                if (mapping[j / 2] >= 0)
                    reach1[i].set(mapping[j / 2]);
        }
        for (int i = 0; i < int(order.size()); i++) {
            if (order[i] < 1 || order[i] > a.n)
                throw Unsupported{"order out of range"};
            int x = mapping[order[i] - 1];
            if (x >= 0)
                priority[x] = int(order.size()) - i;
        }
    }
    int select(B s) {
        int score = -1, who = -1;
        B v = s;
        while (v.any()) {
            int i = v.first();
            v.clear(i);
            int a = (s & reach0[i]).pop(), b = (s & reach1[i]).pop(), d = (s & neigh[i]).pop();
            int p = (2 * a - 1) * (2 * b - 1);
            int w = 0;
            switch (style) {
            case 0:
                w = p * 12 + d;
                break;
            case 1:
                w = d * 20 + a + b;
                break;
            case 2:
                w = p * (5 + d);
                break;
            case 3:
                w = priority[i];
                break;
            case 4:
                w = (a + b) * 10 + d;
                break;
            case 5:
                w = priority[i] * (d + 3);
                break;
            case 6:
                w = priority[i] * (d + 10);
                break;
            default:
                w = priority[i] * p;
                break;
            }
            if (w > score) {
                score = w;
                who = i;
            }
        }
        return who;
    }
    B component(B s, int x) {
        B avail = s, todo;
        todo.set(x);
        avail.clear(x);
        while (todo.any()) {
            int i = todo.first();
            todo.clear(i);
            todo |= avail & neigh[i];
            avail = avail - neigh[i];
            if (!avail.any())
                return s;
        }
        return s - avail;
    }
    mpz_class count(B s) {
        calls++;
        if (!s.any())
            return 1;
        int n = s.pop();
        if (n == 1)
            return 2;
        Slot &slot = tab[s.hash() & mask];
        if (slot.key == s) {
            hits++;
            return slot.answer;
        }
        int isolated = 0;
        B v = s;
        while (v.any()) {
            int x = v.first();
            v.clear(x);
            if (!(s & neigh[x]).any()) {
                s.clear(x);
                isolated++;
            }
        }
        if (isolated) {
            mpz_class a = count(s);
            a <<= isolated;
            return a;
        }
        int x = select(s);
        B c = component(s, x);
        mpz_class f;
        if (c == s) {
            f = count(s - reach0[x]);
            f += count(s - reach1[x]);
        } else {
            f = count(c);
            f *= count(s - c);
        }
        caches++;
        slot.key = s;
        slot.answer = f;
        return f;
    }
};
template <int W> void process(Binary &a, int bits, int style, vector<int> &order) {
    Counter<W> cpu(a, bits, style, order);
    auto ans = cpu.count(cpu.all);
    cout << "count " << ans << "\ncalls " << cpu.calls << "\nhits " << cpu.hits << "\ncached " << cpu.caches
         << "\n";
}
#ifndef RESIDUAL_LIBRARY
int main(int argc, char **argv) {
    auto start = chrono::steady_clock::now();
    if (argc < 2) {
        cerr << "usage: residual formula.cnf [cache_bits=20] [style=0] [order-path]\n";
        return 1;
    }
    try {
        int bits = argc > 2 ? stoi(argv[2]) : 20, style = argc > 3 ? stoi(argv[3]) : 0;
        if (bits < 0 || bits > 23)
            throw Unsupported{"cache"};
        Binary a(argv[1]);
        vector<int> order;
        if (argc > 4) {
            ifstream f(argv[4]);
            int x;
            while (f >> x)
                order.push_back(x);
        }
        int n = a.live.size();
        cout << "live " << n << endl;
        if (a.unsat)
            cout << "count 0\n";
        else if (n <= 64)
            process<1>(a, bits, style, order);
        else if (n <= 128)
            process<2>(a, bits, style, order);
        else if (n <= 192)
            process<3>(a, bits, style, order);
        else if (n <= 256)
            process<4>(a, bits, style, order);
        else if (n <= 320)
            process<5>(a, bits, style, order);
        else if (n <= 512)
            process<8>(a, bits, style, order);
        else
            throw Unsupported{"residual size"};
    } catch (const Unsupported &x) {
        cerr << "unsupported " << x.why << "\n";
        return 2;
    } catch (const exception &x) {
        cerr << "error " << x.what() << "\n";
        return 2;
    }
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    cout << "wall " << chrono::duration<double>(chrono::steady_clock::now() - start).count() << "\ncpu "
         << double(clock()) / CLOCKS_PER_SEC << "\nmaxrss_kib " << ru.ru_maxrss << "\n";
}

#endif
