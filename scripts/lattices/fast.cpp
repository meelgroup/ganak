// Static suffix splitting for exact binary clauses. Smaller counters stay
// in 128-bit registers. Overflow is detected and reports an explicit error.
#define RESIDUAL_LIBRARY
#include "residual.cpp"
#include <random>
using U = __uint128_t;
string dec(U v) {
    if (v < 10)
        return to_string((int)v);
    return dec(v / 10) + to_string((int)(v % 10));
}
U add(U x, U y) {
    U z;
    if (__builtin_add_overflow(x, y, &z))
        throw Unsupported{"overflow, use arbitrary-precision residual"};
    return z;
}
U mul(U x, U y) {
    U z;
    if (__builtin_mul_overflow(x, y, &z))
        throw Unsupported{"overflow, use arbitrary-precision residual"};
    return z;
}
template <int W> struct Fast {
    using B = Bits<W>;
    array<B, W * 64> neigh, reach0, reach1, cc;
    struct Slot {
        B key;
        u lo, hi;
    };
    size_t mask;
    vector<Slot> tab;
    B all;
    int style;
    uint64_t calls = 0, hits = 0, caches = 0, isolated = 0, splits = 0;
    Fast(Binary &a, int bits, int style0, const vector<int> &order)
        : mask((u(1) << bits) - 1), tab(mask + 1), style(style0) {
        vector<int> mapping(a.n, -1), live;
        for (int i : order) {
            if (i <= 0 || i > a.n)
                throw Unsupported{"order out of range"};
            if (a.pinned[i - 1] < 0 && mapping[i - 1] < 0) {
                mapping[i - 1] = live.size();
                live.push_back(i - 1);
            }
        }
        for (int i : a.live)
            if (mapping[i] < 0) {
                mapping[i] = live.size();
                live.push_back(i);
            }
        for (int i = 0; i < int(live.size()); i++) {
            int v = live[i];
            all.set(i);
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
        B remaining = all;
        for (int i = 0; i < int(live.size()); i++) {
            cc[i] = component(remaining, i);
            remaining.clear(i);
        }
    }
    inline u hash(B s) const {
        constexpr array<u, 8> constants = {
            0x9e3779b97f4a7c15ull, 0x92725f32fbe72dc9ull, 0x2545f4914f6cdd1dull, 0x94d049bb133111ebull,
            0x243f6a8885a308d3ull, 0xa4093822299f31d1ull, 0x13198a2e03707345ull, 0x9216d5d98979fb1bull};
        u h = 0;
        for (int i = 0; i < W; i++)
            h += s.z[i] * constants[i];
        h ^= h >> 31;
        h *= 0xd6e8feb86659fd93ull;
        h ^= h >> 32;
        return h;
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
    template <int D> U count(B s) {
        calls++;
        if (!s.any())
            return 1;
        int x = s.first();
        if (!(s & neigh[x]).any()) {
            isolated++;
            s.clear(x);
            return mul(2, count<D>(s));
        }
        B block = s & cc[x];
        if (!(block == s)) {
            splits++;
            U left = count<D>(block);
            return mul(left, count<D>(s - block));
        }
        Slot &slot = tab[hash(s) & mask];
        if (slot.key == s) {
            hits++;
            return (U(slot.hi) << 64) | slot.lo;
        }
        if constexpr (D == 1)
            block = component(s, x);
        if constexpr (D == 2)
            if (s.pop() < 40)
                block = component(s, x);
        if constexpr (D == 3)
            if (s.pop() > 30)
                block = component(s, x);
        if constexpr (D == 4)
            if ((s & neigh[x]).pop() < 3)
                block = component(s, x);
        U f;
        if (block == s) {
            U a = count<D>(s - reach0[x]);
            f = add(a, count<D>(s - reach1[x]));
        } else {
            splits++;
            U a = count<D>(block);
            f = mul(a, count<D>(s - block));
        }
        caches++;
        slot.key = s;
        slot.lo = u(f);
        slot.hi = u(f >> 64);
        return f;
    }
    U run() {
        if (style == 1)
            return count<1>(all);
        if (style == 2)
            return count<2>(all);
        if (style == 3)
            return count<3>(all);
        if (style == 4)
            return count<4>(all);
        return count<0>(all);
    }
};
template <int W> void solve(Binary &a, int bits, int style, vector<int> &order) {
    Fast<W> cpu(a, bits, style, order);
    U ans = cpu.run();
    cout << "count " << dec(ans) << "\ncalls " << cpu.calls << "\nhits " << cpu.hits << "\ncached "
         << cpu.caches << "\nsplits " << cpu.splits << "\nisolated " << cpu.isolated << "\n";
}
#ifndef FAST_COUNTER_LIBRARY
int main(int argc, char **argv) {
    auto start = chrono::steady_clock::now();
    if (argc < 2) {
        cerr << "usage: fast formula.cnf [cache_bits=20] [style=0] [order-path]\n";
        return 1;
    }
    try {
        int bits = argc > 2 ? stoi(argv[2]) : 20, style = argc > 3 ? stoi(argv[3]) : 0;
        if (bits < 0 || bits > 24)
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
            solve<1>(a, bits, style, order);
        else if (n <= 128)
            solve<2>(a, bits, style, order);
        else if (n <= 192)
            solve<3>(a, bits, style, order);
        else if (n <= 256)
            solve<4>(a, bits, style, order);
        else if (n <= 320)
            solve<5>(a, bits, style, order);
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
