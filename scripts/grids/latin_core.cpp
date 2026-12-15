// Count labelled Latin squares of orders 1..9 with arbitrary disjoint pairs
// of rows and columns. Every selected pair of rows x selected pair of columns
// is a four-cell all-different. The CNF gate that verifies this is in latin.py.
// g++ -O3 -march=native -std=c++17 latin_core.cpp -o latin_core
#include <algorithm>
#include <array>
#include <cstdint>
#include <chrono>
#include <cstdlib>
#include <cstdio>
#include <vector>
#include <iostream>
#include <unordered_map>
#include <map>
#include <memory>
#include <stdexcept>
#include <sys/resource.h>
using namespace std;
using u = uint64_t;
using wide = __uint128_t;
constexpr int MAX_N = 9;
using G = array<int, MAX_N>;
static int n, full;
static u fac[MAX_N + 1];
static int pop(int x) { return __builtin_popcount(x); }
static int first(int x) { return __builtin_ctz(x); }
static void require(bool test, const char *why) {
    if (!test)
        throw runtime_error(why);
}
static string out(wide x) {
    string s;
    do {
        s = char('0' + x % 10) + s;
        x /= 10;
    } while (x);
    return s;
}
static auto start = chrono::steady_clock::now();
static double elapsed() { return chrono::duration<double>(chrono::steady_clock::now() - start).count(); }
static G inverse(const G &g) {
    G h = {};
    for (int i = 0; i < n; i++)
        h[i] = g[i] ^ full;
    return h;
}
static u mix(u x) {
    x ^= x >> 29;
    x *= 0xa24baed4963ee407ull;
    x ^= x >> 32;
    return x;
}
struct Features {
    G row;
    G colors = {};
    u fingerprint = 0;
    Features(const G &g) : row(g) {
        for (int i = 0; i < n; i++) {
            // Multiplicity profile of intersection sizes is a cheap invariant.
            int v = 0;
            for (int j = 0; j < n; j++)
                v += 1 << (pop(g[i] & g[j]) * 4);
            colors[i] = v;
        }
        // Refine from colors and pairwise intersections. The hash is only a
        // bucket, all identifications are certified by a permutation below.
        for (int i = 0; i < n; i++) {
            u x = 0;
            for (int j = 0; j < n; j++)
                x += mix(u(colors[j]) + (u(pop(g[i] & g[j])) << 32));
            fingerprint += mix(x + u(colors[i]));
        }
    }
};
struct Iso {
    const Features &a;
    const Features &b;
    G order = {}, candidates = {}, mapto = {};
    u count = 0;
    Iso(const Features &x, const Features &y) : a(x), b(y) {
        for (int i = 0; i < n; i++) {
            order[i] = i;
            for (int j = 0; j < n; j++)
                if (a.colors[i] == b.colors[j])
                    candidates[i] |= 1 << j;
        }
        for (int i = 1; i < n; i++) {
            int t = i;
            while (t && pop(candidates[order[t]]) < pop(candidates[order[t - 1]])) {
                swap(order[t], order[t - 1]);
                t--;
            }
        }
    }
    template <bool stop> bool rec(int k, int available, int blocks, const G &aa, const G &bb) {
        if (k == n) {
            u ways = 1;
            for (int z = 0; z < blocks; z++)
                ways *= fac[pop(aa[z])];
            count += ways;
            return stop;
        }
        int i = order[k], A = a.row[i];
        for (int pool = candidates[i] & available; pool; pool &= pool - 1) {
            int j = first(pool), B = b.row[j], next = 0;
            G left, right;
            // Each block consists of symbols indistinguishable by the
            // previously mapped columns. Splitting tests all prefix patterns.
            bool ok = true;
            for (int z = 0; z < blocks; z++) {
                int l = aa[z] & A, r = bb[z] & B;
                if (pop(l) != pop(r)) {
                    ok = false;
                    break;
                }
                if (l) {
                    left[next] = l;
                    right[next++] = r;
                }
                if (l != aa[z]) {
                    left[next] = l ^ aa[z];
                    right[next++] = r ^ bb[z];
                }
            }
            if (ok) {
                mapto[i] = j;
                if (rec<stop>(k + 1, available ^ (1 << j), next, left, right))
                    return true;
            }
        }
        return false;
    }
    template <bool stop> bool run() {
        G root = {};
        root[0] = full;
        return rec<stop>(0, full, 1, root, root);
    }
};
struct Catalogue {
    vector<Features> classes;
    unordered_map<u, vector<int>> buckets;
    int find(const G &g, G &perm, bool insert) {
        Features x(g);
        auto &bucket = buckets[x.fingerprint];
        for (int id : bucket) {
            Iso iso(x, classes[id]);
            if (iso.run<true>()) {
                perm = iso.mapto;
                return id;
            }
        }
        require(insert, "missing graph class");
        int fresh = classes.size();
        classes.push_back(x);
        bucket.push_back(fresh);
        return fresh;
    }
    vector<u> labelled;
    void size_check() {
        u total = 0;
        for (auto &x : classes) {
            Iso iso(x, x);
            iso.run<false>();
            u w = fac[n] * fac[n];
            require(iso.count && w % iso.count == 0, "bad automorphism group");
            total += w / iso.count;
            labelled.push_back(w / iso.count);
        }
        cerr << "number_classes " << classes.size() << " labelled " << total << " wall " << elapsed() << endl;
    }
};
template <class Callback> static void extend(const G &g, G &h, int k, int avail, Callback &fn) {
    if (k == n) {
        fn(h);
        return;
    }
    for (int bits = (~g[k]) & avail; bits; bits &= bits - 1) {
        int chosen = bits & -bits;
        h[k] = g[k] | chosen;
        extend(g, h, k + 1, avail ^ chosen, fn);
    }
}
template <class Callback> static void extend(const G &g, Callback fn) {
    G h = {};
    extend(g, h, 0, full, fn);
}
// Every 2-regular bipartite graph is a disjoint union of even cycles.
// Enumerate partitions directly to avoid isomorphism tests on derangements.
static void cycle_partitions(int off, int min_size, G g, Catalogue &dst) {
    if (off == n) {
        G id = {};
        dst.find(g, id, true);
        return;
    }
    for (int len = min_size; off + len <= n; len++) {
        for (int i = 0; i < len; i++)
            g[off + i] = (1 << (off + i)) | (1 << (off + (i + 1) % len));
        cycle_partitions(off + len, len, g, dst);
    }
}
static vector<Catalogue> generate(int degree) {
    vector<Catalogue> cat(degree + 1);
    G zero = {}, id = {};
    cat[0].find(zero, id, true);
    cat[0].labelled.push_back(1);
    for (int d = 0; d < degree; d++) {
        if (d == 0) {
            G identity = {};
            for (int i = 0; i < n; i++)
                identity[i] = 1 << i;
            cat[1].find(identity, id, true);
        } else if (d == 1)
            cycle_partitions(0, 2, zero, cat[2]);
        else
            for (auto &c : cat[d].classes)
                extend(c.row, [&](const G &h) { cat[d + 1].find(h, id, true); });
        cerr << "degree " << d + 1 << " ";
        cat[d + 1].size_check();
    }
    return cat;
}
struct Pairings {
    int p;
    u edge[MAX_N][MAX_N] = {};
    array<array<int, 2>, 36> edgeList;
    vector<u> masks;
    unordered_map<u, int> ids;
    vector<unique_ptr<uint16_t[]>> transforms;
    void generate(int bits, int k, u mask) {
        if (k == 0) {
            ids[mask] = masks.size();
            masks.push_back(mask);
            return;
        }
        if (pop(bits) < 2 * k)
            return;
        int i = first(bits);
        bits &= bits - 1;
        generate(bits, k, mask);
        for (int q = bits; q; q &= q - 1) {
            int j = first(q);
            generate(bits ^ (1 << j), k - 1, mask | edge[i][j]);
        }
    }
    Pairings(int c) : p(c), transforms(fac[n]) {
        int e = 0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < i; j++) {
                edgeList[e] = {i, j};
                edge[i][j] = edge[j][i] = u(1) << (e++);
            }
        generate(full, c, 0);
        require(masks.size() == fac[n] / (fac[n - 2 * p] * fac[p] * (u(1) << p)), "pairings");
    }
    int id_of(const G &perm) {
        int id = 0, bits = full;
        for (int i = 0; i < n; i++) {
            id = id * (n - i) + pop(bits & ((1 << perm[i]) - 1));
            bits ^= 1 << perm[i];
        }
        return id;
    }
    const uint16_t *transform(const G &perm) {
        auto &cached = transforms[id_of(perm)];
        if (cached)
            return cached.get();
        cached.reset(new uint16_t[masks.size()]);
        array<u, 36> ren;
        for (int i = 0; i < n * (n - 1) / 2; i++) {
            auto [x, y] = edgeList[i];
            ren[i] = edge[perm[x]][perm[y]];
        }
        for (size_t j = 0; j < masks.size(); j++) {
            u mask = 0;
            for (u bits = masks[j]; bits; bits &= bits - 1)
                mask |= ren[__builtin_ctzll(bits)];
            cached[j] = ids.at(mask);
        }
        return cached.get();
    }
};
struct Factors {
    const Pairings &p;
    const G &g;
    int r;
    vector<u> f;
    u plain = 0;
    G h = {}, tail = {};
    int left[MAX_N + 1][MAX_N] = {};
    vector<array<int, 2>> pairs[MAX_N];
    // Two rows use a bipartite 2-factor. Each cycle admits two alternating
    // orderings, so a factor gives 2^cycles labelled pairs of rows.
    static int cycles(const G &a) {
        int comps = 0, bits = full;
        while (bits) {
            int i = first(bits);
            bits &= bits - 1;
            int visited = a[i];
            comps++;
            for (;;) {
                int rem = bits;
                while (rem) {
                    int j = first(rem);
                    if (a[j] & visited) {
                        visited |= a[j];
                        bits ^= 1 << j;
                    }
                    rem &= rem - 1;
                }
                if (!bits)
                    break; // all consumed
                bool more = false;
                for (int q = bits; q; q &= q - 1)
                    if (a[first(q)] & visited) {
                        more = true;
                        break;
                    }
                if (!more)
                    break;
            }
        }
        return comps;
    }
    void add(bool two) {
        int w = 1 << (cycles(h) + (two ? cycles(tail) : 0));
        plain += w;
        u banned = 0;
        if (r > 0)
            for (int i = 0; i < n; i++)
                for (int j = 0; j < i; j++)
                    if ((h[i] & h[j]) || (r > 1 && (tail[i] & tail[j])))
                        banned |= p.edge[i][j];
        const u *ms = p.masks.data();
        for (size_t j = 0; j < f.size(); j++)
            f[j] += (banned & ms[j]) ? 0 : w;
    }
    // Enumerate all choices of the first 2-factor of a 4-regular graph.
    void dfs(int i, int once, int twice) {
        if (i == n) {
            require(twice == full, "non 2-regular");
            add(true);
            return;
        }
        int mandatory = 0;
        for (int j = 0; j < n; j++)
            if (left[i][j] == 2 - ((once >> j) & 1) - ((twice >> j) & 1) && (g[i] & (1 << j)))
                mandatory |= 1 << j;
        for (auto [x, y] : pairs[i]) {
            int b = x | y;
            if ((mandatory & ~b) || (twice & b))
                continue;
            h[i] = b;
            tail[i] = g[i] ^ b;
            dfs(i + 1, once | b, twice | (once & b));
        }
    }
    Factors(const Pairings &p0, const G &g0, int r0) : p(p0), g(g0), r(r0), f(p0.masks.size(), 0) {
        int d = pop(g[0]);
        if (d == 0) {
            plain = 1;
            fill(f.begin(), f.end(), 1);
            return;
        }
        if (d == 2) {
            h = g;
            add(false);
            return;
        }
        require(d == 4, "unsupported degree");
        for (int i = n - 1; i >= 0; i--) {
            for (int j = 0; j < n; j++)
                left[i][j] = left[i + 1][j] + ((g[i] >> j) & 1);
            for (int a = g[i]; a; a &= a - 1)
                for (int b = a & (a - 1); b; b &= b - 1)
                    pairs[i].push_back({a & -a, b & -b});
        }
        dfs(0, 0, 0);
    }
};
struct Counts {
    vector<uint32_t> v;
    u unpaired = 0;
};
static vector<Counts> halves(const Catalogue &cat, const Pairings &p, int r) {
    vector<Counts> ans;
    for (const Features &g : cat.classes) {
        Factors z(p, g.row, r);
        require(z.plain < (1u << 26), "factor bound"); // ensures sum over at most 1260 products fits uint64
        ans.push_back({vector<uint32_t>(z.f.begin(), z.f.end()), z.plain});
    }
    return ans;
}
static void run(int r, int c) {
    // Split n into two even row groups of sizes at most four, with an
    // extra singleton when n is odd. Group A gets as many row pairs as fit.
    int a = (n / 4) * 2, b = n / 2 * 2 - a, ra = min(r, a / 2), rb = r - ra;
    require(a <= 4 && b <= 4 && rb <= b / 2, "split");
    Pairings p(c);
    require(p.masks.size() <= 1260, "pairings bound");
    auto cat = generate(b);
    auto lhs = halves(cat[a], p, ra);
    auto rhs = (a == b && ra == rb) ? lhs : halves(cat[b], p, rb);
    cerr << "factors " << lhs.size() << " " << rhs.size() << " pairings " << p.masks.size() << " wall "
         << elapsed() << endl;
    wide result = 0, unpaired = 0;
    u joins = 0;
    for (size_t i = 0; i < lhs.size(); i++) {
        const auto &A = lhs[i];
        const G &g = cat[a].classes[i].row;
        auto consume = [&](const G &border) {
            G perm;
            int j = cat[b].find(inverse(border), perm, false);
            const auto &B = rhs[j];
            const uint16_t *map = p.transform(perm);
            u sum = 0;
            for (size_t k = 0; k < p.masks.size(); k++)
                sum += u(A.v[k]) * B.v[map[k]];
            u weight = cat[a].labelled[i];
            result += wide(sum) * weight;
            unpaired += wide(A.unpaired) * B.unpaired * weight;
            joins++;
        };
        if (n % 2)
            extend(g, consume);
        else
            consume(g);
        if ((i + 1) % 500 == 0)
            cerr << "joined " << i + 1 << " wall " << elapsed() << endl;
    }
    require(result % p.masks.size() == 0, "nonintegral orbit sum");
    cout << "count " << out(result / p.masks.size()) << "\nunpaired_count " << out(unpaired) << "\njoins "
         << joins << "\npairings " << p.masks.size() << "\n";
}
#ifndef LATIN_CORE_LIBRARY
int main(int argc, char **argv) {
    try {
        if (argc != 4)
            throw runtime_error("usage: latin_core n rowpairs colpairs");
        n = stoi(argv[1]);
        int r = stoi(argv[2]), c = stoi(argv[3]);
        require(n >= 1 && n <= MAX_N && r >= 0 && r <= n / 2 && c >= 0 && c <= n / 2, "parameters");
        full = (1 << n) - 1;
        fac[0] = 1;
        for (int i = 1; i <= n; i++)
            fac[i] = i * fac[i - 1];
        run(r, c);
        struct rusage ru;
        getrusage(RUSAGE_SELF, &ru);
        cout << "wall " << elapsed() << "\ncpu " << double(clock()) / CLOCKS_PER_SEC << "\nmaxrss_kib "
             << ru.ru_maxrss << "\n";
    } catch (const exception &x) {
        cerr << "error " << x.what() << endl;
        return 2;
    }
}
#endif
