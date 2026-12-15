// Complementary regular factors on a bipartite graph, with a vector of
// stack partitions. Handles rectangular and nonuniform blocks. This path
// supports up to three row bands of size <=4 and arbitrary column stacks.
#define LATIN_CORE_LIBRARY
#include "latin_core.cpp"
#include <numeric>
#include <functional>
using Parts = vector<int>;
static vector<Parts> allstack;
static void generate_parts(const Parts &shape, int left, Parts &chosen) {
    size_t i = chosen.size();
    if (i == shape.size()) {
        require(!left, "partition sum");
        allstack.push_back(chosen);
        return;
    }
    for (int q = left; q; q = (q - 1) & left)
        if (pop(q) == shape[i] && (!i || shape[i] != shape[i - 1] || q > chosen.back())) {
            chosen.push_back(q);
            generate_parts(shape, left ^ q, chosen);
            chosen.pop_back();
        }
}
static bool valid(const G &g, const Parts &p) {
    for (int h : p) {
        int seen = 0;
        for (int x = h; x; x &= x - 1) {
            int v = g[first(x)];
            if (v & seen)
                return false;
            seen |= v;
        }
    }
    return true;
}
static u factors(const G &g) {
    int d = pop(g[0]);
    if (d == 0 || d == 1)
        return 1;
    if (d == 2)
        return 1ull << Factors::cycles(g);
    if (d == 3) {
        u sum = 0;
        extend(inverse(g), [&](const G &b) { sum += 1ull << Factors::cycles(inverse(b)); });
        return sum;
    }
    if (d == 4) {
        Pairings p(0);
        Factors f(p, g, 0);
        return f.plain;
    }
    throw runtime_error("degree");
}
struct Options {
    int stack;
    vector<G> choices;
    void enumerate(int unused, const G &comp, int b, int usedB, int usedC, G &state) {
        if (!unused) {
            choices.push_back(state);
            return;
        }
        int v = first(unused), avail = comp[v] & ~usedB;
        for (int pair = avail; pair; pair = (pair - 1) & avail) {
            if (pop(pair) != b)
                continue;
            int complement = comp[v] ^ pair;
            if (complement & usedC)
                continue;
            state[v] = pair;
            enumerate(unused ^ (1 << v), comp, b, usedB | pair, usedC | complement, state);
        }
        state[v] = 0;
    }
    Options(int s, const G &comp, int b) : stack(s) {
        G state = {};
        enumerate(stack, comp, b, 0, 0, state);
    }
};
// When every stack in a band is saturated, each symbol has exactly one
// cell in each stack. Encode the multiset of stack-local column tuples.
// Equal keys are equal incidence matrices up to symbol and column names.
// This is a lossless histogram, never a probabilistic hash comparison.
struct Saturated {
    int digit = 0, degree = 0;
    u lut[MAX_N][1 << MAX_N] = {};
    unordered_map<u, u> values;
    void prepare(int d, const Parts &p) {
        degree = d;
        digit = 0;
        if (!d || p.size() != size_t(d))
            return;
        int range = 1;
        for (int group : p) {
            if (pop(group) * d != n)
                return;
            range *= pop(group);
        }
        int width = 1;
        while ((1 << width) <= d)
            width++;
        if (range * width > 64 || n * 7 > 64)
            return;
        digit = width;
        int stride = 1;
        for (int group : p) {
            int offset = 0;
            for (int q = group; q; q &= q - 1, offset++) {
                int col = first(q);
                for (int mask = 1; mask <= full; mask++) {
                    int bit = first(mask);
                    lut[col][mask] = lut[col][mask & (mask - 1)] + (u(stride * offset) << (7 * bit));
                }
            }
            stride *= pop(group);
        }
    }
    u factor(const G &g, Catalogue &cat, const vector<u> &table) {
        G perm;
        if (!digit)
            return table[cat.find(g, perm, false)];
        u packed = 0, key = 0;
        for (int i = 0; i < n; i++)
            packed += lut[i][g[i]];
        for (int j = 0; j < n; j++, packed >>= 7)
            key += u(1) << ((packed & 127) * digit);
        auto it = values.find(key);
        if (it != values.end())
            return it->second;
        return values[key] = table[cat.find(g, perm, false)];
    }
};
struct Join {
    Saturated first_cache, second_cache;
    int b, c;
    vector<Catalogue> &cat;
    const vector<vector<u>> &F;
    u visits = 0;
    u accepted = 0;
    G comp, second = {}, third = {};
    vector<Options> blocks;
    // Band partition determines the graph of the third band after the
    // first two are known. Check its column/symbol degrees implicitly.
    wide explore(size_t k) {
        if (k == blocks.size()) {
            visits++;
            // Sum b ones per symbol; equivalently all sums must reach b.
            int once = 0, twice = 0, thrice = 0, four = 0;
            for (int j = 0; j < n; j++) {
                int x = second[j];
                four |= thrice & x;
                thrice |= twice & x;
                twice |= once & x;
                once |= x;
                third[j] = comp[j] ^ x;
            }
            if ((b == 1 ? once : b == 2 ? twice : b == 3 ? thrice : four) != full)
                return 0;
            accepted++;
            u lhs = first_cache.factor(second, cat[b], F[b]);
            u rhs = c ? second_cache.factor(third, cat[c], F[c]) : 1;
            return wide(lhs) * rhs;
        }
        wide sum = 0;
        for (const G &x : blocks[k].choices) {
            for (int mask = blocks[k].stack; mask; mask &= mask - 1)
                second[first(mask)] = x[first(mask)];
            sum += explore(k + 1);
        }
        return sum;
    }
    wide call(const G &first_band, const Parts &p) {
        comp = inverse(first_band);
        blocks.clear();
        first_cache.prepare(b, p);
        second_cache.prepare(c, p);
        for (int h : p)
            blocks.emplace_back(h, comp, b);
        return explore(0);
    }
    Join(int B, int C, vector<Catalogue> &tables, const vector<vector<u>> &weights)
        : b(B), c(C), cat(tables), F(weights) {}
};
static Parts parse_parts(string text) {
    Parts v;
    for (char t : text) {
        require(t >= '1' && t <= '9', "band sizes 1..9");
        v.push_back(t - '0');
    }
    sort(v.rbegin(), v.rend());
    return v;
}
#ifndef BANDS_LIBRARY
int main(int argc, char **argv) {
    try {
        require(argc == 3, "usage: bands row-band-sizes column-stack-sizes");
        Parts row = parse_parts(argv[1]), col = parse_parts(argv[2]);
        n = accumulate(row.begin(), row.end(), 0);
        require(n >= 1 && n <= 9 && n == accumulate(col.begin(), col.end(), 0), "shape");
        require(row.size() >= 2 && row.size() <= 3 && row.front() <= 4 && row.front() * col.front() <= n,
                "bands");
        full = (1 << n) - 1;
        fac[0] = 1;
        for (int i = 1; i <= n; i++)
            fac[i] = i * fac[i - 1];
        int a = row[0], b = row[1], c = row.size() == 3 ? row[2] : 0;
        Parts temp;
        generate_parts(col, full, temp);
        auto cat = generate(a);
        vector<vector<u>> F(a + 1);
        for (int k = 1; k <= a; k++)
            for (const auto &g : cat[k].classes)
                F[k].push_back(factors(g.row));
        vector<pair<int, int>> choices;
        for (size_t i = 0; i < cat[a].classes.size(); i++)
            for (size_t j = 0; j < allstack.size(); j++)
                if (valid(cat[a].classes[i].row, allstack[j]))
                    choices.emplace_back(i, j);
        cerr << "compatible_first_pairs " << choices.size() << " stacks " << allstack.size() << " wall "
             << elapsed() << endl;
        Join join(b, c, cat, F);
        wide result = 0;
        int progress = 0;
        for (auto [i, j] : choices) {
            wide x = join.call(cat[a].classes[i].row, allstack[j]);
            result += x * F[a][i] * cat[a].labelled[i];
            if (!(++progress % 100))
                cerr << "processed " << progress << " candidates " << join.visits << " wall " << elapsed()
                     << endl;
        }
        cerr << "lossless_memo_keys " << join.first_cache.values.size() << " "
             << join.second_cache.values.size() << endl;
        require(result % allstack.size() == 0, "nonintegral orbit sum");
        struct rusage ru;
        getrusage(RUSAGE_SELF, &ru);
        cout << "count " << out(result / allstack.size()) << "\nstack_partitions " << allstack.size()
             << "\ncompatible_first_pairs " << choices.size() << "\ncandidates " << join.visits
             << "\naccepted " << join.accepted << "\nwall " << elapsed() << "\ncpu "
             << double(clock()) / CLOCKS_PER_SEC << "\nmaxrss_kib " << ru.ru_maxrss << "\n";
    } catch (const exception &x) {
        cerr << "error " << x.what() << endl;
        return 2;
    }
}
#endif
