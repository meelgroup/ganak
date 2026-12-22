// SPDX-License-Identifier: MIT
// Graph catalogue adapted from the local posets/latin_core.cpp experiment.
// The catalogue is local to one invocation, with no external tables.
#pragma once
// Adapted from the Ganak PR 158 partition counter (MIT).
#include "layout.hpp"
namespace GanakInt::labels::orbits {
struct Engine {
    int n, full;
    Guard &budget;
    std::array<Word, max_order + 1> factorial{};
    Engine(int order, Guard &clock) : n(order), full((1 << order) - 1), budget(clock) {
        require(n >= 1 && n <= max_order);
        factorial[0] = 1;
        for (int i = 1; i <= n; ++i) factorial[i] = factorial[i - 1] * i;
    }
    G inverse(const G &g) const {
        G h = {};
        for (int i = 0; i < n; ++i) h[i] = g[i] ^ full;
        return h;
    }
    // Add every matching in the complement once.
    template <class Function> void extend(const G &g, Function visit) const {
        G h = {};
        auto next = [&](auto &&self, int k, int available) -> void {
            if (k == n) {
                visit(h);
                return;
            }
            for (int bits = (~g[k]) & available; bits; bits &= bits - 1) {
                int x = bits & -bits;
                h[k] = g[k] | x;
                self(self, k + 1, available ^ x);
            }
        };
        next(next, 0, full);
    }
    int permutation_id(const G &perm, int length) const {
        int id = 0, bits = full;
        for (int i = 0; i < length; ++i) {
            id = id * (length - i) + pop(bits & ((1 << perm[i]) - 1));
            bits ^= 1 << perm[i];
        }
        return id;
    }
};
inline Word mix(Word x) {
    x ^= x >> 29;
    x *= 0xa24baed4963ee407ull;
    x ^= x >> 32;
    return x;
}
struct Record {
    G row;
    G colors{};
    Word fingerprint = 0;
    Record(const G &g, int n) : row(g) {
        std::array<int, max_order *(max_order - 1) / 2> intersections;
        int pos = 0;
        for (int i = 0; i < n; ++i) {
            colors[i] += 1 << (4 * pop(g[i]));
            for (int j = 0; j < i; ++j) {
                int x = 1 << (4 * pop(g[i] & g[j]));
                intersections[pos++] = x;
                colors[i] += x;
                colors[j] += x;
            }
        }
        std::array<Word, max_order> marks{}, refined{};
        for (int i = 0; i < n; ++i) marks[i] = mix(colors[i]);
        pos = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < i; ++j) {
                int x = intersections[pos++];
                refined[i] += marks[j] * x;
                refined[j] += marks[i] * x;
            }
        }
        for (int i = 0; i < n; ++i) fingerprint += mix(refined[i] + Word(colors[i]));
    }
};

// A fingerprint only narrows the search. Check every possible bijection
// of columns consistent with all refined classes of symbol neighborhoods.
struct Isomorphism {
    const Engine &e;
    const Record &a;
    const Record &b;
    G order{}, candidates{}, mapto{};
    Word count = 0;
    std::vector<std::pair<G, G>> *actions = nullptr;
    Isomorphism(const Engine &engine, const Record &x, const Record &y) : e(engine), a(x), b(y) {
        for (int i = 0; i < e.n; ++i) {
            order[i] = i;
            for (int j = 0; j < e.n; ++j)
                if (a.colors[i] == b.colors[j]) candidates[i] |= 1 << j;
            for (int k = i; k && pop(candidates[order[k]]) < pop(candidates[order[k - 1]]); --k)
                std::swap(order[k], order[k - 1]);
        }
    }
    template <bool stop> bool rec(int k, int available, int blocks, const G &aa, const G &bb) {
        e.budget.tick();
        if (k == e.n) {
            if constexpr (!stop) {
                Word ways = 1;
                for (int z = 0; z < blocks; ++z) ways *= e.factorial[pop(aa[z])];
                count += ways;
                if (actions && actions->size() < 64) {
                    G symbols = {};
                    bool changed = false;
                    for (int z = 0; z < blocks; ++z) {
                        int r = bb[z];
                        for (int l = aa[z]; l; l &= l - 1) {
                            int i = first(l);
                            symbols[i] = first(r);
                            r &= r - 1;
                            changed |= (symbols[i] != i || mapto[i] != i);
                        }
                    }
                    if (changed) actions->emplace_back(mapto, symbols);
                }
            }
            return stop;
        }
        int i = order[k], A = a.row[i];
        for (int pool = candidates[i] & available; pool; pool &= pool - 1) {
            int j = first(pool), B = b.row[j], next = 0;
            G left, right;
            bool ok = true;
            for (int z = 0; z < blocks; ++z) {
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
                if (rec<stop>(k + 1, available ^ (1 << j), next, left, right)) return true;
            }
        }
        return false;
    }
    template <bool stop> bool run() {
        G root = {};
        root[0] = e.full;
        return rec<stop>(0, e.full, 1, root, root);
    }
};
struct Catalogue {
    const Engine &e;
    std::vector<Record> classes;
    std::unordered_map<Word, V> buckets;
    std::vector<Word> labelled;
    explicit Catalogue(const Engine &engine) : e(engine) {}
    int lookup(const G &g, G &perm, bool insert = false) {
        e.budget.tick(8);
        Record key(g, e.n);
        auto &bucket = buckets[key.fingerprint];
        for (int id : bucket) {
            Isomorphism iso(e, key, classes[id]);
            if (iso.run<true>()) {
                perm = iso.mapto;
                return id;
            }
        }
        require(insert && classes.size() < 8192);
        int id = int(classes.size());
        classes.push_back(key);
        bucket.push_back(id);
        return id;
    }
    void masses(int d) {
        if (d == 0) {
            labelled.push_back(1);
            return;
        }
        if (d == 1) {
            labelled.push_back(e.factorial[e.n]);
            return;
        }
        for (auto &x : classes) {
            e.budget.tick(8);
            Isomorphism iso(e, x, x);
            iso.run<false>();
            Word ways = e.factorial[e.n] * e.factorial[e.n];
            require(iso.count && ways % iso.count == 0);
            labelled.push_back(ways / iso.count);
        }
    }
};
using Tables = std::vector<Catalogue>;
inline Tables catalogue(const Engine &e, int max_degree) {
    require(max_degree <= 4 && max_degree <= e.n);
    Tables cat;
    for (int d = 0; d <= max_degree; ++d) cat.emplace_back(e);
    G g = {}, perm = {};
    cat[0].lookup(g, perm, true);
    cat[0].masses(0);
    for (int d = 1; d <= max_degree; ++d) {
        if (d == 1) {
            for (int i = 0; i < e.n; ++i) g[i] = 1 << i;
            cat[d].lookup(g, perm, true);
        } else if (d == 2) {
            // A regular bipartite graph of degree two is exactly a union of
            // even cycles. Generate every unordered partition of the side.
            auto visit = [&](auto &&self, int start, int minimum) -> void {
                if (start == e.n) {
                    cat[d].lookup(g, perm, true);
                    return;
                }
                for (int k = minimum; start + k <= e.n; ++k) {
                    for (int i = 0; i < k; ++i)
                        g[start + i] = (1 << (start + i)) | (1 << (start + (i + 1) % k));
                    self(self, start + k, k);
                }
            };
            visit(visit, 0, 2);
        } else {
            // Every nonempty regular bipartite graph has a perfect matching.
            for (auto &rec : cat[d - 1].classes)
                e.extend(rec.row, [&](const G &h) { cat[d].lookup(h, perm, true); });
        }
        cat[d].masses(d);
    }
    return cat;
}
} // namespace GanakInt::labels::orbits
