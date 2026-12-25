// SPDX-License-Identifier: MIT
// General simultaneous orbit of arbitrary column conflict graphs.
// The 2-factor recursion adapts the local posets/latin_core.cpp prototype.
#pragma once
// Adapted from the Ganak PR 158 partition counter (MIT).
#include "catalogue.hpp"
#include <memory>
namespace GanakInt::labels::orbits {
using Profile = std::array<Word, max_order / 2>;
struct ProfileHash {
    size_t operator()(const Profile &p) const {
        Word v = 0;
        for (Word x : p)
            if (x) v = mix(v ^ x);
        return v;
    }
};
struct Orbit {
    const Engine &e;
    int kinds;
    std::vector<Profile> patterns;
    std::unordered_map<Profile, int, ProfileHash> ids;
    std::vector<std::unique_ptr<uint16_t[]>> transforms;
    V cached;
    std::array<std::vector<uint16_t>, max_order *(max_order - 1) / 2> swaps;
    int prefix = 0, hot = 0;
    using Rename = std::array<Word, max_order *(max_order - 1) / 2>;
    Rename renaming(const G &perm) const {
        Rename r = {};
        for (int i = 1; i < e.n; ++i)
            for (int j = 0; j < i; ++j) r[i * (i - 1) / 2 + j] = edge(perm[i], perm[j]);
        return r;
    }
    Profile rename(const Profile &p, const Rename &ren) const {
        Profile z = {};
        for (int j = 0; j < kinds; ++j)
            for (Word b = p[j]; b; b &= b - 1) z[j] |= ren[std::countr_zero(b)];
        return z;
    }
    Orbit(const Engine &engine, const Layout &l) : e(engine), kinds(int(l.patterns.size())) {
        Profile base = {};
        require(l.patterns.size() <= base.size());
        std::copy(l.patterns.begin(), l.patterns.end(), base.begin());
        G id = {};
        std::iota(id.begin(), id.end(), 0);
        patterns.push_back(base);
        ids.emplace(base, 0);
        // Adjacent swaps generate the full column permutation group.
        for (size_t j = 0; j < patterns.size(); ++j) {
            e.budget.tick(e.n);
            for (int k = 1; k < e.n; ++k) {
                G g = id;
                std::swap(g[k], g[k - 1]);
                auto target = rename(patterns[j], renaming(g));
                if (!ids.emplace(target, int(patterns.size())).second) continue;
                require(patterns.size() < 1536);
                patterns.push_back(target);
            }
        }
        // Precompute the action of transpositions. Each new permutation
        // table then needs just a lookup through a shorter permutation and
        // one transposition, not a fresh graph isomorphism search per entry.
        for (int i = 1; i < e.n; ++i)
            for (int j = 0; j < i; ++j) {
                G g = id;
                std::swap(g[i], g[j]);
                auto r = renaming(g);
                auto &table = swaps[i * (i - 1) / 2 + j];
                for (const auto &p : patterns) table.push_back(uint16_t(ids.at(rename(p, r))));
            }
        prefix = int(e.factorial[e.n - 1]);
        hot = std::min<int>(32768, int(e.factorial[e.n]));
        // At most (8! + 32768) tables of 1536 two-byte image indices.
        require(size_t(prefix + hot) * patterns.size() * sizeof(uint16_t) <= 224 * 1024 * 1024);
        transforms.resize(prefix + hot);
        cached.assign(prefix + hot, -1);
    }
    const uint16_t *transform(const G &perm) {
        int i = e.n - 1;
        while (i >= 0 && perm[i] == i) --i;
        bool short_map = i != e.n - 1;
        int id = e.permutation_id(perm, e.n - int(short_map));
        int slot = short_map ? id : prefix + id % hot;
        auto &table = transforms[slot];
        if (cached[slot] != id) {
            e.budget.tick(patterns.size());
            if (!table) table = std::make_unique<uint16_t[]>(patterns.size());
            if (i < 0) {
                for (size_t k = 0; k < patterns.size(); ++k) table[k] = uint16_t(k);
            } else {
                // perm = swap(i,perm[i]) composed with a permutation fixing i.
                int j = perm[i];
                G shorter = perm;
                for (int k = 0; k < i; ++k)
                    if (perm[k] == i) shorter[k] = j;
                shorter[i] = i;
                const auto *previous = transform(shorter);
                const auto &action = swaps[i * (i - 1) / 2 + j];
                for (size_t k = 0; k < patterns.size(); ++k) table[k] = action[previous[k]];
            }
            cached[slot] = id;
        }
        return table.get();
    }
};

inline Word collisions(const Engine &e, const G &g) {
    Word mask = 0;
    for (int i = 0; i < e.n; ++i)
        for (int j = 0; j < i; ++j)
            if (g[i] & g[j]) mask |= edge(i, j);
    return mask;
}
inline Word cycles(const Engine &e, const G &g) {
    int bits = e.full;
    Word result = 1;
    while (bits) {
        int seen = g[first(bits)];
        bits &= bits - 1;
        result *= 2;
        int before;
        do {
            before = bits;
            for (int p = bits; p; p &= p - 1)
                if (seen & g[first(p)]) {
                    seen |= g[first(p)];
                    bits ^= p & -p;
                }
        } while (bits != before);
    }
    return result;
}

// Enumerate all k-regular subgraphs and the residual regular graph. A
// perfect matching handles k=1 or d-1. Otherwise d<=4 forces k=d-k=2.
template <class Callback> void cut(const Engine &e, const G &g, int k, Callback visit) {
    int d = pop(g[0]);
    if (k == 1 || d - k == 1) {
        e.extend(e.inverse(g), [&](const G &b) {
            G rest = e.inverse(b), singleton = {};
            for (int i = 0; i < e.n; ++i) singleton[i] = g[i] ^ rest[i];
            if (k == 1)
                visit(singleton, rest);
            else
                visit(rest, singleton);
        });
        return;
    }
    require(k == 2 && d == 4);
    // For each suffix, mark symbols still present exactly once or twice.
    G once = {}, twice = {}, h = {}, tail = {};
    int one = 0, two = 0, more = 0;
    for (int i = e.n - 1; i >= 0; --i) {
        more |= two & g[i];
        two |= one & g[i];
        one |= g[i];
        once[i] = one & ~two;
        twice[i] = two & ~more;
    }
    auto dfs = [&](auto &&self, int i, int used, int filled) -> void {
        if (i == e.n) {
            visit(h, tail);
            return;
        }
        if (once[i] & ~used) return;
        const int mandatory = g[i] & ((once[i] & ~filled) | (twice[i] & ~used));
        for (int a = g[i] & ~filled; a; a &= a - 1)
            for (int b = a & (a - 1); b; b &= b - 1) {
                int subset = (a & -a) | (b & -b);
                if (mandatory & ~subset) continue;
                h[i] = subset;
                tail[i] = g[i] ^ subset;
                self(self, i + 1, used | subset, filled | (used & subset));
            }
    };
    dfs(dfs, 0, 0, 0);
}

// Number of ordered perfect-matching decompositions when the group has
// no internal restrictions beyond its aggregate conflict graph.
inline Word plain(const Engine &e, const G &g) {
    int d = pop(g[0]);
    if (d < 2) return 1;
    if (d == 2) return cycles(e, g);
    Word sum = 0;
    cut(e, g, 2, [&](const G &a, const G &b) { sum += cycles(e, a) * (d == 3 ? 1 : cycles(e, b)); });
    return sum;
}
// Intersect the permitted alignment sets for all edges occupied by a
// common symbol. Dense profiles often leave only a few feasible entries.
struct Permitted {
    using Bits = std::array<Word, 24>;
    using Index = std::array<Bits, max_order *(max_order - 1) / 2>;
    std::vector<Index> clear;
    Bits all{};
    unsigned words;
    explicit Permitted(const Orbit &orbit) : clear(orbit.kinds), words((orbit.patterns.size() + 63) / 64) {
        require(words <= all.size());
        for (size_t i = 0; i < orbit.patterns.size(); ++i) {
            Word bit = Word(1) << (i % 64);
            all[i / 64] |= bit;
            for (int k = 0; k < orbit.kinds; ++k) {
                for (size_t j = 0; j < clear[k].size(); ++j)
                    if (!(orbit.patterns[i][k] >> j & 1)) clear[k][j][i / 64] |= bit;
            }
        }
    }
    void filter(Bits &ok, int kind, Word mask) const {
        for (; mask; mask &= mask - 1) {
            const Bits &allowed = clear[kind][std::countr_zero(mask)];
            for (unsigned j = 0; j < words; ++j) ok[j] &= allowed[j];
        }
    }
    void add(std::vector<uint32_t> &row, uint32_t w, int x, Word u, int y, Word v) const {
        Bits ok = all;
        if (x == y)
            filter(ok, x, u | v);
        else {
            filter(ok, x, u);
            if (y >= 0) filter(ok, y, v);
        }
        for (unsigned j = 0; j < words; ++j)
            for (Word t = ok[j]; t; t &= t - 1) row[j * 64 + std::countr_zero(t)] += w;
    }
};
using Weights = std::vector<std::vector<uint32_t>>;
inline Weights weights(const Engine &e, const Catalogue &cat, const Bundle &groups, const Orbit &orbit) {
    // The two factor tables each hold at most 48 MiB of payload.
    require(cat.classes.size() * orbit.patterns.size() * sizeof(uint32_t) <= 48 * 1024 * 1024);
    Weights data;
    Permitted allowed(orbit);
    for (const Record &rec : cat.classes) {
        e.budget.tick(64);
        auto &row = data.emplace_back(orbit.patterns.size(), 0);
        const auto &g = rec.row;
        if (groups.size() <= 1) {
            Word w = plain(e, g);
            require(w < (Word(1) << 26));
            int kind = groups.empty() ? -1 : groups[0].kind;
            Word bad = collisions(e, g);
            for (size_t i = 0; i < row.size(); ++i)
                if (kind < 0 || !(bad & orbit.patterns[i][kind])) row[i] = uint32_t(w);
        } else {
            int x = groups[0].kind, y = groups[1].kind;
            require(x >= 0);
            Word total = 0;
            cut(e, g, groups[0].size, [&](const G &a, const G &b) {
                e.budget.tick(4);
                // The two complementary pieces have no fixed point under
                // exchange. Equal groups therefore need only one ordering.
                if (groups[0] == groups[1] && a[0] > b[0]) return;
                Word w = plain(e, a) * plain(e, b) * (groups[0] == groups[1] ? 2 : 1);
                require((total += w) < (Word(1) << 26));
                Word u = collisions(e, a), v = y < 0 ? 0 : collisions(e, b);
                allowed.add(row, uint32_t(w), x, u, y, v);
            });
        }
    }
    return data;
}
} // namespace GanakInt::labels::orbits
