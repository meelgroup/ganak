// SPDX-License-Identifier: MIT
#pragma once
#include "solve.hpp"
#include "../bit_sets.hpp"
#include <array>
#include <bitset>
#include <set>
#include <map>
#include <numeric>
// Full-length undirected variant of injective sequences. Two endpoints
// must have degree one and every other vertex must have degree two.
// The decoder proves the local truth tables and all comparison constraints.
//
// A selected edge makes its endpoints compare identically with every third
// vertex. A cycle minus a vertex stays connected, so that vertex would
// have to beat all others on the cycle, or lose to all. There can be only
// one vertex of each kind. Thus cycles are impossible. The remaining path
// admits just two orientations, possibly reduced by comparison pins.
namespace Structural::sequence::spanning {
using Pair = std::pair<int, int>;
struct Paths {
    Deadline end;
    int n = 0;
    uint64_t nodes = 0, hits = 0;
    Mask adj[64]{}, must[64]{};
    int a = -1, b = -1;
    unsigned free = 0, ways = 0;
    struct Entry {
        Mask live = 0, total = 0;
        unsigned pair = 0;
    };
    std::vector<Entry> memo;
    explicit Paths(Deadline dl) : end(dl) {}
    void check() const { require(std::chrono::steady_clock::now() < end); }
    static int pop(Mask& left) {
        int i = std::countr_zero(left);
        left &= left - 1;
        return i;
    }
    Mask count(Mask live, int s, int t) {
        if ((++nodes & 16383) == 0) check();
        Mask inner = live ^ (bit(s) | bit(t));
        if (!inner) return bool(adj[s] & bit(t));
        unsigned pair = unsigned(std::min(s, t) * 64 + std::max(s, t));
        uint64_t h = (live ^ (uint64_t(pair) * 0x9e3779b97f4a7c15ULL)) * 0xd6e8feb86659fd93ULL;
        Entry& e = memo[(h ^ (h >> 33)) & (memo.size() - 1)];
        if (e.live == live && e.pair == pair) {
            ++hits;
            return e.total;
        }
        Mask left = adj[s] & inner, right = adj[t] & inner;
        if (!left || !right) return 0;
        if (Mask m = must[s] & live) {
            if (!std::has_single_bit(m)) return 0;
            left &= m;
        }
        if (Mask m = must[t] & live) {
            if (!std::has_single_bit(m)) return 0;
            right &= m;
        }
        if (!left || !right) return 0;
        Mask once = 0, twice = 0;
        for (Mask x = inner; x;) {
            int v = pop(x);
            Mask near = adj[v] & live;
            Mask rest = near & (near - 1);
            if (!rest) return 0;
            if (!(rest & (rest - 1))) {
                if (near & twice) return 0;
                twice |= near & once;
                once |= near;
                if (near & bit(s)) left &= bit(v);
                if (near & bit(t)) right &= bit(v);
                if (!left || !right) return 0;
            }
        }
        if (twice & (bit(s) | bit(t))) return 0;
        if (!(once & bit(s))) left &= ~twice;
        if (!(once & bit(t))) right &= ~twice;
        if (!left || !right) return 0;
        if (left == right && std::has_single_bit(left) && inner != left) return 0;
        if (std::popcount(left) > std::popcount(right)) {
            std::swap(s, t);
            std::swap(left, right);
        }
        if ((left & (left - 1)) && std::popcount(inner) > 8) {
            Mask seen = inner & -inner, q = seen;
            while (q) {
                int v = pop(q);
                Mask add = adj[v] & inner & ~seen;
                seen |= add;
                q |= add;
            }
            if (seen != inner) return 0;
        }
        Mask total = 0;
        while (left) {
            int v = pop(left);
            Mask term = count(live ^ bit(s), v, t);
            require(~Mask(0) - total >= term);
            total += term;
        }
        if (std::popcount(inner) > 5) e = {live, total, pair};
        return total;
    }
    mpz_class run() {
        check();
        if (!ways) return 0;
        for (int v = 0; v < n; ++v)
            if (std::popcount(must[v]) > (v == a || v == b ? 1 : 2)) return 0;
        bool changed = true;
        while (changed) {
            changed = false;
            for (int v = 0; v < n; ++v) {
                int need = v == a || v == b ? 1 : 2;
                if (std::popcount(adj[v]) < need || std::popcount(must[v]) > need) return 0;
                if (std::popcount(adj[v]) == need && adj[v] != must[v]) {
                    changed = true;
                    for (Mask x = adj[v]; x;) must[pop(x)] |= bit(v);
                    must[v] = adj[v];
                }
                if (std::popcount(must[v]) == need && adj[v] != must[v]) {
                    changed = true;
                    for (Mask x = adj[v] & ~must[v]; x;) adj[pop(x)] &= ~bit(v);
                    adj[v] = must[v];
                }
            }
        }
        const size_t capacity = size_t(1) << (n < 24 ? 10 : n < 40 ? 18 : 22);
        memo.reserve(capacity);
        while (memo.size() < capacity) {
            check();
            memo.resize(std::min(capacity, memo.size() + 16384));
        }
        Mask z = count(~Mask(0) >> (64 - n), a, b);
        auto result = bits::as_integer(z);
        result *= ways;
        result <<= free;
        check();
        return result;
    }
};
using Foot = std::bitset<256>;
struct Decoder {
    unsigned nv;
    Paths& p;
    Clauses cs;
    std::vector<int> kind, edge, pins;

    std::vector<Foot> footprint, stars;
    std::vector<Pair> ends;
    int label[64][64]{};
    Decoder(unsigned n, const Clauses& clauses, Paths& paths)
        : nv(n), p(paths), cs(clauses), kind(n + 1), pins(n + 1), footprint(n + 1) {}
    void infer() {
        p.check();
        std::set<Row> triples;
        for (auto& row : cs) {
            require(row.size() >= 1 && row.size() <= 12);
            for (int x : row) require(x && x <= int(nv) && x >= -int(nv));
            std::sort(row.begin(), row.end());
            if (row.size() == 3) triples.insert(row);
        }
        std::sort(cs.begin(), cs.end());
        cs.erase(std::unique(cs.begin(), cs.end()), cs.end());
        std::set<Row> used;
        std::map<int, std::vector<Pair>> links;
        size_t steps = 0;
        for (auto& c : triples)
            for (int j = 0; j < 3; ++j) {
                if (!(++steps & 4095)) p.check();
                int x = c[j], u = c[(j + 1) % 3], v = c[(j + 2) % 3];
                Row r = {x, -u, -v};
                std::sort(r.begin(), r.end());
                if (c < r && triples.contains(r)) {
                    require(used.insert(c).second && used.insert(r).second);
                    links[-x].emplace_back(u, v);
                }
            }
        require(links.size() >= 7 && links.size() <= 256);
        p.n = int(links.begin()->second.size()) + 2;
        require(p.n >= 7 && p.n <= 64);
        int m = int(links.size());
        for (auto& [x, pairs] : links) {
            require(!kind[std::abs(x)] && int(pairs.size()) == p.n - 2);
            int i = int(edge.size());
            edge.push_back(x);
            kind[std::abs(x)] = i + 1;
            for (auto [u, v] : pairs) {
                require(!footprint[std::abs(u)][i] && !footprint[std::abs(v)][i]);
                footprint[std::abs(u)].set(i);
                footprint[std::abs(v)].set(i);
            }
        }
        std::map<Foot, int, bool (*)(const Foot&, const Foot&)> by_edges(
            [](const Foot& a, const Foot& b) {
                for (int i = 255; i >= 0; --i)
                    if (a[i] != b[i]) return !a[i];
                return false;
            });
        std::vector<Foot> adjacent(m);
        unsigned free = 0;
        for (unsigned v = 1; v <= nv; ++v) {
            if (kind[v]) {
                require(footprint[v].none());
                continue;
            }
            if (footprint[v].none()) {
                ++free;
                continue;
            }
            require(by_edges.emplace(footprint[v], int(v)).second);
            kind[v] = -1;
            for (int i = 0; i < m; ++i)
                if (footprint[v][i]) adjacent[i].set(i);
        }
        p.free = free;
        require(int(by_edges.size()) == p.n * (p.n - 1) / 2);
        // Supports of edges sharing a vertex intersect in n−2 pair
        // variables. For disjoint edges their supports intersect in four.
        std::vector<std::vector<unsigned char>> common(m, std::vector<unsigned char>(m));
        for (auto& [x, pairs] : links) {
            int i = kind[std::abs(x)] - 1;
            auto add = [&](int u) {
                for (int j = 0; j < m; ++j) common[i][j] += footprint[std::abs(u)][j];
            };
            for (auto [a, b] : pairs) {
                add(a);
                add(b);
            }
        }
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < i; ++j) {
                if (common[i][j] == p.n - 2) {
                    adjacent[i].set(j);
                    adjacent[j].set(i);
                } else
                    require(common[i][j] == 4);
            }
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < i; ++j)
                if (adjacent[i][j]) {
                    Foot star = adjacent[i] & adjacent[j];
                    if (std::find(stars.begin(), stars.end(), star) == stars.end())
                        stars.push_back(star);
                }
        require(int(stars.size()) == p.n);
        for (int i = 0; i < p.n; ++i)
            for (int j = 0; j < i; ++j) {
                auto it = by_edges.find(stars[i] ^ stars[j]);
                require(it != by_edges.end());
                label[i][j] = label[j][i] = it->second;
            }
        std::vector<bool> assigned(nv + 1);
        for (int i = 0; i < p.n; ++i)
            for (int j = 0; j < i; ++j) {
                require(!assigned[label[i][j]]);
                assigned[label[i][j]] = true;
            }
        for (int j = 0; j < m; ++j) {
            int a = -1, b = -1;
            for (int i = 0; i < p.n; ++i)
                if (stars[i][j]) {
                    if (a < 0)
                        a = i;
                    else {
                        require(b < 0);
                        b = i;
                    }
                }
            require(b >= 0 && !(p.adj[a] & bit(b)));
            p.adj[a] |= bit(b);
            p.adj[b] |= bit(a);
            ends.emplace_back(a, b);
        }
        p.check();
        std::vector<std::vector<Pair>> parity(nv + 1);
        for (int i = 0; i < m; ++i) {
            auto [a, b] = ends[i];
            std::map<Pair, bool> expected;
            for (int k = 0; k < p.n; ++k)
                if (k != a && k != b) {
                    int u = label[a][k], v = label[b][k];
                    expected[std::minmax(u, v)] = (a > k) ^ (b > k);
                }
            for (auto [x, y] : links.at(edge[i])) {
                int u = std::abs(x), v = std::abs(y);
                auto it = expected.find(std::minmax(u, v));
                require(it != expected.end());
                int z = 1 ^ (x < 0) ^ (y < 0) ^ it->second;
                parity[u].emplace_back(v, z);
                parity[v].emplace_back(u, z);
                expected.erase(it);
            }
            require(expected.empty());
        }
        std::vector<int> reversed(nv + 1, -1);
        for (unsigned root = 1; root <= nv; ++root)
            if (kind[root] < 0 && reversed[root] < 0) {
                reversed[root] = 0;
                Row todo{int(root)};
                for (size_t j = 0; j < todo.size(); ++j) {
                    int v = todo[j];
                    for (auto [u, z] : parity[v]) {
                        int want = reversed[v] ^ z;
                        if (reversed[u] < 0) {
                            reversed[u] = want;
                            todo.push_back(u);
                        } else
                            require(reversed[u] == want);
                    }
                }
            }
        std::vector<Clauses> local(p.n);
        for (auto& c : cs)
            if (!used.contains(c)) {
                if (c.size() == 1) {
                    int x = c[0], v = std::abs(x);
                    require(kind[v] && (!pins[v] || pins[v] == x));
                    pins[v] = x;
                    if (kind[v] > 0) {
                        int j = kind[v] - 1;
                        auto [a, b] = ends[j];
                        if (x == edge[j]) {
                            p.must[a] |= bit(b);
                            p.must[b] |= bit(a);
                        } else {
                            p.adj[a] &= ~bit(b);
                            p.adj[b] &= ~bit(a);
                        }
                    }
                    continue;
                }
                Mask vertices = ~Mask(0);
                for (int x : c) {
                    int j = kind[std::abs(x)] - 1;
                    require(j >= 0);
                    auto [a, b] = ends[j];
                    vertices &= bit(a) | bit(b);
                }
                require(std::has_single_bit(vertices));
                local[std::countr_zero(vertices)].push_back(c);
            }
        for (int i = 0; i < p.n; ++i) {
            p.check();
            require(stars[i].count() <= 12);
            int width = 0;
            Row index(nv + 1), orientation(nv + 1);
            unsigned on = 0, off = 0;
            for (int j = 0; j < m; ++j)
                if (stars[i][j]) {
                    int v = std::abs(edge[j]);
                    index[v] = width;
                    orientation[v] = edge[j];
                    if (pins[v]) {
                        if (pins[v] == edge[j])
                            on |= 1u << width;
                        else
                            off |= 1u << width;
                    }
                    ++width;
                }
            unsigned degrees = 0;
            std::vector<unsigned> valid;
            for (unsigned s = 0; s < (1u << width); ++s) {
                if ((s & on) != on || (s & off)) continue;
                bool ok = true;
                for (auto& c : local[i]) {
                    if (!(++steps & 4095)) p.check();
                    bool sat = false;
                    for (int x : c) {
                        int v = std::abs(x);
                        if (bool(s & (1u << index[v])) == (x == orientation[v])) {
                            sat = true;
                            break;
                        }
                    }
                    if (!sat) {
                        ok = false;
                        break;
                    }
                }
                if (ok) {
                    degrees |= 1u << std::popcount(s);
                    valid.push_back(s);
                }
            }
            require(degrees == 2 || degrees == 4);
            unsigned matching = 0;
            for (unsigned s = 0; s < (1u << width); ++s)
                if ((s & on) == on && !(s & off) && (1u << std::popcount(s)) == degrees) ++matching;
            require(matching == valid.size());
            if (degrees == 2) {
                if (p.a < 0)
                    p.a = i;
                else {
                    require(p.b < 0);
                    p.b = i;
                }
            }
        }
        require(p.a >= 0 && p.b >= 0);
        unsigned orientations = 3;
        for (int i = 0; i < p.n; ++i)
            for (int j = i + 1; j < p.n; ++j) {
                int v = label[i][j];
                if (!pins[v]) continue;
                require(i == p.a || i == p.b || j == p.a || j == p.b);
                bool before = (i == p.a || j == p.b);
                bool desired = (pins[v] > 0) ^ bool(reversed[v]);
                orientations &= before == desired ? 1 : 2;
            }
        p.ways = std::popcount(orientations);
    }
};
inline Result evaluate(unsigned n, const Clauses& cs, Deadline end, std::string& detail) try {
    if (n < 7 || n > 4096 || cs.size() > 50000 || std::chrono::steady_clock::now() >= end) return {};
    Paths p(end);
    Decoder dec(n, cs, p);
    dec.infer();
    try {
        auto z = p.run();
        detail = "order path vertices " + std::to_string(p.n) + " nodes " + std::to_string(p.nodes) +
                 " hits " + std::to_string(p.hits);
        return z;
    } catch (const Decline&) {
        detail = "timed vertices " + std::to_string(p.n) + " nodes " + std::to_string(p.nodes) +
                 " hits " + std::to_string(p.hits);
        throw;
    }
} catch (const Decline&) {
    return {};
} catch (const std::bad_alloc&) {
    return {};
}

inline Result solve(unsigned n, const Clauses& cs, Deadline end, std::string& detail) {
    auto result = evaluate(n, cs, end, detail);
    if (std::chrono::steady_clock::now() >= end) return {};
    return result;
}
} // namespace Structural::sequence::spanning
