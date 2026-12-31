// SPDX-License-Identifier: MIT
// A reduced ordered BDD with a node limit. Level i is the i-th variable of
// the order. Nodes 0 and 1 are the terminals. Past the node limit every
// operation returns False and over() is set, so callers build freely and
// check once.
#pragma once

#include "formula.hpp"

#include <algorithm>

namespace GanakInt::circuit {

class Bdd {
public:
    using Ref = uint32_t;
    static constexpr Ref False = 0, True = 1;

    Bdd(uint32_t levels, size_t max_nodes, Budget &b, size_t max_cache = SIZE_MAX)
        : level_count(levels), node_limit(max_nodes), cache_limit(max_cache), budget(b) {
        nodes.push_back({levels, 0, 0});
        nodes.push_back({levels, 1, 1});
        unique.assign(1 << 16, 0);
        cache.assign(1 << 16, {0, 0, 0, 0});
    }

    bool over() const { return exceeded; }
    size_t size() const { return nodes.size(); }
    uint32_t levels() const { return level_count; }
    uint32_t level(Ref f) const { return nodes[f].level; }
    Ref low(Ref f) const { return nodes[f].low; }
    Ref high(Ref f) const { return nodes[f].high; }

    Ref variable(uint32_t level) { return make(level, False, True); }
    Ref ite(Ref f, Ref g, Ref h) {
        if (exceeded)
            return False;
        if (f == True)
            return g;
        if (f == False)
            return h;
        if (g == h)
            return g;
        if (g == True && h == False)
            return f;
        Entry &e = cache[hash(f, g, h) & (cache.size() - 1)];
        if (e.f == f && e.g == g && e.h == h && e.result)
            return e.result - 1;
        budget.charge();
        const uint32_t v = std::min({level(f), level(g), level(h)});
        const Ref r1 = ite(cofactor(f, v, true), cofactor(g, v, true), cofactor(h, v, true));
        const Ref r0 = ite(cofactor(f, v, false), cofactor(g, v, false), cofactor(h, v, false));
        const Ref r = make(v, r0, r1);
        if (exceeded)
            return False;
        // The cache can have grown in the recursion.
        cache[hash(f, g, h) & (cache.size() - 1)] = {f, g, h, r + 1};
        return r;
    }
    Ref land(Ref f, Ref g) { return ite(f, g, False); }
    Ref lor(Ref f, Ref g) { return ite(f, True, g); }
    Ref lnot(Ref f) { return ite(f, False, True); }

    // Copy an ordered prefix while existentially quantifying every
    // level after it. In a reduced BDD any non-false suffix has a model.
    // The source order is unchanged, so make() can reuse the cofactors
    // directly without compiling a second ITE for every retained node.
    Ref project_prefix(const Bdd &source, Ref root) {
        budget.charge(source.size());
        std::vector<Ref> memo(source.size(), UINT32_MAX);
        auto copy = [&](auto &self, Ref f) -> Ref {
            if (f <= True)
                return f;
            if (source.level(f) >= levels())
                return True;
            if (memo[f] == UINT32_MAX) {
                Ref lo = self(self, source.low(f));
                Ref hi = self(self, source.high(f));
                memo[f] = make(source.level(f), lo, hi);
            }
            return memo[f];
        };
        return copy(copy, root);
    }

    // The number of assignments of all levels that satisfy f.
    mpz_class count(Ref f) {
        std::vector<mpz_class> memo(nodes.size());
        std::vector<bool> done(nodes.size());
        auto visit = [&](auto &self, Ref r) -> const mpz_class & {
            if (!done[r]) {
                done[r] = true;
                if (r <= True)
                    memo[r] = r;
                else {
                    budget.charge();
                    memo[r] = (mpz_class(self(self, low(r))) << (level(low(r)) - level(r) - 1)) +
                              (mpz_class(self(self, high(r))) << (level(high(r)) - level(r) - 1));
                }
            }
            return memo[r];
        };
        return visit(visit, f) << level(f);
    }

    // Calls fn(values of all levels) for each satisfying assignment until
    // fn returns false or `limit` assignments were visited. Returns
    // whether all assignments were visited.
    template <typename Fn> bool for_each_model(Ref f, Fn &&fn, uint64_t limit) {
        std::vector<uint8_t> values(level_count, 0);
        uint64_t visited = 0;
        auto visit = [&](auto &self, Ref r, uint32_t lev) -> bool {
            if (r == False)
                return true;
            if (lev == level_count)
                return ++visited <= limit && fn(values);
            for (uint8_t b = 0; b < 2; ++b) {
                values[lev] = b;
                const Ref next = level(r) > lev ? r : (b ? high(r) : low(r));
                if (!self(self, next, lev + 1))
                    return false;
            }
            return true;
        };
        return visit(visit, f, 0);
    }

private:
    struct Node {
        uint32_t level;
        Ref low, high;
    };
    struct Entry {
        Ref f, g, h, result;
    };
    uint32_t level_count;
    size_t node_limit, cache_limit;
    Budget &budget;
    bool exceeded = false;
    std::vector<Node> nodes;
    std::vector<Ref> unique; // open addressing, 0 is empty
    std::vector<Entry> cache;

    static uint64_t hash(uint64_t a, uint64_t b, uint64_t c) {
        const uint64_t h =
            a * 0x9E3779B97F4A7C15ULL ^ b * 0xC2B2AE3D27D4EB4FULL ^ c * 0x165667B19E3779F9ULL;
        return h ^ (h >> 29);
    }
    Ref cofactor(Ref f, uint32_t v, bool b) const {
        return level(f) == v ? (b ? high(f) : low(f)) : f;
    }
    Ref make(uint32_t v, Ref l, Ref h) {
        if (exceeded)
            return False;
        if (l == h)
            return l;
        const size_t mask = unique.size() - 1;
        size_t i = hash(v, l, h) & mask;
        for (; unique[i]; i = (i + 1) & mask) {
            const Node &n = nodes[unique[i]];
            if (n.level == v && n.low == l && n.high == h)
                return unique[i];
        }
        if (nodes.size() >= node_limit) {
            exceeded = true;
            return False;
        }
        nodes.push_back({v, l, h});
        unique[i] = Ref(nodes.size() - 1);
        if (nodes.size() * 2 > unique.size())
            grow();
        return Ref(nodes.size() - 1);
    }
    void grow() {
        unique.assign(unique.size() * 2, 0);
        // The direct-mapped ITE cache need not grow with the unique
        // table on large diagrams. Eviction only causes recomputation.
        if (cache.size() < cache_limit) {
            // A resize invalidates every cached ITE result. Release the old
            // table before allocating its replacement to avoid two live caches.
            std::vector<Entry>().swap(cache);
            cache.resize(unique.size());
        }
        const size_t mask = unique.size() - 1;
        for (Ref r = 2; r < nodes.size(); ++r) {
            size_t i = hash(nodes[r].level, nodes[r].low, nodes[r].high) & mask;
            while (unique[i])
                i = (i + 1) & mask;
            unique[i] = r;
        }
    }
};

} // namespace GanakInt::circuit
