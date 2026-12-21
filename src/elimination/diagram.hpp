// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/simplify.hpp"
#include "dense.hpp"
#include <bit>
#include <numeric>
#include <set>
#include <utility>

namespace GanakInt::elimination::diagram {
using namespace circuit;
struct Capacity {};
struct Contradiction {};

// Let the incident clauses be (x or A_i) and (!x or B_i). If the
// conjunction of all A_i and B_i is unsatisfiable, at most one value of
// x is feasible. A bounded search that runs out of work returns "maybe".
// Retain an unsatisfiable subset as a local certificate of uniqueness.
class Definition {
    using Mask = uint64_t;
    struct Row {
        Mask neg, pos;
    };
    Row rows[35];
    Clause index;
    unsigned gas;

    bool maybe(Mask lo, Mask hi, Mask remaining) {
        if (!gas) return true;
        --gas;
        Mask split = 0;
        int best = 65;
        for (Mask j = remaining; j; j &= j - 1) {
            Row r = rows[std::countr_zero(j)];
            if ((lo & r.neg) | (hi & r.pos)) {
                remaining &= ~(j & -j);
                continue;
            }
            Mask open = (r.neg | r.pos) & ~(lo | hi);
            if (!open) return false;
            if (std::has_single_bit(open)) return maybe(lo | (r.neg & open), hi | (r.pos & open), remaining);
            int k = std::popcount(open);
            if (k < best) {
                best = k;
                split = open & -open;
            }
        }
        return !split || maybe(lo | split, hi, remaining) || maybe(lo, hi | split, remaining);
    }

  public:
    Mask core;
    explicit Definition(unsigned n) : index(n + 1) {}

    bool test(const Formula &f, const Clause &ids, int v, Budget &budget) {
        if (ids.empty() || ids.size() > 35) return false;
        int next = 0;
        for (int id : ids)
            for (int x : f.clauses[id]) index[var_of(x)] = -1;
        core = (Mask(1) << ids.size()) - 1;
        unsigned i = 0;
        for (int id : ids) {
            auto &r = rows[i++];
            r = {};
            for (int x : f.clauses[id])
                if (var_of(x) != v) {
                    int &k = index[var_of(x)];
                    if (k < 0) k = next++;
                    if (k >= 64) return false;
                    (x < 0 ? r.neg : r.pos) |= Mask(1) << k;
                }
        }
        gas = 64;
        bool unique = !maybe(0, 0, core);
        if (unique)
            for (Mask j = core; j && gas; j &= j - 1) {
                Mask trial = core ^ (j & -j);
                if (!maybe(0, 0, trial)) core = trial;
            }
        budget.charge((65 - gas) * ids.size());
        return unique;
    }
};

// Resolve each core clause against all opposite uses, including those
// inside the core. For any assignment, some core tail is false and hence
// forces x. Its resolvents check every clause that value might violate.
inline void reduce(Formula &f, unsigned &shift, Budget &budget) {
    for (unsigned round = 0; round < 6; ++round) {
        unsigned old = f.n;
        Clause marks(f.n + 1);
        Clauses ids(f.n + 1);
        Definition proof(f.n);
        for (unsigned i = 0; i < f.clauses.size(); ++i)
            for (int x : f.clauses[i]) ids[var_of(x)].push_back(i);
        std::vector<uint8_t> live(f.clauses.size(), 1);
        unsigned gone = 0;
        for (unsigned step : {5, 15, 35}) {
            for (int v = 1; v <= int(f.n); ++v) {
                auto &list = ids[v];
                budget.charge(1 + list.size());
                std::erase_if(list, [&](int i) { return !live[i]; });
                if (list.size() > step || !proof.test(f, list, v, budget)) continue;
                Clause pos, neg;
                for (unsigned i = 0; i < list.size(); ++i) {
                    auto &c = f.clauses[list[i]];
                    (std::find(c.begin(), c.end(), v) == c.end() ? neg : pos).push_back(i);
                }
                std::set<Clause> out;
                for (int i : pos)
                    for (int j : neg) {
                        if (!(((proof.core >> i) | (proof.core >> j)) & 1)) continue;
                        Clause c;
                        for (int x : f.clauses[list[i]])
                            if (x != v) c.push_back(x);
                        for (int x : f.clauses[list[j]])
                            if (x != -v) c.push_back(x);
                        budget.charge(c.size() + 1);
                        if (normalize_clause(c, marks)) out.insert(c);
                    }
                budget.charge(out.size() * out.size());
                auto smaller = [](int a, int b) {
                    return var_of(a) == var_of(b) ? a < b : var_of(a) < var_of(b);
                };
                std::erase_if(out, [&](const Clause &c) {
                    for (auto &d : out)
                        if (d.size() < c.size() &&
                            std::includes(c.begin(), c.end(), d.begin(), d.end(), smaller))
                            return true;
                    return false;
                });
                if (out.size() > list.size()) continue;
                if (std::any_of(out.begin(), out.end(), [](auto &c) { return c.size() > 8; })) continue;
                ++gone;
                for (int i : list) live[i] = 0;
                list.clear();
                for (auto &c : out) {
                    for (int x : c) ids[var_of(x)].push_back(f.clauses.size());
                    live.push_back(1);
                    f.clauses.push_back(c);
                }
            }
        }
        Clauses remain;
        for (unsigned i = 0; i < live.size(); ++i)
            if (live[i]) remain.push_back(std::move(f.clauses[i]));
        f.clauses = std::move(remain);
        auto u = simplify(f, budget);
        if (u.unsatisfiable) throw Contradiction{};
        // simplify counts each vacated index as free. A defined variable
        // has exactly one extension, so remove those powers of two.
        if (u.free < gone) throw Capacity{};
        shift += u.free - gone;
        f = std::move(u.formula);
        if (old == f.n) break;
    }
}

// Use the dense planner's elimination order without allocating its
// exponential tables. The diagram has independent node and operation caps.
inline Clause order(const Formula &f, Budget &budget) {
    try {
        auto ranks = dense::plan<27, 0>(f, budget);
        Clause seq(f.n);
        for (unsigned v = 1; v <= f.n; ++v) seq[ranks[v] - 1] = int(v);
        return seq;
    } catch (const dense::Limit &) {
        return {};
    }
}

struct ADD {
    using U = uint32_t;
    struct Edge {
        U x, w;
        bool operator==(const Edge &) const = default;
    };
    struct Node {
        U v, first;
        Edge l, h;
    };
    struct Entry {
        U op;
        Edge a, b, r;
    };
    static constexpr unsigned slots = 1 << 17;
    static constexpr unsigned table = 1 << 16;
    static constexpr U large = 1u << 31;
    static constexpr Edge zero{0, 0}, one{0, 1};

    unsigned hash(U x, Edge a, Edge b) const {
        auto h =
            x * 0x9e3779b9u + a.x * 0x85ebca6bu + b.x * 0xc2b2ae35u + a.w * 0x7d1b3dadu + b.w * 0x51633e2du;
        h ^= h >> 16;
        h *= 0x7feb352du;
        h ^= h >> 15;
        return h;
    }
    U n;
    uint64_t ops = 0;
    std::vector<Node> nodes;

    // Hold on to GMP limb storage between diagrams. ids maps occupied
    // hash slots to weights in values. A reset invalidates all keys,
    // allowing the next diagram to overwrite values from the beginning.
    static constexpr unsigned weight_slots = 1 << 18;
    static constexpr unsigned max_weights = 140000;
    std::vector<mpz_class> values;
    std::vector<U> ids, touched;
    mpz_class left, right, scratch, gcd;
    std::vector<U> uniq;
    std::vector<Entry> memo;
    std::vector<U> index;
    Budget &budget;
    explicit ADD(U size, Budget &b)
        : n(size), ids(weight_slots), uniq(slots), memo(table), index(size + 1), budget(b) {
        // extract() may retain two references across an insertion.
        values.reserve(max_weights);
        nodes.reserve(slots * 2 / 3);
        nodes.push_back({n, n, zero, zero});
    }
    void reset(U size) {
        budget.charge((slots + table) / 8 + nodes.size());
        n = size;
        nodes.resize(1);
        nodes[0] = {n, n, zero, zero};
        ops = 0;
        std::fill(uniq.begin(), uniq.end(), 0);
        std::fill(memo.begin(), memo.end(), Entry{});
        for (U j : touched) ids[j] = 0;
        touched.clear();
    }

    // A clear high bit encodes the weight itself. Otherwise compare
    // against the complete stored integer, even after a hash match.
    U intern(const mpz_class &x) {
        if (x < large) return U(x.get_ui());
        auto ptr = x.get_mpz_t();
        uint64_t key = 0;
        for (size_t i = 0; i < mpz_size(ptr); ++i) key = key * 0x9e3779b9u + mpz_getlimbn(ptr, i);
        U slot = hash(0, {U(key), U(key >> 32)}, zero) & (weight_slots - 1);
        while (ids[slot]) {
            budget.charge();
            U id = ids[slot];
            if (values[id - large] == x) return id;
            slot = (slot + 1) & (weight_slots - 1);
        }
        size_t i = touched.size();
        if (i >= max_weights) throw Capacity{};
        if (values.size() == i)
            values.emplace_back(x);
        else
            values[i] = x;
        touched.push_back(slot);
        return ids[slot] = U(i) + large;
    }
    const mpz_class &value(U v, mpz_class &temp) {
        if (v >= large) return values[v - large];
        temp = v;
        return temp;
    }
    U mul(U a, U b) {
        if (a == 1 || !b) return b;
        if (b == 1 || !a) return a;
        uint64_t p = uint64_t(a) * b;
        if (p < large) return U(p);
        scratch = value(a, left) * value(b, right);
        return intern(scratch);
    }
    U add(U a, U b) {
        if (!a) return b;
        if (!b) return a;
        if (uint64_t(a) + b < large) return a + b;
        scratch = value(a, left) + value(b, right);
        return intern(scratch);
    }
    U extract(U &a, U &b) {
        if (a == 1 || b == 1) return 1;
        if (!a) return std::exchange(b, 1u);
        if (!b) return std::exchange(a, 1u);
        if (a == b) {
            b = 1;
            return std::exchange(a, 1u);
        }
        if (a < large && b < large) {
            U g = std::gcd(a, b);
            a /= g;
            b /= g;
            return g;
        }
        auto &x = value(a, left), &y = value(b, right);
        mpz_gcd(gcd.get_mpz_t(), x.get_mpz_t(), y.get_mpz_t());
        if (gcd == 1) return 1;
        mpz_divexact(scratch.get_mpz_t(), x.get_mpz_t(), gcd.get_mpz_t());
        a = intern(scratch);
        mpz_divexact(scratch.get_mpz_t(), y.get_mpz_t(), gcd.get_mpz_t());
        b = intern(scratch);
        return intern(gcd);
    }
    Edge scale(Edge a, U w) {
        if (!w) return zero;
        return {a.x, mul(a.w, w)};
    }
    Edge make(U v, Edge l, Edge h) {
        if (l == h) return l;
        auto w = extract(l.w, h.w);
        auto j = hash(v, l, h) & (slots - 1);
        while (uniq[j]) {
            budget.charge();
            auto a = nodes[uniq[j]];
            if (a.v == v && a.l == l && a.h == h) return {uniq[j], w};
            j = (j + 1) & (slots - 1);
        }
        if (nodes.size() >= slots * 2 / 3) throw Capacity{};
        uniq[j] = nodes.size();
        U first = std::min(index[v], std::min(nodes[l.x].first, nodes[h.x].first));
        nodes.push_back({v, first, l, h});
        return {uniq[j], w};
    }

    Edge add_edges(Edge x, Edge y) {
        budget.charge(4);
        if (++ops > 8000000) throw Capacity{};
        if (!x.w) return y;
        if (!y.w) return x;
        if (x.x == y.x) return {x.x, add(x.w, y.w)};
        if (x.x > y.x) std::swap(x, y);
        U w = extract(x.w, y.w);
        auto &slot = memo[hash(n + 1, x, y) & (table - 1)];
        if (slot.a == x && slot.b == y && slot.op == n + 1) return scale(slot.r, w);
        Node a = nodes[x.x], b = nodes[y.x];
        U v = std::min(a.v, b.v);
        auto child = [&](Edge low, Edge high) {
            Edge p = a.v == v ? scale(low, x.w) : x;
            Edge q = b.v == v ? scale(high, y.w) : y;
            return add_edges(p, q);
        };
        Edge l = child(a.l, b.l);
        Edge h = child(a.h, b.h);
        Edge result = make(v, l, h);
        slot = {n + 1, x, y, result};
        return scale(result, w);
    }

    // Fuse the last product with marginalization. target == n means
    // plain multiplication. When the target disappears on a path its
    // two values still contribute identical copies of the product.
    Edge contract(Edge x, Edge y, U target) {
        budget.charge(4);
        if (++ops > 8000000) throw Capacity{};
        if (!x.w || !y.w) return zero;
        if (x.x > y.x) std::swap(x, y);
        if (!x.x && target == n) return scale(y, x.w);
        Node a = nodes[x.x], b = nodes[y.x];
        U w = mul(x.w, y.w);
        x.w = y.w = 1;
        if (std::min(a.first, b.first) > target) return scale(contract(x, y, n), mul(2, w));
        auto &slot = memo[hash(target, x, y) & (table - 1)];
        if (slot.a == x && slot.b == y && slot.op == target) return scale(slot.r, w);
        U v = std::min(a.v, b.v);
        U next = index[v] == target ? n : target;
        Edge l = contract(a.v == v ? a.l : x, b.v == v ? b.l : y, next);
        Edge h = contract(a.v == v ? a.h : x, b.v == v ? b.h : y, next);
        Edge r = next == target ? make(v, l, h) : add_edges(l, h);
        slot = {target, x, y, r};
        return scale(r, w);
    }
    // Every nonconstant factor is placed in its first live bucket.
    // Empty buckets still sum out their variable.
    mpz_class count(const Formula &f, const Clause &order) {
        std::vector<U> rank(n + 1), freq(n + 1);
        for (auto &c : f.clauses)
            for (int x : c) ++freq[var_of(x)];
        // Expose frequent guards before the local variables they select.
        // rank orders diagram tests, index maps ranks to sum-out steps.
        Clause seq = order;
        std::stable_sort(seq.begin(), seq.end(),
                         [&](int a, int b) { return std::max(freq[a], 25u) > std::max(freq[b], 25u); });
        for (U j = 0; j < n; ++j) rank[seq[j]] = j;
        for (U j = 0; j < n; ++j) index[rank[order[j]]] = j;
        std::vector<std::vector<Edge>> todo(n + 1);
        for (auto c : f.clauses) {
            std::sort(c.begin(), c.end(), [&](int a, int b) { return rank[var_of(a)] > rank[var_of(b)]; });
            Edge row = zero;
            for (int x : c) row = make(rank[var_of(x)], x > 0 ? row : one, x > 0 ? one : row);
            todo[nodes[row.x].first].push_back(row);
        }
        for (U pos = 0; pos < n; ++pos) {
            auto &bucket = todo[pos];
            std::sort(bucket.begin(), bucket.end(),
                      [](auto a, auto b) { return a.x == b.x ? a.w < b.w : a.x < b.x; });
            Edge result = bucket.empty() ? Edge{0, 2} : one;
            for (size_t i = 0; i < bucket.size(); ++i)
                result = contract(result, bucket[i], i + 1 == bucket.size() ? pos : n);
            if (!result.w) return 0;
            todo[nodes[result.x].first].push_back(result);
        }
        mpz_class product = 1;
        for (auto id : todo[n]) product *= value(id.w, left);
        return product;
    }
};

struct Worker {
    Budget &budget;
    ADD diagram;
    unsigned nodes = 0;
    Worker(unsigned n, Budget &b) : budget(b), diagram(n, b) {}

    mpz_class run(Formula f, unsigned depth = 0) {
        if (++nodes > 16384 || depth > 32) throw Capacity{};
        unsigned shift = 0;
        try {
            // Allow several guard assignments to simplify the formula
            // between successive rounds of local definition proofs.
            if (depth % 6 == 0) reduce(f, shift, budget);
        } catch (Contradiction &) {
            return 0;
        }
        if (!f.n) return mpz_class(1) << shift;
        Clause seq = order(f, budget);
        if (!seq.empty()) {
            diagram.reset(f.n);
            try {
                return diagram.count(f, seq) << shift;
            } catch (Capacity &) {
                // A failed diagram has no effect on the residual.
            }
        }
        Clause freq(f.n + 1);
        for (auto &c : f.clauses)
            for (int x : c) ++freq[var_of(x)];
        int v = std::max_element(freq.begin(), freq.end()) - freq.begin();
        mpz_class total = 0;
        for (int x : {v, -v}) {
            f.clauses.push_back({x});
            auto u = simplify(f, budget);
            f.clauses.pop_back();
            if (!u.unsatisfiable) total += run(std::move(u.formula), depth + 1) << u.free;
        }
        return total << shift;
    }
};

// All-visible unweighted input only. As in other nested counters, a
// shared Budget exhaustion propagates to the enclosing attempt.
inline std::optional<mpz_class> count(const Formula &f, Budget &budget) {
    if (f.n > 1024 || f.clauses.size() > 16384) return {};
    budget.charge(1 + f.n + f.clauses.size());
    Clause marks(f.n + 1);
    size_t literals = 0;
    for (auto &c : f.clauses) {
        if (c.size() > 64 || (literals += c.size()) > 65536) return {};
        if (c.empty()) return 0;
        budget.charge(c.size());
        for (int x : c)
            if (!x || x < -int(f.n) || x > int(f.n) || marks[var_of(x)]++) return {};
        for (int x : c) marks[var_of(x)] = 0;
    }
    try {
        return Worker(f.n, budget).run(f);
    } catch (Capacity &) {
        return {};
    }
}
} // namespace GanakInt::elimination::diagram
