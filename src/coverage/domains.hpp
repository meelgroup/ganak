// SPDX-License-Identifier: MIT
#pragma once
#include "blocks.hpp"
#include <unordered_map>

// Compile private CNF to small, disjoint finite domains. Values within a
// domain are *assignments*, even when their effects on all rows coincide.
// Each guard restricts some domains. Each crossing private clause forbids
// one Cartesian product of subdomains. No designated coordinate encoding,
// cardinality, pairing, equal blocks, or global polarity is required.
namespace GanakInt::coverage::domains {
using namespace generic;
struct Product {
    Mask full = 0, starts = 0, ends = 0;
    bool ternary = true;
    std::vector<Mask> cells, bad, required;
    Mask present = 0;

    // Packed fields have between one and 64 bits each. Setting the high bit
    // guards against a borrow between fields. A zero lower field clears it.
    bool nonempty(Mask q) const { return (((((q | ends) - starts) | q) & ends) == ends); }
    uint64_t size(Mask q) const {
        if (ternary) {
            // In a nonempty field of at most three bits there are one, two
            // or three choices. Count triples across all fields in parallel.
            unsigned threes = population(q & (q >> 1) & (q >> 2) & starts & ~ends & ~(ends >> 1));
            uint64_t n = uint64_t(1) << (population(q) - cells.size() - 2 * threes);
            while (threes--)
                n *= 3;
            return n;
        }
        uint64_t n = 1;
        for (auto field : cells)
            n *= population(field & q);
        return n;
    }
    bool possible(Mask q) const {
        if (!nonempty(q))
            return false;
        for (auto b : bad)
            if (!(q & ~b))
                return false;
        return true;
    }
};
inline Product compile(const Part &p, unsigned rows, Budget &work) {
    unsigned n = p.variables;
    need(n && n <= 128 && rows <= 128, "domain dimensions");
    DisjointSets groups(n + 1);
    std::vector<unsigned> sizes(n + 1, 1);
    // A guarded disjunction must fit inside one module. Unconditional
    // clauses can always be left crossing, even if they are binary.
    for (bool mandatory : {true, false})
        for (const auto &g : p.guards) {
            work.charge(1 + g.terms.size());
            if ((g.active >= 0) != mandatory || g.terms.empty())
                continue;
            if (!mandatory && g.terms.size() > 3)
                continue;
            for (auto t : g.terms) {
                unsigned a = groups.find(std::abs(g.terms[0])), b = groups.find(std::abs(t));
                if (a == b)
                    continue;
                if (unsigned(sizes[a] + sizes[b]) > truth::inputs_per_word) {
                    need(!mandatory, "domain width");
                    continue;
                }
                sizes[b] += sizes[a];
                groups.join(a, b);
            }
        }
    std::vector<Clause> vars(n + 1);
    std::vector<std::vector<const Clause *>> local(n + 1);
    std::vector<const Guard *> other;
    for (unsigned j = 1; j <= n; ++j)
        vars[groups.find(j)].push_back(j);
    for (auto &g : p.guards) {
        if (g.active < 0 && !g.terms.empty()) {
            unsigned id = groups.find(std::abs(g.terms.front()));
            if (std::all_of(g.terms.begin(), g.terms.end(),
                            [&](int t) { return groups.find(std::abs(t)) == id; })) {
                local[id].push_back(&g.terms);
                continue;
            }
        }
        other.push_back(&g);
    }
    Product a;
    unsigned used = 0;
    Mask bound = 1;
    std::vector<unsigned> slot(n + 1);
    std::vector<Mask> sat(2 * n + 1), field(n + 1);
    for (unsigned id = 1; id <= n; ++id)
        if (!vars[id].empty()) {
            const auto &v = vars[id];
            for (unsigned j = 0; j < v.size(); ++j)
                slot[v[j]] = j;
            uint64_t allowed = truth::valid(unsigned(v.size()));
            for (auto c : local[id]) {
                work.charge(1 + c->size());
                uint64_t hits = 0;
                for (int x : *c) {
                    uint64_t value = truth::variable(slot[std::abs(x)]);
                    hits |= x < 0 ? ~value : value;
                }
                allowed &= hits;
            }
            Mask bits = 0;
            for (; allowed; allowed &= allowed - 1) {
                unsigned value = std::countr_zero(allowed);
                need(used < 128, "domain capacity");
                Mask bit = Mask(1) << used++;
                bits |= bit;
                for (auto t : v)
                    sat[int(n) + (((value >> slot[t]) & 1) ? t : -t)] |= bit;
            }
            need(bits, "empty domain");
            bound *= population(bits);
            need(bound <= ~uint64_t(0), "domain product");
            for (auto t : v)
                field[t] = bits;
            a.cells.push_back(bits);
            a.ternary &= population(bits) <= 3;
            a.full |= bits;
            a.starts |= bits & -bits;
            a.ends |= Mask(1) << (used - 1);
        }
    a.required.assign(rows, a.full);
    for (auto r : p.rows)
        a.present |= Mask(1) << r;
    for (auto g : other) {
        work.charge(1 + g->terms.size());
        Mask satisfied = 0, scope = 0;
        for (int t : g->terms) {
            satisfied |= sat[int(n) + t];
            scope |= field[std::abs(t)];
        }
        if (g->active < 0) {
            Mask b = a.full & ~satisfied;
            if (a.nonempty(b))
                a.bad.push_back(b);
            need(a.bad.size() <= 128, "domain clauses");
        } else {
            auto row = p.rows[g->active];
            if (g->terms.empty())
                a.present &= ~(Mask(1) << row);
            else
                a.required[row] &= ~(scope & ~satisfied);
        }
    }

    std::sort(a.bad.begin(), a.bad.end());
    a.bad.erase(std::unique(a.bad.begin(), a.bad.end()), a.bad.end());
    return a;
}
struct Hash {
    size_t operator()(Mask x) const {
        uint64_t h =
            uint64_t(x) * 0x9e3779b97f4a7c15ULL + std::rotl(uint64_t(x >> 64), 23) * 0xbf58476d1ce4e5b9ULL;
        return h ^ (h >> 31);
    }
};
class Table {
    const Product &p;
    Budget &work;
    // Count points of q outside every forbidden box by removing points
    // in the first forbidden box they match. Every repeated intersection
    // denotes exactly the same residual product.
    uint64_t outside(Mask q, const Mask *bad, unsigned end) {
        work.charge(end + (p.ternary ? 1 : p.cells.size()));
        for (unsigned i = 0; i < end; ++i)
            if (!(q & ~bad[i]))
                return 0;
        uint64_t n = p.size(q);
        if (end <= 6) {
            for (unsigned i = 0; i < end; ++i) {
                Mask t = q & bad[i];
                if (p.nonempty(t))
                    n -= outside(t, bad, i);
            }
        } else {
            std::vector<Mask> maximal;
            for (unsigned i = 0; i < end; ++i) {
                Mask t = q & bad[i];
                if (!p.nonempty(t))
                    continue;
                work.charge(1 + maximal.size());
                bool dominated = false;
                for (unsigned j = 0; j < maximal.size();) {
                    if (!(t & ~maximal[j])) {
                        dominated = true;
                        break;
                    }
                    if (!(maximal[j] & ~t)) {
                        maximal[j] = maximal.back();
                        maximal.pop_back();
                    } else
                        ++j;
                }
                if (!dominated)
                    maximal.push_back(t);
            }
            for (unsigned i = 0; i < maximal.size(); ++i)
                n -= outside(maximal[i], maximal.data(), i);
        }
        return n;
    }
    // Each distinct product is expanded once. Store only its mask, since
    // neither the outgoing transitions nor its mass will be queried twice.
    std::vector<Mask> states;
    std::unordered_map<Mask, int, Hash> index;
    int intern(Mask q) {
        if (auto it = index.find(q); it != index.end())
            return it->second;
        work.charge(p.bad.size() + 1);
        need(index.size() < 300000, "domain intersections");
        int id = -1;
        if (p.possible(q)) {
            need(states.size() < 65536, "domain states");
            id = int(states.size());
            states.push_back(q);
        }
        index.emplace(q, id);
        return id;
    }

  public:
    Table(const Product &a, Budget &b) : p(a), work(b) { intern(a.full); }

    Histogram histogram() {
        // Each reachable restriction is generated by a set of rows. Closing
        // this set under implied rows gives a one-to-one name for the state.
        // Every actual support S is closed: a private assignment witnessing
        // S belongs to the intersection and refutes every row outside S.
        std::vector<std::pair<Mask, int>> closed;
        for (unsigned id = 0; id < states.size(); ++id) {
            Mask s = 0;
            work.charge(p.required.size());
            for (Mask t = p.present; t; t &= t - 1) {
                unsigned r = first(t);
                if (intern(states[id] & p.required[r]) == int(id))
                    s |= Mask(1) << r;
            }
            closed.emplace_back(s, id);
        }
        std::sort(closed.rbegin(), closed.rend());
        std::vector<std::vector<std::pair<Mask, uint64_t>>> present(p.required.size() + 1);
        Histogram exact;
        // The table gives upper-set masses. Invert in decreasing numeric order
        // (every proper superset is larger), scanning only the rarest row list.
        for (auto [s, id] : closed) {
            uint64_t w = outside(states[id], p.bad.data(), p.bad.size());
            if (!w)
                continue;
            unsigned j = p.required.size();
            for (Mask t = s; t; t &= t - 1)
                if (present[first(t)].size() < present[j].size())
                    j = first(t);
            work.charge(present[j].size() + population(s) + 1);
            for (auto [t, mass] : present[j])
                if (!(s & ~t)) {
                    need(w >= mass, "closure order");
                    w -= mass;
                }
            if (!w)
                continue;
            exact[s] = w;
            for (Mask t = s; t; t &= t - 1)
                present[first(t)].emplace_back(s, w);
            present.back().emplace_back(s, w);
        }
        return exact;
    }
};

// Rows may be uncovered after several choices. The next support must
// have size at least ceil(missing/remaining) in a non-increasing order.
// Enumerate each multiset once and restore labels by the multinomial.
class Cover {
    Budget &work;
    struct Bin {
        Mask s;
        uint64_t mass;
        unsigned capacity;
    };
    std::vector<Bin> bins;
    std::vector<std::vector<unsigned>> index;
    std::array<unsigned, 8> picked{};
    mpz_class answer = 0;
    unsigned k;
    void terminal(unsigned multiplicity) {
        mpz_class w = multiplicity;
        std::array<Mask, 8> depth{};
        work.charge(k);
        for (unsigned j = 0; j < k; ++j) {
            const auto &b = bins[picked[j]];
            if constexpr (sizeof(unsigned long) >= sizeof(uint64_t))
                w *= static_cast<unsigned long>(b.mass);
            else
                w *= as_mpz(b.mass);
            Mask carry = b.s;
            for (unsigned d = 0; carry; ++d) {
                auto t = depth[d] & carry;
                depth[d] |= carry;
                carry = t;
            }
        }
        for (unsigned d = 2; d <= k; ++d)
            if (depth[d - 1] != depth[d])
                w *= power((1u << d) - 1, population(depth[d - 1] ^ depth[d]));
        answer += w;
    }
    void walk(Mask missing, unsigned left, unsigned first_id, unsigned rep, unsigned mult) {
        unsigned n = population(missing);
        if (left == 1 && n) {
            unsigned r = first(missing);
            for (Mask t = missing; t; t &= t - 1)
                if (index[first(t)].size() < index[r].size())
                    r = first(t);
            work.charge(index[r].size() + n);
            for (unsigned i : index[r]) {
                if (bins[i].capacity < n)
                    break;
                if (i < first_id || (missing & ~bins[i].s))
                    continue;
                picked[k - 1] = i;
                terminal(i == first_id ? mult / (rep + 1) : mult);
            }
            return;
        }
        for (unsigned i = first_id; i < bins.size(); ++i) {
            work.charge();
            const auto &b = bins[i];
            if (b.capacity * left < n)
                break;
            Mask rest = missing & ~b.s;
            if (population(rest) > b.capacity * (left - 1))
                continue;
            picked[k - left] = i;
            unsigned run = i == first_id ? rep + 1 : 1;
            if (left == 1)
                terminal(mult / run);
            else
                walk(rest, left - 1, i, run, mult / run);
        }
    }

  public:
    explicit Cover(Budget &w) : work(w) {}
    mpz_class run(const Histogram &h, unsigned copies, unsigned rows) {
        k = copies;
        need(k >= 2 && k <= 7, "cover degree");
        index.resize(rows);
        for (auto [s, mass] : h)
            bins.push_back({s, mass, population(s)});
        std::sort(bins.begin(), bins.end(), [](const Bin &a, const Bin &b) {
            return a.capacity != b.capacity ? a.capacity > b.capacity : a.s < b.s;
        });
        for (unsigned i = 0; i < bins.size(); ++i) {
            work.charge(1 + bins[i].capacity);
            for (Mask t = bins[i].s; t; t &= t - 1)
                index[first(t)].push_back(i);
        }
        for (const auto &v : index)
            if (v.empty())
                return 0;
        walk(ones(rows), k, 0, 0, factorial(k));
        return answer;
    }
};

} // namespace GanakInt::coverage::domains

namespace GanakInt::coverage::generic {

// Direct enumeration and domain intersection yield the same histogram.
// In either case independent parts multiply the count exactly once.
inline System decode(const Layout &layout, Budget &budget) {
    System system;
    system.kind = layout.kind;
    system.rows = layout.rows;
    uint64_t remaining = 250'000'000;
    for (const auto &[id, part] : layout.parts) {
        Histogram h;
        if (layout.wide && !part.rows.empty()) {
            auto product = domains::compile(part, layout.rows, budget);
            h = domains::Table(product, budget).histogram();
        } else
            h = enumerate(part, budget, remaining);
        if (part.rows.empty())
            system.independent *= as_mpz(h[0]);
        else if (h.empty())
            system.independent = 0;
        else
            ++system.types[std::move(h)];
        if (system.independent == 0)
            break;
    }
    return system;
}
} // namespace GanakInt::coverage::generic
