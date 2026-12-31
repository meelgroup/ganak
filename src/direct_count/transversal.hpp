// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <map>
#include <optional>
#include <set>
#include <gmpxx.h>
#include <vector>

namespace GanakInt::transversal {
using Mask = uint64_t;

// Each edge needs at least one selected vertex. For each incidence i in E,
// y(E,i) means "none selected in E minus i". In a cover this implies i,
// so the explicit AND with i in that definition is also permitted.
// The remaining clauses demand a private edge for every selected vertex.
// All auxiliaries are functional. Restrict recognition to edges of size
// >= 3 and vertices in >= 2 edges so binary clauses are gate implications.
struct Variable {
    Mask bit = 0, owner = 0;
    Mask gate[2]{}, binary[2]{};
    int sign = -1;
    bool fixed = false;
};

inline constexpr uint64_t default_work = 20'000'000'000ULL;
struct Budget {
    uint64_t used = 0, limit = default_work;
    bool pay(uint64_t n) {
        if (n > limit - used) return false;
        used += n;
        return true;
    }
};

template<class Rows>
bool decode(unsigned n, const Rows &rows, std::vector<Mask> &complements, Mask &all, Budget &budget, std::vector<Variable> &vars) {
    // At least two binary implications and one definition per witness.
    // Isolated units are permitted. With no unmentioned variables, m >= n.
    if (rows.size() < n || n > (128ULL << 20) / sizeof(Variable)) return false;
    if (!budget.pay(n)) return false;
    std::vector<uint8_t> degree(n);
    unsigned vertices = 0;
    for (const auto &c : rows) {
        if (c.empty() || !budget.pay(1 + c.size())) return false;
        for (auto l : c) {
            if (l.var() >= n) return false;
            if (c.size() < 3) continue;
            auto &d = degree[l.var()];
            if (d < 3 && ++d == 3 && ++vertices > 64) return false;
        }
    }
    if (!vertices || !budget.pay(4ULL * n)) return false;
    for (auto d : degree) if (d == 1) return false;
    vars.resize(n);
    unsigned count = 0;
    for (unsigned i = 0; i < n; ++i) {
        if (degree[i] == 3) {
            vars[i].bit = Mask(1) << count++;
            all |= vars[i].bit;
        }
    }
    // Infer orientations from all-vertex clauses and positive witness uses.
    for (const auto &c : rows) {
        if (!budget.pay(1 + 2 * c.size())) return false;
        if (c.size() == 2) continue;
        if (c.size() == 1) {
            unsigned i = c.front().var();
            if (degree[i]) return false;
            vars[i].fixed = true;
        }
        bool edge = true;
        for (auto l : c) {
            auto &v = vars[l.var()];
            if (v.bit) continue;
            edge = false;
            if (v.sign >= 0 && v.sign != l.sign()) return false;
            v.sign = l.sign();
        }
        if (edge) for (auto l : c) {
            auto &v = vars[l.var()];
            if (v.sign >= 0 && v.sign != l.sign()) return false;
            v.sign = l.sign();
        }
    }
    for (auto &v : vars) if (v.sign < 0) return false;

    std::map<Mask, Mask> missing;
    Mask owners = 0;
    for (const auto &c : rows) {
        if (!budget.pay(1 + 2 * c.size())) return false;
        if (c.size() == 1) continue;
        if (c.size() == 2) {
            auto a = c[0], b = c[1];
            if (vars[a.var()].bit) std::swap(a, b);
            auto &y = vars[a.var()];
            auto &x = vars[b.var()];
            if (y.bit || y.fixed || !x.bit || y.sign == a.sign()) return false;
            y.binary[x.sign == b.sign()] |= x.bit;
            continue;
        }
        Mask pos = 0, neg = 0;
        unsigned aux = 0, last = 0;
        for (auto l : c) {
            auto &v = vars[l.var()];
            if (v.bit) (v.sign == l.sign() ? pos : neg) |= v.bit;
            else { ++aux; last = l.var(); }
        }
        if (!aux) {
            if (neg || std::popcount(pos) < 3) return false;
            if (!budget.pay(1 + 2 * std::bit_width(missing.size()))) return false;
            missing[pos] = pos;
            // Each distinct edge must have at least three witnesses.
            if (missing.size() > n / 3) return false;
        } else if (aux == 1) {
            auto &y = vars[last];
            if (y.gate[0] || !pos) return false;
            y.gate[0] = pos;
            y.gate[1] = neg;
        } else {
            if (pos || !std::has_single_bit(neg) || (owners & neg)) return false;
            owners |= neg;
            for (auto l : c) {
                auto &y = vars[l.var()];
                if (y.bit) continue;
                if (y.owner) return false;
                y.owner = neg;
            }
        }
    }
    if (owners != all) return false;
    for (auto &y : vars) if (!y.bit && !y.fixed) {
        if (!y.owner || !y.gate[0] || (y.gate[0] & y.owner) ||
            y.gate[0] != y.binary[0] || y.gate[1] != y.binary[1] ||
            (y.gate[1] && y.gate[1] != y.owner)) return false;
        if (!budget.pay(1 + 2 * std::bit_width(missing.size()))) return false;
        auto it = missing.find(y.owner | y.gate[0]);
        if (it == missing.end()) return false;
        it->second &= ~y.owner;
    }
    for (auto [edge, need] : missing) {
        if (need) return false;
        complements.push_back(all ^ edge);
    }
    return !complements.empty();
}

// A sparse signature stores exactly the shown variables whose oriented
// literal is true. Orientation is fixed across all covers, so equality of
// these signatures is precisely equality of the original projections.
struct Projection {
    struct Test { unsigned var; Mask mask; bool vertex; };
    std::vector<Test> tests;
    std::set<std::vector<unsigned>> seen;
    uint64_t bytes = 0;

    bool record(Mask cover, Budget &budget) {
        if (!budget.pay(tests.size())) return false;
        std::vector<unsigned> key;
        for (auto t : tests) {
            // Fixed literals have empty gate masks and are always true.
            if (bool(cover & t.mask) == t.vertex) key.push_back(t.var);
        }
        if (!budget.pay((1 + key.size()) * (1 + 2 * std::bit_width(seen.size())))) return false;
        auto cost = 128 + sizeof(unsigned) * key.capacity();
        if (seen.insert(std::move(key)).second) bytes += cost;
        return bytes <= (256ULL << 20);
    }
};

struct Price { unsigned var; const mpq_class *pos, *neg; };

// First deduplicate complete projections, then coalesce distinct projections
// priced alike. The price key uses one bit per unequal pair. Move rational
// factors to a common denominator so there is only one final reduction.
inline std::optional<mpq_class> mass(const Projection &p, const std::vector<Variable> &vars,
                                     const std::vector<Price> &prices, Budget &budget) try {
    struct Factor { unsigned var; mpz_class lo, hi; };
    std::vector<Factor> factors;
    mpz_class common = 1, denominator = 1;
    uint64_t bits = 1;
    for (auto [i, pos, neg] : prices) {
        if (i >= vars.size()) return {};
        auto it = std::lower_bound(p.tests.begin(), p.tests.end(), i,
                                   [](auto t, unsigned k) { return t.var < k; });
        if (it == p.tests.end() || it->var != i) return {};
        if (vars[i].sign) std::swap(pos, neg);
        if (!budget.pay(std::bit_width(p.tests.size()) + 1)) return {};
        if (*pos == 1 && *neg == 1) continue;
        for (auto q : {pos, neg}) {
            bits += mpz_sizeinbase(q->get_num_mpz_t(), 2) + mpz_sizeinbase(q->get_den_mpz_t(), 2);
        }
        // Charge an upper bound in schoolbook limb products.
        if (bits > (1ULL << 20) || !budget.pay(4 * (bits / 32 + 1) * (bits / 32 + 1))) return {};
        if (*pos == *neg) {
            common *= pos->get_num();
            denominator *= pos->get_den();
        } else {
            if (factors.size() == 64) return {};
            factors.push_back({i, neg->get_num() * pos->get_den(), pos->get_num() * neg->get_den()});
            denominator *= pos->get_den() * neg->get_den();
        }
    }
    std::map<Mask, unsigned long> multiplicity;
    for (auto &key : p.seen) {
        if (!budget.pay(factors.size() * (1 + std::bit_width(key.size())) +
                        1 + 2 * std::bit_width(multiplicity.size()))) return {};
        Mask pattern = 0;
        for (auto &f : factors)
            pattern = (pattern << 1) | std::binary_search(key.begin(), key.end(), f.var);
        ++multiplicity[pattern];
    }
    mpz_class total = 0;
    for (auto [key, number] : multiplicity) {
        Mask pattern = key;
        if (!budget.pay((1 + factors.size()) * (1 + bits / 32) * (1 + bits / 32))) return {};
        mpz_class term = number;
        for (auto it = factors.rbegin(); it != factors.rend(); ++it) {
            term *= (pattern & 1) ? it->hi : it->lo;
            pattern >>= 1;
        }
        total += term;
    }
    mpq_class value(total * common, denominator);
    value.canonicalize();
    return value;
} catch (const std::bad_alloc &) {
    return {};
}

// Visit sets S missing an edge in increasing numeric order. Their extension
// mask A(S) is the union of edge complements containing S. For x below the
// least bit of S, S+x is a minimal cover iff x is outside A(S) but inside
// every A(S-i). Skip S when some i has no private edge, i.e. equally
// many edges miss S as miss S-i. No superset can repair that failure.
// This property is hereditary, so missing predecessors also imply a skip.
// This counts every minimal cover exactly once (remove its least bit).
struct Search {
    struct Entry { Mask set, extend; size_t missed; };
    std::vector<Entry> table;
    uint64_t models = 0;
    Budget &budget;
    Projection *projection;

    bool visit(Mask s, Mask lower, const std::vector<Mask> &live) {
        if (table.size() == (1ULL << 23) || // 192 MiB at 24 bytes each
            !budget.pay(1 + live.size())) return false;
        Mask extend = 0;
        for (auto m : live) extend |= m;
        Mask hits = lower & ~extend;
        for (Mask t = s; t; t &= t - 1) {
            if (!budget.pay(std::bit_width(table.size()))) return false;
            auto prev = s ^ (t & -t);
            auto it = std::lower_bound(table.begin(), table.end(), prev,
                [](Entry e, Mask key) { return e.set < key; });
            if (it == table.end() || it->set != prev || it->missed == live.size()) return true;
            hits &= it->extend;
        }
        models += std::popcount(hits);
        if (projection) for (Mask t = hits; t; t &= t - 1)
            if (!projection->record(s | (t & -t), budget)) return false;
        table.push_back({s, extend, live.size()});
        std::vector<Mask> next;
        for (Mask t = lower & extend; t; t &= t - 1) {
            auto bit = t & -t;
            if (!budget.pay(live.size())) return false;
            next.clear();
            for (auto m : live) if (m & bit) next.push_back(m);
            if (!visit(s | bit, bit - 1, next)) return false;
        }
        return true;
    }
};

template<class Rows>
std::optional<uint64_t> count(unsigned n, const Rows &rows, Budget &budget,
        Projection *projection = nullptr, const std::vector<uint32_t> &show = {},
        std::vector<Variable> *decoded = nullptr) try {
    std::vector<Mask> complements;
    Mask all = 0;
    std::vector<Variable> vars;
    if (!decode(n, rows, complements, all, budget, vars)) return {};
    if (projection) {
        if (!projection->tests.empty() || !projection->seen.empty()) return {};
        if (show.size() > n || !budget.pay(show.size() * (1 + std::bit_width(show.size())))) return {};
        for (auto i : show) {
            if (i >= n) return {};
            auto &v = vars[i];
            projection->tests.push_back({i, v.bit ? v.bit : v.gate[0], bool(v.bit)});
        }
        std::sort(projection->tests.begin(), projection->tests.end(),
                  [](auto a, auto b) { return a.var < b.var; });
    }
    Search search{{}, 0, budget, projection};
    if (!search.visit(0, all, complements)) return {};
    if (decoded) *decoded = std::move(vars);
    return projection ? projection->seen.size() : search.models;
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::transversal
