// SPDX-License-Identifier: MIT
#pragma once
#include "../circuit/formula.hpp"
#include <array>
#include <bit>
#include <map>
#include <unordered_map>

namespace GanakInt::labels::weighted_order {
using circuit::Budget;
using Mask = uint64_t;
inline Mask bit(unsigned i) { return Mask(1) << i; }

struct Price {
    unsigned var;
    const mpq_class *pos, *neg;
};
struct Result {
    mpq_class weight;
    bool satisfiable;
};

inline bool fits(unsigned n, size_t rows) {
    // At most two directed variables per pair on a 63-element order.
    return n >= 3 && n <= 63 * 62 && rows >= 2 && rows <= (1u << 20);
}

struct System {
    unsigned m = 0, q = 0;
    std::vector<unsigned> representative;
    std::vector<int> flip;
    struct Comparison {
        unsigned a = 0, b = 0;
        int sign = -1; // value of the literal sign encoding a before b
    };
    std::vector<Comparison> pairs;
    std::vector<Mask> predecessors;

    // Binary clauses must occur in complementary pairs. Each pair is
    // an equality or a disequality, e.g. opposite directed comparison
    // variables. Choose a representative and retain every price.
    template<class Rows>
    bool aliases(unsigned n, const Rows &rows, Budget &budget) {
        std::map<std::pair<unsigned,unsigned>,unsigned> flags;
        budget.charge(n);
        for (auto &row : rows) {
            budget.charge(row.size()+1);
            if (row.empty() || row.size() > 3) return false;
            for (auto l : row) if (l.var() >= n) return false;
            if (row.size() != 2) continue;
            auto a = row[0], b = row[1];
            if (a.var() == b.var()) return false;
            if (a.var() > b.var()) std::swap(a,b);
            budget.charge(1 + 2*std::bit_width(flags.size()));
            flags[{a.var(),b.var()}] |= 1u << (a.sign()*2 + b.sign());
        }
        std::vector<std::vector<std::pair<unsigned,int>>> graph(n);
        for (auto [edge, f] : flags) {
            if (f != 6 && f != 9) return false;
            auto [i,j] = edge;
            graph[i].emplace_back(j, f == 9);
            graph[j].emplace_back(i, f == 9);
        }
        representative.resize(n);
        flip.assign(n,-1);
        for (unsigned v = 0; v < n; ++v) if (flip[v] < 0) {
            flip[v] = 0;
            std::vector<unsigned> todo{v};
            while (!todo.empty()) {
                auto i = todo.back();
                todo.pop_back();
                representative[i] = m;
                for (auto [j,parity] : graph[i]) {
                    if (flip[j] < 0) {
                        flip[j] = parity ^ flip[i];
                        todo.push_back(j);
                    } else if (flip[j] != (parity ^ flip[i])) return false;
                }
            }
            ++m;
        }
        for (q = 3; q <= 63 && q*(q-1)/2 < m; ++q) {}
        return q <= 63 && q*(q-1)/2 == m && rows.size() >= q*(q-1)*(q-2)/3;
    }

    // One comparison per unordered pair. The two clauses on each
    // triangle forbid the two directed cycles. Recover endpoints from
    // triangle incidence, then check every sign pattern, not just counts.
    template<class Rows>
    bool decode(unsigned n, const Rows &rows, Budget &budget) {
        if (!fits(n,rows.size()) || !aliases(n,rows,budget)) return false;
        struct Entry { unsigned third; unsigned flags; };
        budget.charge(size_t(m)*m + 6*rows.size());
        std::vector<Entry> table(m*m, Entry{m,0});
        auto at = [&](unsigned a, unsigned b) -> Entry& { return table[a*m+b]; };
        for (auto &row : rows) if (row.size() == 3) {
            std::array<unsigned,3> var, signs;
            for (unsigned j = 0; j < 3; ++j) {
                unsigned v = row[j].var();
                var[j] = representative[v];
                signs[j] = row[j].sign() ^ flip[v];
            }
            for (unsigned i = 0; i < 3; ++i) for (unsigned j = 0; j < 3; ++j) if (i != j) {
                if (var[i] == var[j]) return false;
                unsigned k = 3-i-j;
                auto &e = at(var[i],var[j]);
                if (e.third != m && e.third != var[k]) return false;
                e.third = var[k];
                e.flags |= 1u << (4*signs[i] + 2*signs[j] + signs[k]);
            }
        }

        // Label edge zero as 01 and one incident triangle as 012.
        // On every other triangle 01k, the edge sharing a triangle
        // with 02 must be 0k. That identifies all remaining edges ij.
        std::vector<std::vector<unsigned>> edge(q,std::vector<unsigned>(q,m));
        edge[0][1] = 0;
        unsigned next = 2;
        for (unsigned i = 1; i < m; ++i) {
            unsigned j = at(0,i).third;
            if (j == m || i > j) continue;
            if (next == q) return false;
            bool swap = next > 2 && at(edge[0][2],i).third == m;
            edge[0][next] = swap ? j : i;
            edge[1][next] = swap ? i : j;
            ++next;
        }
        if (next != q) return false;
        pairs.resize(m);
        for (unsigned i = 0; i < q; ++i) for (unsigned j = i+1; j < q; ++j) {
            if (i > 1) edge[i][j] = at(edge[0][i],edge[0][j]).third;
            unsigned v = edge[i][j];
            if (v == m || pairs[v].b) return false;
            pairs[v].a = i;
            pairs[v].b = j;
        }
        // Every pair of comparisons must occur together iff their
        // endpoints overlap. This also excludes extra unrelated rows.
        for (unsigned i = 0; i < m; ++i) for (unsigned j = 0; j < i; ++j) {
            auto a = pairs[i], b = pairs[j];
            bool meet = a.a == b.a || a.a == b.b || a.b == b.a || a.b == b.b;
            if (meet != (at(i,j).third != m)) return false;
        }
        pairs[0].sign = 0; // the other choice reverses every order
        for (unsigned i = 0; i < q; ++i) for (unsigned j = i+1; j < q; ++j)
            for (unsigned k = j+1; k < q; ++k) {
                auto ab = edge[i][j], bc = edge[j][k], ac = edge[i][k];
                auto e = at(ab,bc);
                if (e.third != ac || pairs[ab].sign < 0) return false;
                unsigned p = std::countr_zero(e.flags);
                if (p >= 8 || e.flags != ((1u << p) | (1u << (p ^ 7)))) return false;
                // (!ab OR !bc OR ac) or its complement.
                p ^= 6;
                if (int(p >> 2) != pairs[ab].sign) p ^= 7;
                auto set = [&](unsigned v, int sign) {
                    if (pairs[v].sign >= 0 && pairs[v].sign != sign) return false;
                    pairs[v].sign = sign;
                    return true;
                };
                if (!set(bc,(p >> 1)&1) || !set(ac,p&1)) return false;
            }
        predecessors.resize(q);
        for (auto &row : rows) if (row.size() == 1) {
            auto l = row.front();
            auto [a,b,s] = pairs[representative[l.var()]];
            if ((l.sign() ^ flip[l.var()]) != s) std::swap(a,b);
            predecessors[b] |= bit(a);
        }
        return true;
    }

    // Append a minimal remaining point to an ideal. Charge every pair
    // once, when its later endpoint is appended. Clear denominators
    // globally, so inner-loop operations only use integers. Keeping even
    // zero-valued states distinguishes cancellation from infeasibility.
    std::optional<Result> sum(const std::vector<Price> &prices, Budget &budget) const {
        struct Factor { Mask earlier; mpz_class cost; uint64_t limbs; };
        std::vector<std::vector<Factor>> factors(q);
        uint64_t bits = q * std::bit_width(q) + 1; // upper bound on log2(q!)
        mpz_class denominator = 1;
        for (auto [v,pos,neg] : prices) {
            if (v >= representative.size()) return {};
            if (*pos == 1 && *neg == 1) continue;
            auto [a,b,s] = pairs[representative[v]];
            if (flip[v] ^ s) std::swap(pos,neg);
            uint64_t more = 0;
            for (auto r : {pos,neg}) {
                more += mpz_sizeinbase(r->get_num_mpz_t(),2);
                more += mpz_sizeinbase(r->get_den_mpz_t(),2);
            }
            if ((bits += more) > (1u << 16)) return {};
            uint64_t limbs = 1 + more/64;
            budget.charge(5 * limbs * (1 + bits/64));
            denominator *= pos->get_den() * neg->get_den();
            factors[b].push_back({bit(a),pos->get_num()*neg->get_den(),limbs});
            factors[a].push_back({bit(b),neg->get_num()*pos->get_den(),limbs});
        }
        const uint64_t limbs = 1 + bits/64;
        const size_t limit = (512ULL << 20) / (160 + 16 * limbs);
        std::unordered_map<Mask,mpz_class> layer, next;
        layer.emplace(0,1);
        const Mask all = bit(q)-1;
        for (unsigned step = 0; step < q; ++step) {
            next.clear();
            for (const auto &[seen,count] : layer) {
                budget.charge(q-step);
                for (Mask t = all ^ seen; t; t &= t-1) {
                    unsigned i = std::countr_zero(t);
                    if (predecessors[i] & ~seen) continue;
                    budget.charge(limbs*2 + 1 + factors[i].size());
                    mpz_class term = count;
                    for (const auto &f : factors[i]) if (seen & f.earlier) {
                        budget.charge(limbs * f.limbs);
                        term *= f.cost;
                    }
                    next[seen | bit(i)] += term;
                    if (next.size() + layer.size() > limit) return {};
                }
            }
            if (next.empty()) return Result{0,false};
            layer.swap(next);
        }
        mpq_class value(layer.at(all),denominator);
        value.canonicalize();
        return Result{std::move(value),true};
    }
};

template<class Rows>
std::optional<Result> count(unsigned n, const Rows &rows, const std::vector<Price> &prices, Budget &budget) try {
    System system;
    if (!system.decode(n,rows,budget)) return {};
    return system.sum(prices,budget);
} catch (const circuit::OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::labels::weighted_order
