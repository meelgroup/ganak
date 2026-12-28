// SPDX-License-Identifier: MIT
#pragma once

#include "circuit/bdd.hpp"
#include <deque>

namespace GanakInt::queued_projection {

// Work directly on the caller's rows. Decode maps a literal to signed,
// one-based DIMACS numbering. The raw rows and projection remain unchanged.
template<class Rows, class Decode>
std::optional<mpz_class> count(int n, const Rows &rows, const circuit::Clause &show,
                               Decode decode, circuit::Budget &work, std::string &detail) {
    using namespace circuit;
    using Ref = Bdd::Ref;
    constexpr Ref unknown = UINT32_MAX;
    auto decline = [&](const char *why) -> std::optional<mpz_class> {
        detail = why;
        return {};
    };
    if (n <= 0 || n > 200000 || rows.size() > 2000000 || show.empty() || show.size() > 384)
        return decline("input size");

    // Look for a possible first forced bit before allocating an incidence
    // graph or a BDD. A clause with just one hidden literal can force it.
    // Units suffice. For other clauses require candidates of both signs.
    // This filter only declines, never certifies a count.
    work.charge(n + show.size());
    std::vector<uint8_t> flags(n+1);
    for (int v : show) {
        if (v <= 0 || v > n || flags[v]) return decline("invalid projection");
        flags[v] = 4;
    }
    bool candidate = false;
    size_t literals = 0;
    for (const auto &row : rows) {
        work.charge(1);
        if (row.size() > 8000000 - literals) return decline("literal limit");
        literals += row.size();
        if (candidate) continue;
        work.charge(row.size());
        int last = 0;
        for (auto lit : row) {
            int x = decode(lit);
            if (flags[var_of(x)] == 4) continue;
            if (last) { last = 0; break; }
            last = x;
        }
        if (!last) continue;
        auto &mask = flags[var_of(last)];
        mask |= last < 0 ? 1 : 2;
        candidate = row.size() == 1 || mask == 3;
    }
    if (!candidate) return decline("no first-round candidate");

    work.charge(n + rows.size() + literals);
    constexpr unsigned max_bits = 23;
    Bdd bdd(show.size(), 1u << max_bits, work);
    std::vector<Ref> value(n+1, unknown), forced(2*n+1);
    // Reading separated operands for equality can require 2^width
    // distinct states at the midpoint. Interleave corresponding bits
    // if those states alone would exceed the node allowance.
    const bool paired = show.size() % 2 == 0 && show.size() / 2 > max_bits;
    for (unsigned i = 0; i < show.size(); ++i) {
        int v = show[paired ? (i % 2) * (show.size()/2) + i/2 : i];
        value[v] = bdd.variable(i);
    }

    std::vector<Clause> occ(n+1);
    std::vector<unsigned> pending(rows.size());
    std::deque<int> queue;
    for (int i = 0; i < int(rows.size()); ++i) {
        for (auto lit : rows[i]) {
            int v = var_of(decode(lit));
            if (value[v] == unknown) {
                occ[v].push_back(i);
                ++pending[i];
            }
        }
        if (pending[i] == 1) queue.push_back(i);
    }

    // Each row enters the queue only at one remaining unknown. For every
    // feasible projection, falsifying its known disjunction forces the
    // last literal. Once both signs together cover all projections, the
    // variable equals the positive forcing function on every model.
    while (!queue.empty()) {
        int i = queue.front();
        queue.pop_front();
        if (pending[i] != 1) continue;
        work.charge(1 + rows[i].size());
        int last = 0;
        Ref need = 1;
        for (auto lit : rows[i]) {
            int x = decode(lit);
            Ref a = value[var_of(x)];
            if (a == unknown) last = x;
            else need = bdd.land(need, x > 0 ? bdd.lnot(a) : a);
        }
        int v = var_of(last);
        forced[n+last] = bdd.lor(forced[n+last], need);
        Ref covered = bdd.lor(forced[n+v], forced[n-v]);
        if (bdd.over()) return decline("BDD limit during forcing");
        if (covered != 1) continue;
        value[v] = forced[n+v];
        work.charge(occ[v].size());
        for (int j : occ[v])
            if (--pending[j] == 1) queue.push_back(j);
    }

    // The overlap of opposite forces is infeasible. Test every original
    // clause on the common witness to reject overlaps and any other
    // violated constraints. Unused hidden variables need no expression.
    work.charge(rows.size() + literals);
    Ref valid = 1;
    for (const auto &row : rows) {
        Ref ok = 0;
        for (auto lit : row) {
            int x = decode(lit);
            Ref a = value[var_of(x)];
            if (a == unknown) return decline("incomplete forcing");
            ok = bdd.lor(ok, x > 0 ? a : bdd.lnot(a));
        }
        valid = bdd.land(valid, ok);
        if (bdd.over()) return decline("BDD limit checking witness");
    }
    work.charge(bdd.size());
    detail = "nodes " + std::to_string(bdd.size());
    return bdd.count(valid);
}

} // namespace GanakInt::queued_projection
