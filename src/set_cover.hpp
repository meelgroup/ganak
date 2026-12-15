// Exact count of a whole, ordinary (unweighted, unprojected) CNF that encodes
// a set-valued labelling: rows u with a nonempty eligible label set E(u),
// cells x(u,j), clauses OR_{j in E(u)} x(u,j), and for each conflict edge uv
// and every label j, (-x(u,j) | -x(v,j)). Cells outside E(u) stay free.
// Petri-net allocation CNFs (MC 2023/2024 Track 1) have this shape.
//
// Recognition (set_cover_decode.hpp) reads only the clauses: no names, order
// or signs are assumed, and every accepted layout is verified clause by
// clause. Counting tries, per connected block: the anchored symbolic counter
// (set_cover_count.hpp), the residual inclusion-exclusion engine
// (set_cover_residual.hpp, q <= 8), and the nested-eligibility transfer
// (set_cover_transfer.hpp). Unrecognized input or any work limit returns
// nullopt, so the caller falls back to normal counting.
#pragma once
#include "set_cover_count.hpp"
#include "set_cover_decode.hpp"
#include "set_cover_residual.hpp"
#include "set_cover_transfer.hpp"
#include <new>
#include <string>

namespace GanakInt::setcover {
struct Report {
    std::string layout, method;
    int rows = 0, labels = 0;
    size_t folded = 0;
    uint64_t terms = 0;
};

// One connected block; nullopt if every engine declines.
inline std::optional<mpz_class> count_block(const Problem &p, Report &r) {
    try {
        Budget b;
        auto z = solve(p, b);
        r.method = "anchor";
        r.terms += b.terms;
        return z;
    } catch (const Decline &) {
    }
#ifdef GANAK_SET_COVER_RESIDUAL
    if (p.n <= 64 && p.q >= 2 && p.q <= 8) {
        try {
            Budget b;
            b.left = 300000000;
            auto z = residual::solve(p, b);
            r.method = "residual";
            r.terms += b.terms;
            return z;
        } catch (const Decline &) {
        }
    }
#endif
    auto z = transfer(p);
    if (z)
        r.method = "transfer";
    return z;
}

// Connected blocks share no variables, so their counts multiply, and each
// block may use its own label order.
inline std::optional<mpz_class> count_problem(const Problem &p, Report &r) {
    std::vector<int> local(p.n, -1);
    mpz_class result = 1;
    bool split = false;
    for (int root = 0; root < p.n; ++root) {
        if (local[root] >= 0)
            continue;
        std::vector<int> rows{root};
        local[root] = 0;
        for (size_t i = 0; i < rows.size(); ++i)
            for (int v : p.adj[rows[i]])
                if (local[v] < 0) {
                    local[v] = int(rows.size());
                    rows.push_back(v);
                }
        if (int(rows.size()) == p.n)
            return count_block(p, r);
        split = true;
        // An isolated row: all 2^q choices minus those missing E(u).
        if (rows.size() == 1) {
            result *= pow2(p.q) - pow2(p.q - std::popcount(p.eligible[root]));
            continue;
        }
        Problem block;
        block.n = int(rows.size());
        block.q = p.q;
        for (int v : rows) {
            block.eligible.push_back(p.eligible[v]);
            auto &nb = block.adj.emplace_back();
            for (int u : p.adj[v])
                nb.push_back(local[u]);
        }
        auto z = count_block(block, r);
        if (!z)
            return {};
        result *= *z;
    }
    if (split)
        r.method = "components(" + r.method + ")";
    return result;
}

// clauses: any range of clauses whose literals have var() (0-based) and
// sign() (true = negated), e.g. CMSat::Lit.
template <class Clauses> std::optional<mpz_class> try_count(uint32_t nv, const Clauses &clauses, Report &r) {
    r = {};
    if (!nv || nv > 65536 || clauses.empty() || clauses.size() > 1000000)
        return {};
    try {
        Matrix ints;
        ints.reserve(clauses.size());
        size_t lits = 0;
        for (const auto &c : clauses) {
            if (c.empty() || c.size() > 65 || (lits += c.size()) > 2100000 || ints.size() >= 1000000)
                return {};
            auto &row = ints.emplace_back();
            row.reserve(c.size());
            for (const auto &l : c) {
                if (l.var() >= nv)
                    return {};
                row.push_back((l.sign() ? -1 : 1) * int(l.var() + 1));
            }
        }
        auto d = recognize_with_gates(nv, std::move(ints));
        if (!d)
            return {};
        r.layout = d->layout;
        r.rows = d->p.n;
        r.labels = d->p.q;
        r.folded = d->folded;
        return count_problem(d->p, r);
    } catch (const Decline &) {
    } catch (const std::bad_alloc &) {
    }
    return {};
}
} // namespace GanakInt::setcover
