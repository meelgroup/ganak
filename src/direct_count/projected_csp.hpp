// SPDX-License-Identifier: MIT
#pragma once
#include "root_count.hpp"
#include "domain.hpp"
#include "finite_domain/color_projection.hpp"
#include <map>

namespace GanakInt::root::projected_csp {
// A clause of width 4 or 6 is an edge between two bit vectors.
// Identical incidence in these clauses proposes a grouping only.
// Reconstruct the relation from every clause, including unary restrictions.
inline bool decode(const ArjunNS::SimplifiedCNF &f, Search &s, circuit::Clauses *groups = nullptr) {
    const auto &cs = f.get_clauses();
    const unsigned n = f.nVars();
    if (!n || n > 768 || cs.size() > 20000 || cs.size() < n) return false;
    unsigned width = 0;
    std::vector<std::vector<unsigned>> incidence(n);
    for (unsigned j = 0; j < cs.size(); ++j) {
        const auto &c = cs[j];
        if (c.empty() || c.size() > 6) return false;
        if (c.size() <= 3) continue;
        if ((c.size() & 1) || (width && c.size() != width * 2)) return false;
        width = c.size() / 2;
        for (auto l : c) incidence[l.var()].push_back(j);
    }
    if (!width || n % width || n / width > 256) return false;
    std::map<std::vector<unsigned>,int> group;
    std::vector<int> vertex(n), bit(n), size(n);
    for (unsigned i = 0; i < n; ++i) {
        if (incidence[i].empty()) return false;
        const int u = group.emplace(incidence[i],int(group.size())).first->second;
        vertex[i] = u;
        bit[i] = size[u]++;
    }
    if (group.size() != n / width) return false;
    s.n = int(group.size());
    const unsigned values = 1u << width;
    for (int u = 0; u < s.n; ++u) {
        if (unsigned(size[u]) != width) return false;
        s.initial[u] = (1u << values) - 1;
    }
    auto ban = [&](int u, int v, unsigned a, unsigned b) {
        auto &edges = s.adj[u];
        auto it = std::find_if(edges.begin(),edges.end(),[&](const Edge &e){return e.v == v;});
        if (it == edges.end()) {
            edges.emplace_back();
            it = edges.end()-1;
            it->v = v;
        }
        it->forbid[a] |= 1u << b;
    };
    for (const auto &c : cs) {
        const int u = vertex[c.front().var()];
        int v = -1;
        unsigned touched[2]{}, pattern[2]{};
        for (auto l : c) {
            int w = vertex[l.var()];
            if (w != u && v == -1) v = w;
            if (w != u && w != v) return false;
            const unsigned b = 1u << bit[l.var()];
            if (touched[w != u] & b) return false;
            touched[w != u] |= b;
            if (l.sign()) pattern[w != u] |= b;
        }
        if (v == -1) {
            for (unsigned a = 0; a < values; ++a)
                if ((a & touched[0]) == pattern[0]) s.initial[u] &= ~(1u << a);
        } else {
            if (touched[0] != values-1 || touched[1] != values-1) return false;
            ban(u,v,pattern[0],pattern[1]);
            ban(v,u,pattern[1],pattern[0]);
        }
    }
    // Require a partial matching in both directions. Each singleton
    // removes at most one label per neighbour, as in graph colouring.
    // The byte masks represent all eight labels of a three-bit code.
    for (int u = 0; u < s.n; ++u) {
        for (const auto &e : s.adj[u])
            for (auto m : e.forbid)
                if (m & (m-1)) return false;
    }
    for (auto i : f.get_sampl_vars()) s.show.emplace_back(vertex[i],bit[i]);
    if (groups) {
        groups->resize(s.n);
        for (unsigned i = 0; i < n; ++i) (*groups)[vertex[i]].push_back(int(i + 1));
    }
    return true;
}

inline std::optional<Answer> count(const ArjunNS::SimplifiedCNF &f, int mode, uint64_t work,
                                    const CounterConfiguration &conf, uint64_t *retry = nullptr,
                                    std::string *certificate = nullptr) try {
    const uint64_t reserve = retry ? *retry : 0;
    if (retry) *retry = 0;
    const auto &show = f.get_sampl_vars();
    // The fallback deduplicates images as single uint64_t keys. The
    // color orbit counter handles wider images in a multiword array.
    if (show.empty() || show.size() > 64 || show.size() >= f.nVars()) return {};
    Search s;
    circuit::Clauses groups;
    if (!decode(f, s, certificate ? &groups : nullptr)) return {};
    std::vector<std::array<mpq_class,2>> price(show.size(),{1,1});
    for (const auto &[v,w] : f.get_weights()) {
        auto *pos = dynamic_cast<const ArjunNS::FMpq *>(w.pos.get());
        auto *neg = dynamic_cast<const ArjunNS::FMpq *>(w.neg.get());
        if (mode != 1 || !pos || !neg) return {};
        auto it = std::find(show.begin(),show.end(),v);
        if (it == show.end()) {
            if (pos->val != 1 || neg->val != 1) return {};
        } else price[show.end()-it-1] = {neg->val,pos->val};
    }
    if (!s.run(work, conf.seed & 1, reserve)) {
        if (retry) *retry = s.retry;
        verb_print(2, "[projected CSP] declined " << s.reason << " nodes " << s.nodes
                                                    << " | work " << s.used);
        return {};
    }
    auto total = f.get_multiplier_weight()->dup();
    if (mode == 0) {
        *total *= ArjunNS::FMpz(mpz_class(s.seen.size()));
    } else {
        mpq_class mass = 0;
        for (auto code : s.seen) {
            mpq_class term = 1;
            for (const auto &pair : price) {
                term *= pair[code & 1];
                code >>= 1;
            }
            mass += term;
        }
        *total *= ArjunNS::FMpq(mass);
    }
    verb_print(1, "[projected CSP] nodes " << s.nodes << " conflicts " << s.conflicts
                                           << " projections " << s.seen.size() << " | work " << s.used);
    // Non-colouring CSPs use the checker's single-word domain index.
    if (certificate && groups.size() <= 64)
        *certificate = finite_domain::color_projection::bit_certificate(groups);
    return Answer{std::move(total), !s.seen.empty()};
} catch (const std::bad_alloc &) {
    return {};
}
}
