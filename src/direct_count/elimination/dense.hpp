// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <bit>

namespace GanakInt::elimination {
namespace dense {

using IDs = std::vector<unsigned>;
struct Limit {};

// Plan a complete order before allocating any factors. Eliminate a
// variable whose neighborhood needs the fewest new edges to be a clique.
// Only the two endpoints and their common neighbors change fill scores
// after an insertion. Ties use degree, then the original variable index.
template <unsigned max_width = 19, uint64_t max_cells = 4'000'000>
inline IDs plan(const circuit::Formula &f, circuit::Budget &budget) {
    static_assert(max_width < 63);
    const unsigned n = f.n;
    const size_t pitch = n + 1;
    budget.charge(1 + pitch * pitch);
    std::vector<uint8_t> link(pitch * pitch);
    std::vector<IDs> graph(pitch);
    IDs rank(pitch);
    std::vector<int> fill(pitch, -1);
    auto edge = [&](unsigned x, unsigned y) {
        if (x == y || link[x * pitch + y]) return;
        link[x * pitch + y] = link[y * pitch + x] = 1;
        graph[x].push_back(y);
        graph[y].push_back(x);
    };
    for (const auto &row : f.clauses) {
        if (row.size() > max_width + 1) throw Limit{};
        budget.charge(1 + row.size() * row.size());
        for (size_t j = 0; j < row.size(); ++j) {
            int x = row[j];
            if (!x || x < -int(n) || x > int(n)) throw Limit{};
            for (size_t k = 0; k < j; ++k) edge(circuit::var_of(x), circuit::var_of(row[k]));
        }
    }

    uint64_t cells = 0;
    for (unsigned i = 1; i <= n; ++i) {
        unsigned x = 0;
        budget.charge(n);
        for (unsigned j = 1; j <= n; ++j) {
            const auto &adj = graph[j];
            if (rank[j] || adj.size() > max_width) continue;
            if (fill[j] < 0) {
                budget.charge(adj.size() * adj.size());
                fill[j] = 0;
                for (size_t a = 0; a < adj.size(); ++a)
                    for (size_t b = 0; b < a; ++b) fill[j] += !link[adj[a] * pitch + adj[b]];
            }
            if (!x || fill[j] < fill[x] || (fill[j] == fill[x] && adj.size() < graph[x].size())) x = j;
        }
        if (!x) throw Limit{};
        if constexpr (max_cells != 0)
            if ((cells += 1ULL << graph[x].size()) > max_cells) throw Limit{};
        rank[x] = i;
        const auto &adj = graph[x];
        budget.charge(adj.size() * adj.size());
        for (size_t j = 0; j < adj.size(); ++j) {
            unsigned y = adj[j];
            budget.charge(graph[y].size());
            std::erase(graph[y], x);
            fill[y] = -1;
            for (size_t k = 0; k < j; ++k) {
                unsigned z = adj[k];
                if (link[y * pitch + z]) continue;
                budget.charge(graph[y].size());
                for (unsigned v : graph[y])
                    if (link[v * pitch + z]) fill[v] = -1;
                edge(y, z);
            }
        }
    }
    return rank;
}

struct Factor {
    IDs vars;
    std::vector<mpz_class> cells;
    uint64_t words = 1;
};

// Bit zero of every factor refers to its first variable in the plan.
// Its bucket receives all factors mentioning this variable exactly once.
inline mpz_class evaluate(const circuit::Formula &f, const IDs &rank, circuit::Budget &budget) {
    std::vector<std::vector<Factor>> buckets(f.n + 1);
    // Allow a full n-bit count per live cell plus object and scratch space.
    const uint64_t limit = (240ULL << 20) / (56 + 8 * ((f.n + 64) / 64));
    uint64_t stored = 0;
    for (auto row : f.clauses) {
        if (row.empty()) return 0;
        std::sort(row.begin(), row.end(),
                  [&](int a, int b) { return rank[circuit::var_of(a)] < rank[circuit::var_of(b)]; });
        Factor in;
        unsigned bad = 0;
        for (int l : row) {
            unsigned v = rank[circuit::var_of(l)];
            if (!in.vars.empty() && in.vars.back() == v) throw Limit{};
            if (l < 0) bad |= 1u << in.vars.size();
            in.vars.push_back(v);
        }
        unsigned size = 1u << in.vars.size();
        if ((stored += size) > limit) throw Limit{};
        budget.charge(size);
        in.cells.assign(size, 1);
        in.cells[bad] = 0;
        buckets[in.vars.front()].push_back(std::move(in));
    }
    mpz_class answer = 1;
    IDs index, bit, vars, where(f.n + 1);
    std::vector<mpz_class> product;
    for (unsigned x = 1; x <= f.n; ++x) {
        auto &in = buckets[x];
        if (in.empty()) {
            answer <<= 1;
            continue;
        }
        vars.clear();
        for (auto &factor : in) vars.insert(vars.end(), factor.vars.begin(), factor.vars.end());
        budget.charge(vars.size() * (1 + std::bit_width(vars.size())));
        std::sort(vars.begin(), vars.end());
        vars.erase(std::unique(vars.begin(), vars.end()), vars.end());
        unsigned d = unsigned(vars.size());
        if (d > 20) throw Limit{};
        for (unsigned i = 0; i < d; ++i) where[vars[i]] = i;
        const unsigned size = 1u << d;
        if (stored + std::max<size_t>(size, product.size()) > limit) throw Limit{};
        if (size > product.size()) {
            std::vector<mpz_class>().swap(product);
            product.resize(size);
            index.resize(size);
        }
        bit.resize(d);
        uint64_t words = 1;
        bool first = true;
        for (auto &factor : in) {
            budget.charge(size * (1 + words * factor.words));
            std::fill(bit.begin(), bit.end(), 0);
            for (unsigned j = 0; j < factor.vars.size(); ++j) bit[where[factor.vars[j]]] = 1u << j;
            for (unsigned a = 0; a < size; ++a) {
                if (a) index[a] = index[a & (a - 1)] | bit[std::countr_zero(a)];
                auto &w = factor.cells[index[a]];
                if (first)
                    product[a] = w;
                else if (product[a] != 0 && w != 1)
                    product[a] *= w;
            }
            words = first ? factor.words : words + factor.words;
            first = false;
            stored -= factor.cells.size();
            factor.cells.clear();
        }
        in.clear();
        budget.charge(size * words);
        if (stored + product.size() + size / 2 > limit) throw Limit{};
        Factor out;
        out.cells.resize(size / 2);
        bool any = false;
        for (unsigned a = 0; a < size / 2; ++a) {
            out.cells[a] = product[2 * a] + product[2 * a + 1];
            any |= bool(out.cells[a]);
            auto bits = mpz_sizeinbase(out.cells[a].get_mpz_t(), 2);
            out.words = std::max<uint64_t>(out.words, (bits + 63) / 64);
        }
        if (!any) return 0;
        if (d == 1) {
            answer *= out.cells[0];
            continue;
        }
        stored += size / 2;
        out.vars.assign(vars.begin() + 1, vars.end());
        buckets[vars[1]].push_back(std::move(out));
    }
    return answer;
}
} // namespace dense

// Normalized, ordinary unweighted CNF, with all variables counted.
// Budget exhaustion propagates to the enclosing route as usual.
inline std::optional<mpz_class> count_dense(const circuit::Formula &f, circuit::Budget &budget) {
    if (f.n > 2048 || f.clauses.size() > 20'000) return {};
    try {
        auto rank = dense::plan(f, budget);
        return dense::evaluate(f, rank, budget);
    } catch (const dense::Limit &) {
        return {};
    }
}
} // namespace GanakInt::elimination
