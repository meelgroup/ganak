// SPDX-License-Identifier: MIT

// Finds an order in which the variables can be summed out of small tables, and writes it as a proof line
// (rule `b`). lean/Certify/Tables.lean computes the tables itself.

#include "proof.hpp"

#include <set>
#include <tuple>

namespace GanakInt::elimination {
namespace {

using circuit::Budget;
using circuit::var_of;
using IDs = std::vector<unsigned>;

enum class Order { fill, degree, forward, backward };

// The same cuts as `cutAll` in lean/Certify/Tables.lean: the first cut-1 literals get a name.
circuit::Clauses cut_rows(const circuit::Clauses &rows, unsigned cut, unsigned &top) {
    circuit::Clauses out;
    for (const auto &row : rows) {
        if (!cut || row.size() <= cut) {
            out.push_back(row);
            continue;
        }
        size_t at = 0;
        int name = 0;
        while (row.size() - at + (name != 0) > cut) {
            circuit::Clause head;
            if (name) head.push_back(name);
            while (head.size() < cut - 1) head.push_back(row[at++]);
            name = int(++top);
            for (int lit : head) out.push_back({-lit, name});
            head.push_back(-name);
            out.push_back(std::move(head));
        }
        circuit::Clause tail{name};
        tail.insert(tail.end(), row.begin() + long(at), row.end());
        out.push_back(std::move(tail));
    }
    return out;
}

struct Graph {
    std::vector<IDs> adj; // ascending
    std::vector<bool> occurs;
    explicit Graph(unsigned top) : adj(top + 1), occurs(top + 1) {}

    bool linked(unsigned x, unsigned y) const { return std::binary_search(adj[x].begin(), adj[x].end(), y); }
    bool link(unsigned x, unsigned y) {
        auto put = [&](unsigned a, unsigned b) {
            auto it = std::lower_bound(adj[a].begin(), adj[a].end(), b);
            if (it != adj[a].end() && *it == b) return false;
            adj[a].insert(it, b);
            return true;
        };
        return x != y && put(x, y) && put(y, x);
    }
};

std::optional<TableProof> plan(Graph g, Order kind, unsigned max_width, uint64_t max_cells, Budget &budget) {
    using Score = std::tuple<unsigned, unsigned, unsigned>;
    const auto top = unsigned(g.adj.size() - 1);
    std::vector<Score> score(top + 1);
    std::set<Score> ready;
    TableProof out;

    auto rate = [&](unsigned x) {
        const auto &a = g.adj[x];
        if (kind == Order::forward) return Score{x, 0, x};
        if (kind == Order::backward) return Score{top - x, 0, x};
        if (kind == Order::degree) return Score{unsigned(a.size()), 0, x};
        budget.charge(a.size() * a.size());
        unsigned missing = 0;
        for (size_t i = 0; i < a.size(); ++i)
            for (size_t j = 0; j < i; ++j) missing += !g.linked(a[i], a[j]);
        return Score{missing, unsigned(a.size()), x};
    };
    auto update = [&](unsigned x) {
        budget.charge(1);
        ready.erase(score[x]);
        if (g.adj[x].size() <= max_width) ready.insert(score[x] = rate(x));
    };
    unsigned left = 0;
    for (unsigned x = 1; x <= top; ++x)
        if (g.occurs[x]) {
            ++left;
            update(x);
        }
    for (; left; --left) {
        if (ready.empty()) return std::nullopt;
        const unsigned x = std::get<2>(*ready.begin());
        ready.erase(ready.begin());
        const IDs near = std::move(g.adj[x]);
        g.adj[x].clear();
        out.order.push_back(x);
        out.width = std::max(out.width, unsigned(near.size()));
        if ((out.cells += 2ULL << near.size()) > max_cells) return std::nullopt;
        IDs changed = near;
        for (unsigned y : near) {
            budget.charge(1 + near.size());
            auto &a = g.adj[y];
            a.erase(std::lower_bound(a.begin(), a.end(), x));
        }
        for (unsigned y : near)
            for (unsigned z : near) {
                if (y >= z || !g.link(y, z) || kind != Order::fill) continue;
                const bool swap = g.adj[y].size() > g.adj[z].size();
                const auto &small = g.adj[swap ? z : y];
                budget.charge(small.size());
                for (unsigned w : small)
                    if (g.adj[w].size() <= max_width && g.linked(w, swap ? y : z)) changed.push_back(w);
            }
        std::sort(changed.begin(), changed.end());
        changed.erase(std::unique(changed.begin(), changed.end()), changed.end());
        for (unsigned y : changed) update(y);
    }
    return out;
}

} // namespace

std::string TableProof::line() const {
    std::string s = "b " + std::to_string(cut);
    for (unsigned x : order) s += ' ' + std::to_string(x);
    return s + " 0\n";
}

std::optional<TableProof> prove_tables(const IDs &vars, const circuit::Clauses &rows, Budget &budget,
                                       const TableLimits &limits) {
    const unsigned max_width = std::min(limits.width, 20u);
    unsigned top = 0;
    size_t longest = 0;
    for (unsigned x : vars) top = std::max(top, x);
    for (const auto &row : rows) longest = std::max(longest, row.size());

    std::optional<TableProof> best;
    uint64_t max_cells = limits.cells;
    try {
        for (unsigned cut : {0u, 6u, 3u}) {
            if (longest <= cut || (!cut && longest > max_width + 1)) continue;
            unsigned names = top;
            const auto parts = cut_rows(rows, cut, names);
            Graph g(names);
            for (const auto &row : parts) {
                budget.charge(1 + row.size() * row.size());
                for (int lit : row) {
                    const auto x = unsigned(var_of(lit));
                    g.occurs[x] = true;
                    for (int other : row) g.link(x, unsigned(var_of(other)));
                }
            }
            for (Order kind : {Order::fill, Order::degree, Order::forward, Order::backward}) {
                auto p = plan(g, kind, max_width, max_cells, budget);
                if (!p) continue;
                p->cut = cut;
                max_cells = p->cells - 1;
                best = std::move(p);
            }
        }
    } catch (const circuit::OutOfBudget &) {
        // The best so far is as good as any.
    }
    return best;
}

} // namespace GanakInt::elimination
