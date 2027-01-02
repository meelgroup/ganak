// SPDX-License-Identifier: MIT
#include "sweep.hpp"
#include "bdd.hpp"
#include "binary_clauses.hpp"
#include "simplify.hpp"

#include <algorithm>
#include <utility>

namespace GanakInt::circuit {
namespace {
using std::vector;
using Ref = Bdd::Ref;
struct Decline {};

// Select a hidden cut whose two polarities each imply many literals.
// This is just an order heuristic. Split the real CNF on the cut.
int choose(unsigned n, const Clauses &rows, const Projection &visible, Budget &budget) {
    const int m = int(n);
    vector<vector<int>> edges(2 * n + 1);
    for (const auto &row : rows)
        if (row.size() == 2) {
            edges[m - row[0]].push_back(row[1]);
            edges[m - row[1]].push_back(row[0]);
        }
    vector<int> seen(2 * n + 1), q;
    auto reach = [&](int lit) {
        q.assign(1, lit);
        seen[m + lit] = lit;
        for (size_t i = 0; i < q.size(); ++i) {
            const auto &next = edges[m + q[i]];
            budget.charge(1 + next.size());
            for (int l : next)
                if (seen[m + l] != lit) {
                    seen[m + l] = lit;
                    q.push_back(l);
                }
        }
        return q.size();
    };
    int cut = 0;
    size_t best = 0;
    for (int v = 1; v <= m; ++v) {
        if (visible[v] || edges[m + v].empty() || edges[m - v].empty()) continue;
        const size_t a = reach(v), b = reach(-v);
        const size_t score = std::min(a, b);
        if (score > best) {
            best = score;
            cut = v;
        }
    }
    return best >= std::max(3u, n / 32) ? cut : 0;
}

// Order along the short-clause core. AND trees collecting conditions
// from distant sites would create shortcuts. Temporarily omit those
// gates, then place each near the last of its inputs. Keep all clauses.
vector<int> plan(unsigned n, const Clauses &rows, const Projection &visible, Budget &budget) {
    budget.charge(32 * n + 3 * rows.size());
    BinaryClauses pairs;
    vector<vector<int>> gates(n + 1), edges(n + 1);
    for (const auto &row : rows)
        if (row.size() == 2) pairs.emplace(pair_key(row[0], row[1]), 0);
    for (const auto &row : rows) {
        if (row.size() < 3) continue;
        budget.charge(row.size() * row.size() + 1);
        for (int l : row) {
            int v = var_of(l);
            if (visible[v] || !gates[v].empty()) continue;
            Clause args;
            vector<uint32_t> proof;
            if (prove_and(pairs, row, l, args, proof))
                for (int t : args) gates[v].push_back(var_of(t));
        }
    }
    for (const auto &row : rows) {
        if (std::any_of(row.begin(), row.end(), [&](int l) { return !gates[var_of(l)].empty(); })) continue;
        budget.charge(row.size() * row.size() + 1);
        for (int x : row)
            for (int y : row)
                if (x != y) edges[var_of(x)].push_back(var_of(y));
    }
    for (auto &xs : edges) {
        budget.charge(32 * xs.size());
        std::sort(xs.begin(), xs.end());
        xs.erase(std::unique(xs.begin(), xs.end()), xs.end());
    }
    for (auto &xs : edges)
        std::stable_sort(xs.begin(), xs.end(),
                         [&](int x, int y) { return edges[x].size() < edges[y].size(); });
    vector<int> order, q, seen(n + 1), distance(n + 1);
    vector<vector<int>> comps;
    int stamp = 0;
    auto bfs = [&](int start) {
        q.assign(1, start);
        distance[start] = 0;
        uint64_t score = 0;
        seen[start] = ++stamp;
        for (size_t i = 0; i < q.size(); ++i) {
            const auto &next = edges[q[i]];
            budget.charge(1 + next.size());
            for (int v : next)
                if (seen[v] != stamp) {
                    seen[v] = stamp;
                    distance[v] = 1 + distance[q[i]];
                    score += distance[v];
                    q.push_back(v);
                }
        }
        return score;
    };
    auto end = [&]() {
        int v = q.back();
        for (auto it = q.rbegin(); it != q.rend() && distance[*it] == distance[v]; ++it)
            if (edges[*it].size() < edges[v].size() ||
                (edges[*it].size() == edges[v].size() && visible[*it] && !visible[v]))
                v = *it;
        return v;
    };
    // Give each component two sweeps from opposite peripheral
    // vertices. Prefer a narrow start by maximizing summed distances.
    for (int x = 1; x <= int(n); ++x) {
        if (seen[x] || !gates[x].empty()) continue;
        if (edges[x].empty()) {
            order.push_back(x);
            continue;
        }
        bfs(x);
        auto first = bfs(end());
        auto other = q;
        auto last = bfs(end());
        if (last < first) q.swap(other);
        comps.push_back(q);
    }
    std::stable_sort(comps.begin(), comps.end(),
                     [](const auto &a, const auto &b) { return a.size() > b.size(); });
    if (n > 96 && (comps.empty() || comps.front().size() < n / 8)) throw Decline{};
    for (const auto &part : comps) order.insert(order.end(), part.begin(), part.end());
    vector<int> pos(n + 1, -1);
    for (unsigned i = 0; i < order.size(); ++i) pos[order[i]] = int(i);
    // Estimate the peak number of core vertices adjacent to future
    // vertices. A wide frontier makes this retry unattractive.
    vector<int> width(n + 1);
    for (int v : order) {
        int last = pos[v];
        for (int x : edges[v]) last = std::max(last, pos[x]);
        ++width[pos[v]];
        --width[last];
    }
    int open = 0;
    for (int delta : width) {
        open += delta;
        if (open > 24) throw Decline{};
    }
    auto place = [&](auto &self, int v) -> int {
        if (pos[v] < 0) {
            // Mark before visiting inputs so cycles are ordered late.
            pos[v] = int(n);
            int last = 0;
            for (int x : gates[v]) last = std::max(last, self(self, x));
            pos[v] = last;
            order.push_back(v);
        }
        return pos[v];
    };
    for (int v = 1; v <= int(n); ++v) place(place, v);
    std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return pos[x] < pos[y]; });
    return order;
}

// Both sides of a hidden cut can admit the same visible tuple.
// Translate each projected relation to a common BDD before union.
struct ProjectedUnion {
    unsigned n;
    const Projection &visible;
    Budget &budget;
    Bdd result;
    vector<int> rank;
    size_t nodes = 0;
    ProjectedUnion(unsigned variables, const Projection &mask, Budget &b)
        : n(variables), visible(mask), budget(b),
          result(unsigned(std::count_if(visible.begin(), visible.end(), [](auto v) { return v != 0; })),
                 2'000'000, b, 1 << 20) {}

    Ref branch(Clauses &rows) {
        auto order = plan(n, rows, visible, budget);
        vector<int> level(n + 1), bits;
        unsigned hidden = 0;
        for (int x : order)
            if (visible[x])
                bits.push_back(x);
            else
                level[x] = int(hidden++);
        // Eliminate hidden variables in sweep order. New visible
        // variables precede old ones so the BDD can reuse the suffix.
        std::reverse(bits.begin(), bits.end());
        if (rank.empty()) {
            rank.resize(n + 1);
            for (unsigned i = 0; i < bits.size(); ++i) rank[bits[i]] = int(i);
        }
        for (unsigned i = 0; i < bits.size(); ++i) level[bits[i]] = int(i + hidden);
        Bdd b(n, 4'000'000, budget, 1 << 20);
        vector<vector<Ref>> buckets(hidden + 1);
        auto add = [&](Ref f) {
            if (b.over()) throw Decline{};
            if (f != Bdd::True) buckets[std::min(b.level(f), hidden)].push_back(f);
        };
        for (auto &row : rows) {
            budget.charge(1 + row.size() * row.size());
            std::sort(row.begin(), row.end(),
                      [&](int a, int r) { return level[var_of(a)] > level[var_of(r)]; });
            Ref f = 0;
            for (int l : row) {
                auto x = b.variable(level[var_of(l)]);
                f = l > 0 ? b.ite(x, 1, f) : b.ite(x, f, 1);
            }
            add(f);
        }
        // Bucket i contains exactly the factors with least level i
        // (the last bucket holds all visible-only factors). Once all
        // factors in i have been joined, nothing else mentions i.
        Ref f = 1;
        for (unsigned i = 0; i <= hidden; ++i) {
            auto &bucket = buckets[i];
            budget.charge(1 + 16 * bucket.size());
            std::sort(bucket.begin(), bucket.end());
            f = 1;
            for (auto g : bucket) f = b.land(f, g);
            if (b.over()) throw Decline{};
            if (i < hidden) {
                if (b.level(f) == i) f = b.lor(b.low(f), b.high(f));
                add(f);
            }
        }
        nodes += b.size();
        budget.charge(b.size());
        vector<Ref> memo(b.size(), UINT32_MAX);
        auto lift = [&](auto &self, Ref node) -> Ref {
            if (node <= 1) return node;
            if (memo[node] == UINT32_MAX) {
                if (b.level(node) < hidden) throw Decline{};
                Ref lo = self(self, b.low(node)), hi = self(self, b.high(node));
                memo[node] = result.ite(result.variable(rank[bits[b.level(node) - hidden]]), hi, lo);
                if (result.over()) throw Decline{};
            }
            return memo[node];
        };
        return lift(lift, f);
    }
};
} // namespace

std::optional<mpz_class> count_projection_sweep(unsigned n, const Clauses &rows, const Projection &visible,
                                                Budget &budget, std::string &detail) {
    if (!n || n > 8192 || rows.size() > 32768 || visible.size() != n + 1 || visible[0]) return {};
    budget.charge(n + rows.size());
    if (std::none_of(visible.begin(), visible.end(), [](auto v) { return v != 0; })) return {};
    for (const auto &row : rows) {
        if (row.size() > 24) return {};
        budget.charge(row.size());
        for (int x : row)
            if (!x || x < -int(n) || x > int(n)) return {};
    }
    auto reduced = simplify_preserving_projection(n, rows, visible, budget);
    if (reduced.unsatisfiable) return mpz_class(0);
    int cut = choose(n, reduced.formula.clauses, visible, budget);
    if (!cut) return {};
    try {
        ProjectedUnion u(n, visible, budget);
        Ref r = 0;
        for (int x : {cut, -cut}) {
            budget.charge(n + reduced.formula.clauses.size());
            auto branch = reduced.formula.clauses;
            branch.push_back({x});
            auto child = simplify_preserving_projection(n, std::move(branch), visible, budget);
            if (child.unsatisfiable) continue;
            auto next = u.branch(child.formula.clauses);
            r = u.result.lor(r, next);
            if (u.result.over()) return {};
        }
        budget.charge(u.result.size());
        detail = "projected sweep, branch BDD nodes " + std::to_string(u.nodes) + ", union " +
                 std::to_string(u.result.size());
        return u.result.count(r);
    } catch (const Decline &) {
        return {};
    }
}

} // namespace GanakInt::circuit
