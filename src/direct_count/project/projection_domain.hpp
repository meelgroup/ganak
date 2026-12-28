// SPDX-License-Identifier: MIT
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <map>
#include <new>
#include <optional>
#include <utility>
#include <vector>

namespace GanakInt::domain {

// Every model has lo <= HammingDistance(show, center) <= hi.
// The caller still checks each candidate against the full formula.
struct Ball {
    std::vector<uint8_t> center;
    unsigned lo, hi;
    uint64_t work;
};

namespace detail {

struct Decline {};
struct Budget {
    uint64_t left;
    void charge(uint64_t amount = 1) {
        if (amount > left)
            throw Decline{};
        left -= amount;
    }
};

// A BDD represents a sufficient condition for conflict. Its inputs are
// either the disagreement bits or their complements. Terminals 0 and 1
// sort after all real variables.
struct Bdd {
    struct Node {
        int variable, low, high;
    };
    using Key = std::array<int, 3>;
    Budget &budget;
    int width;
    std::vector<Node> nodes;
    std::map<Key, int> unique, cache;

    Bdd(Budget &work, int inputs) : budget(work), width(inputs), nodes(2, Node{inputs, 0, 0}) {}
    int make(int variable, int low, int high) {
        if (low == high)
            return low;
        budget.charge(8);
        if (nodes.size() >= 250'000)
            throw Decline{};
        auto [it, inserted] = unique.emplace(Key{variable, low, high}, static_cast<int>(nodes.size()));
        if (inserted)
            nodes.push_back({variable, low, high});
        return it->second;
    }
    int apply(bool either, int a, int b) {
        budget.charge();
        if (a > b)
            std::swap(a, b);
        if (a == b)
            return a;
        if (!a)
            return either ? b : 0;
        if (a == 1)
            return either ? 1 : b;
        const Key key{either, a, b};
        if (auto it = cache.find(key); it != cache.end())
            return it->second;
        if (cache.size() >= 500'000)
            throw Decline{};
        // Recursion can grow nodes, so take copies.
        const Node x = nodes[a], y = nodes[b];
        const int v = std::min(x.variable, y.variable);
        const int low = apply(either, x.variable == v ? x.low : a, y.variable == v ? y.low : b);
        const int high = apply(either, x.variable == v ? x.high : a, y.variable == v ? y.high : b);
        const int result = make(v, low, high);
        cache.emplace(key, result);
        return result;
    }

    // Children precede their parents. Count the minimum zeros on a path
    // to false. Variables skipped along that path can all be set to one.
    int upper_bound(int conflict) const {
        budget.charge(nodes.size());
        std::vector<int> zeros{0, width + 1}; // false and true terminals
        zeros.reserve(nodes.size());
        for (size_t i = 2; i < nodes.size(); ++i)
            zeros.push_back(std::min(1 + zeros[nodes[i].low], zeros[nodes[i].high]));
        return width - zeros[conflict];
    }
};

using Rows = std::vector<std::vector<int>>;
struct Component {
    int variables;
    Rows rows;
};

// In local coordinates 1..n are alias bits. Negating the whole vocabulary
// gives the dual Horn proof. Each usable clause has the form body -> head.
// A head of zero means that the entire body implies a conflict.
inline int horn_bound(const Component &part, int n, int sign, Budget &budget) {
    std::vector<Rows> definitions(part.variables + 1);
    for (const auto &row : part.rows) {
        budget.charge(1 + row.size());
        int head = 0;
        std::vector<int> body;
        for (int lit : row) {
            if (lit * sign < 0)
                body.push_back(std::abs(lit));
            else if (!head)
                head = std::abs(lit);
            else {
                head = -1;
                break;
            }
        }
        // Ignore non-Horn clauses and implications into the input bits.
        if (head == 0 || head > n)
            definitions[head].push_back(std::move(body));
    }

    Bdd bdd(budget, n);
    std::vector<int> forced(part.variables + 1, -1);
    for (int i = 1; i <= n; ++i)
        forced[i] = bdd.make(i - 1, 0, 1);
    auto derive = [&](auto &&self, int v, unsigned depth) -> int {
        if (depth > 1024)
            throw Decline{};
        if (forced[v] >= 0)
            return forced[v];
        // Ignore circular justifications. Missing a derivation can only
        // enlarge the set of candidates that the caller must check.
        forced[v] = 0;
        int result = 0;
        for (const auto &body : definitions[v]) {
            int conjunction = 1;
            for (int input : body) {
                conjunction = bdd.apply(false, conjunction, self(self, input, depth + 1));
                if (!conjunction)
                    break;
            }
            result = bdd.apply(true, result, conjunction);
        }
        return forced[v] = result;
    };
    return bdd.upper_bound(derive(derive, 0, 0));
}

// A pair of complementary binary clauses after substituting units proves
// d = p or d = !p. Choose center[p] so d means "p differs from center[p]".
// The signed position is one-based. Original variable indices are zero-based.
struct Aliases {
    std::vector<unsigned> variables;
    std::vector<uint8_t> center;
};
template <class Clauses>
Aliases find_aliases(const Clauses &clauses, const std::vector<int> &position, int width, Budget &budget) {
    std::vector<int8_t> fixed(position.size());
    for (const auto &c : clauses)
        if (c.size() == 1)
            fixed[c.front().var()] = c.front().sign() ? -1 : 1;
    // For each (alias variable, signed position) record which polarities
    // of the alias have occurred. A single implication never suffices.
    std::map<std::pair<unsigned, int>, unsigned> implications;
    for (const auto &c : clauses) {
        if (c.size() < 2 || c.size() > 3)
            continue;
        budget.charge(c.size());
        int shown = 0, hidden = 0;
        bool usable = true;
        for (auto lit : c) {
            const unsigned v = lit.var();
            const int sign = lit.sign() ? -1 : 1;
            if (fixed[v]) {
                if (fixed[v] == sign)
                    usable = false;
            } else if (position[v]) {
                if (shown)
                    usable = false;
                shown = sign * position[v];
            } else {
                if (hidden)
                    usable = false;
                hidden = sign * static_cast<int>(v + 1);
            }
        }
        if (!usable || !shown || !hidden)
            continue;
        if (implications.size() >= 65'536)
            throw Decline{};
        const int equivalent = hidden < 0 ? shown : -shown;
        implications[{std::abs(hidden) - 1, equivalent}] |= hidden < 0 ? 2 : 1;
    }
    Aliases result;
    const auto absent = static_cast<unsigned>(position.size());
    result.variables.assign(width, absent);
    result.center.resize(width);
    for (const auto &[key, mask] : implications) {
        if (mask != 3)
            continue;
        const auto [v, equivalent] = key;
        const int index = std::abs(equivalent) - 1;
        if (result.variables[index] != absent)
            throw Decline{};
        result.variables[index] = v;
        result.center[index] = equivalent < 0;
    }
    if (std::find(result.variables.begin(), result.variables.end(), absent) != result.variables.end())
        throw Decline{};
    return result;
}

class Components {
    std::vector<int> parent; // negative size at a root
  public:
    explicit Components(size_t n) : parent(n, -1) {}
    int root(int v) {
        while (parent[v] >= 0) {
            if (parent[parent[v]] >= 0)
                parent[v] = parent[parent[v]];
            v = parent[v];
        }
        return v;
    }
    void join(int a, int b) {
        a = root(a);
        b = root(b);
        if (a == b)
            return;
        if (parent[a] > parent[b])
            std::swap(a, b);
        parent[a] += parent[b];
        parent[b] = a;
    }
    int size(int root) const { return -parent[root]; }
};

// Remove clauses mentioning the projection before finding components.
// This separates a small constraint on the aliases from large circuits
// on the same inputs. Taking a subset of clauses preserves necessity.
template <class Clauses>
Component isolate(const Clauses &clauses, const std::vector<unsigned> &aliases, std::vector<int> &position,
                  Budget &budget) {
    Components sets(position.size());
    for (const auto &c : clauses) {
        if (c.size() < 2)
            continue;
        budget.charge(2ULL * c.size());
        if (std::any_of(c.begin(), c.end(), [&](auto l) { return position[l.var()] != 0; }))
            continue;
        for (size_t i = 1; i < c.size(); ++i)
            sets.join(c.front().var(), c[i].var());
    }
    const int root = sets.root(aliases.front());
    if (sets.size(root) > 8192)
        throw Decline{};

    // Reuse position to map hidden variables to local (one-based) ids.
    // Every shown variable is a singleton outside this component.
    Component part{0, {}};
    for (auto v : aliases) {
        if (sets.root(v) != root || position[v])
            throw Decline{};
        position[v] = ++part.variables;
    }
    size_t volume = 0;
    for (const auto &c : clauses) {
        if (c.empty() || sets.root(c.front().var()) != root)
            continue;
        budget.charge(c.size());
        if (std::any_of(c.begin(), c.end(), [&](auto l) { return sets.root(l.var()) != root; }))
            continue;
        volume += c.size();
        if (part.rows.size() >= 32'768 || volume > 1'000'000)
            throw Decline{};
        auto &row = part.rows.emplace_back();
        row.reserve(c.size());
        for (auto l : c) {
            int &local = position[l.var()];
            if (!local)
                local = ++part.variables;
            row.push_back(l.sign() ? -local : local);
        }
    }
    return part;
}
} // namespace detail

template <class Formula> std::optional<Ball> recognize(const Formula &f, uint64_t limit) try {
    const auto &show = f.get_sampl_vars();
    const auto &clauses = f.get_clauses();
    const auto vars = f.nVars();
    if (show.empty() || show.size() > 256 || show.size() >= vars || vars > 10'000'000)
        return {};
    detail::Budget budget{limit};
    budget.charge(4ULL * vars + 4ULL * clauses.size());
    const int width = static_cast<int>(show.size());
    std::vector<int> position(vars);
    for (int i = 0; i < width; ++i) {
        if (show[i] >= vars || position[show[i]])
            return {};
        position[show[i]] = i + 1;
    }
    auto aliases = detail::find_aliases(clauses, position, width, budget);
    const auto part = detail::isolate(clauses, aliases.variables, position, budget);
    const int hi = detail::horn_bound(part, width, 1, budget);
    const int lo = width - detail::horn_bound(part, width, -1, budget);
    if (lo > hi || hi == width)
        return {};
    return Ball{std::move(aliases.center), static_cast<unsigned>(lo), static_cast<unsigned>(hi),
                limit - budget.left};
} catch (const detail::Decline &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::domain
