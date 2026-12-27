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

constexpr uint64_t max_candidates = 10'000'000;

// Check the domain size before allocating a network or enumerating any
// points. The factors are bounded by max_show and the partial result is
// checked after every multiplication and division.
inline bool fits(unsigned width, unsigned lo, unsigned hi, uint64_t remaining = max_candidates) {
    for (unsigned distance = lo; distance <= hi; ++distance) {
        uint64_t ways = 1;
        for (unsigned i = 1; i <= std::min(distance, width - distance); ++i) {
            ways = ways * (width - i + 1) / i;
            if (ways > remaining)
                return false;
        }
        if (ways > remaining)
            return false;
        remaining -= ways;
    }
    return true;
}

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

// Look backwards from a conflict clause. If all its literals are false,
// the opposite literals must be true. Follow possible reasons for each
// of those literals until reaching an alias. A cone may describe either
// side of a distance interval, so use a shared leaf to align its signs.
//
// This is only a way to suggest a change of vocabulary.
// Even an inconsistent suggestion is safe: we negate variables everywhere
// in the component, adjust the center, then prove both bounds from scratch.
inline void orient(Component &part, std::vector<uint8_t> &center, Budget &budget) {
    const int n = static_cast<int>(center.size());
    const int vars = part.variables;
    budget.charge(6ULL * (vars + 1) + part.rows.size());
    std::vector<std::vector<unsigned>> uses(2 * (vars + 1));
    std::vector<unsigned> roots;
    auto index = [](int l) { return 2 * std::abs(l) + (l < 0); };
    for (unsigned i = 0; i < part.rows.size(); ++i) {
        const auto &row = part.rows[i];
        budget.charge(3 * row.size());
        bool leaves = true;
        for (int l : row)
            if (std::abs(l) > n) {
                uses[index(l)].push_back(i);
                leaves = false;
            }
        if (row.size() == 1 || leaves)
            roots.push_back(i);
    }

    std::vector<int8_t> sign(vars + 1);
    std::vector<int> pending;
    for (auto root : roots) {
        pending.clear();
        int align = 0;
        auto visit = [&](int lit) {
            const int v = std::abs(lit);
            const int s = lit > 0 ? 1 : -1;
            if (!sign[v]) {
                pending.push_back(lit);
                sign[v] = 2; // local to this traversal
            } else if (sign[v] != 2 && !align) {
                align = s * sign[v];
            }
        };
        for (int l : part.rows[root])
            visit(-l);
        for (size_t j = 0; j < pending.size(); ++j) {
            const int head = pending[j];
            for (auto i : uses[index(head)]) {
                budget.charge(1 + part.rows[i].size());
                for (int l : part.rows[i])
                    if (l != head)
                        visit(-l);
            }
        }
        for (int l : pending)
            sign[std::abs(l)] = (l > 0 ? 1 : -1) * (align ? align : 1);
    }
    for (int v = 1; v <= n; ++v)
        center[v - 1] ^= sign[v] < 0;
    for (auto &row : part.rows)
        for (auto &l : row)
            if (sign[std::abs(l)] < 0)
                l = -l;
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

// Some encoders constrain the projection directly or provide several
// copies of each input. A missing or ambiguous alias is not a reason to
// guess an equivalence. Instead, remove the projected and unit variables
// when forming components and retain a bounded set of small components
// touching the projection. Every retained row follows by substituting
// explicit units in an original clause. Dropping whole clauses only
// weakens the necessary condition proved by the domain counter.
template <class Clauses>
Component boundary(const Clauses &clauses, std::vector<int> &position, int width, Budget &budget) {
    budget.charge(4ULL * position.size() + 3ULL * clauses.size());
    std::vector<int8_t> fixed(position.size());
    for (const auto &c : clauses)
        if (c.size() == 1 && !position[c.front().var()])
            fixed[c.front().var()] = c.front().sign() ? -1 : 1;

    Components sets(position.size());
    std::vector<uint8_t> touches(position.size());
    for (const auto &c : clauses) {
        budget.charge(4ULL * c.size());
        int hidden = -1;
        bool shown = false;
        for (auto lit : c) {
            const int v = lit.var();
            if (position[v])
                shown = true;
            else if (!fixed[v]) {
                if (hidden >= 0)
                    sets.join(hidden, v);
                hidden = v;
            }
        }
        if (shown && hidden >= 0)
            touches[hidden] = true;
    }

    // Prefer small components but never use their size as evidence
    // that a particular bound holds.
    std::vector<std::pair<int, int>> candidates;
    const int variables = static_cast<int>(position.size());
    for (int v = 0; v < variables; ++v)
        if (touches[v])
            touches[sets.root(v)] = true;
    for (int v = 0; v < variables; ++v) {
        if (touches[v] && sets.root(v) == v && sets.size(v) <= 8192 - width) {
            if (candidates.size() == 65'536)
                throw Decline{};
            candidates.emplace_back(sets.size(v), v);
        }
    }
    budget.charge(16ULL * candidates.size());
    std::sort(candidates.begin(), candidates.end());
    int capacity = 8192 - width;
    for (auto [size, root] : candidates) {
        if (size > capacity)
            break;
        capacity -= size;
        touches[root] = 2;
    }

    Component part{width, {}};
    std::vector<int> row;
    size_t volume = 0;
    for (const auto &c : clauses) {
        budget.charge(3ULL * c.size());
        if (c.size() > 1'000'000)
            continue;
        row.clear();
        bool skip = false, shown = false;
        int terminal = -1;
        for (auto lit : c) {
            const int v = lit.var(), sign = lit.sign() ? -1 : 1;
            if (fixed[v]) {
                if (fixed[v] == sign) {
                    skip = true;
                    break;
                }
                terminal = v;
                continue;
            }
            if (!position[v]) {
                if (touches[sets.root(v)] != 2) {
                    skip = true;
                    break;
                }
                position[v] = ++part.variables;
            }
            shown |= position[v] <= width;
            row.push_back(sign * position[v]);
        }
        if (skip)
            continue;
        // Retain a unit root on hidden conflict clauses so that an
        // orientation pass can still follow its incoming implications.
        if (!shown && !row.empty() && terminal >= 0) {
            if (!position[terminal] && capacity > 0) {
                --capacity;
                position[terminal] = ++part.variables;
                part.rows.push_back({fixed[terminal] * part.variables});
                ++volume;
            }
            if (position[terminal])
                row.push_back(-fixed[terminal] * position[terminal]);
        }
        volume += row.size();
        if (part.variables > 8192 || part.rows.size() >= 32'768 || volume > 1'000'000)
            throw Decline{};
        part.rows.push_back(row);
    }
    return part;
}

// Fold only literal equalities witnessed by complementary binary clauses.
// A signed substitution maps each reachable hidden name to the projected
// bit it must equal (possibly inverted). Distinct projected positions
// remain distinct even if the formula forces them to agree.
inline void fold_copies(Component &part, std::vector<uint8_t> &center, Budget &budget) {
    const int width = static_cast<int>(center.size());
    budget.charge(6ULL * part.variables + 32ULL * part.rows.size());
    std::map<std::pair<int, int>, unsigned> pairs;
    Rows links(part.variables + 1);
    std::vector<int> uses(part.variables + 1);
    for (const auto &row : part.rows) {
        budget.charge(2ULL * row.size());
        for (auto lit : row)
            ++uses[std::abs(lit)];
        if (row.size() != 2 || std::abs(row[0]) == std::abs(row[1]))
            continue;
        int a = row[0], b = row[1];
        if (std::abs(a) > std::abs(b))
            std::swap(a, b);
        // The clauses (a or b) and (!a or !b) imply a = !b.
        const int v = std::abs(a), w = a < 0 ? b : -b;
        auto &seen = pairs[{v, w}];
        if (seen == 3)
            continue;
        seen |= a < 0 ? 1 : 2;
        if (seen == 3) {
            links[v].push_back(w);
            links[std::abs(w)].push_back(w < 0 ? -v : v);
        }
    }

    std::vector<int> name(part.variables + 1), queue;
    for (int i = 1; i <= width; ++i) {
        queue.clear();
        queue.push_back(i);
        name[i] = i;
        int best = 0;
        for (size_t j = 0; j < queue.size(); ++j) {
            const int v = queue[j];
            for (int link : links[v]) {
                const int w = std::abs(link);
                if (w <= width || name[w])
                    continue;
                name[w] = link < 0 ? -name[v] : name[v];
                queue.push_back(w);
                if (uses[w] > uses[best])
                    best = w;
            }
        }
        // The most used spelling is a heuristic choice of orientation.
        // Apply the same complement to its input and the returned center.
        if (best && name[best] < 0) {
            center[i - 1] ^= 1;
            for (auto v : queue)
                name[v] = -name[v];
        }
    }

    size_t kept = 0;
    for (auto &row : part.rows) {
        for (int &lit : row)
            if (const int replacement = name[std::abs(lit)])
                lit = lit < 0 ? -replacement : replacement;
        if (row.size() == 2 && row[0] == -row[1])
            continue;
        part.rows[kept++].swap(row);
    }
    part.rows.resize(kept);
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
    detail::Aliases aliases;
    detail::Component part;
    bool fallback = false;
    try {
        aliases = detail::find_aliases(clauses, position, width, budget);
        part = detail::isolate(clauses, aliases.variables, position, budget);
    } catch (const detail::Decline &) {
        // Leave tiny formulas without a complete alias component to the
        // ordinary counters. Even the full space has at most 65,536 points.
        if (vars <= 16)
            return {};
        fallback = true;
        std::fill(position.begin(), position.end(), 0);
        for (int i = 0; i < width; ++i)
            position[show[i]] = i + 1;
        aliases.center.assign(width, 0);
        part = detail::boundary(clauses, position, width, budget);
        detail::fold_copies(part, aliases.center, budget);
    }
    int hi = detail::horn_bound(part, width, 1, budget);
    int lo = width - detail::horn_bound(part, width, -1, budget);
    if (lo > hi)
        return {};
    if (hi == width || !fits(width, lo, hi)) {
        // A unique direct alias can be followed by more signed copies.
        // Collapse those paths before tracing conflict cones.
        if (!fallback)
            detail::fold_copies(part, aliases.center, budget);
        fallback = true;
        detail::orient(part, aliases.center, budget);
        hi = detail::horn_bound(part, width, 1, budget);
        lo = width - detail::horn_bound(part, width, -1, budget);
    }
    // A single short clause can exclude just one corner of an otherwise
    // unrestricted cube. Only use the broader recognizer if its certificate
    // eliminates at least half the cube, as well as meeting the normal cap.
    const auto cap = fallback && width < 64 ? std::min(max_candidates, uint64_t(1) << (width - 1))
                                            : max_candidates;
    if (lo > hi || !fits(width, lo, hi, cap))
        return {};
    return Ball{std::move(aliases.center), static_cast<unsigned>(lo), static_cast<unsigned>(hi),
                limit - budget.left};
} catch (const detail::Decline &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::domain
