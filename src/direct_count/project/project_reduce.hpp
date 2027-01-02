// SPDX-License-Identifier: MIT
#pragma once
#include "project_enum.hpp"
#include <climits>
#include <map>
#include <span>

namespace GanakInt::project_enum {
template <class Formula> bool eligible_network(const Formula &f) {
    const auto &show = f.get_sampl_vars();
    return !show.empty() && show.size() <= max_show && show.size() < f.nVars() && f.nVars() <= 5'000'000 &&
           f.get_clauses().size() <= 10'000'000 && f.get_opt_sampl_vars() == show;
}

struct Threshold {
    uint32_t target, k;
    std::vector<uint32_t> inputs;
};
// Two implications define one Boolean output exactly when their bodies
// are complements. The reducer sorts distinct leaves by variable. For
// externally constructed test networks the two input orders can differ.
inline bool complementary(const Threshold &a, const Threshold &b) {
    if ((a.target ^ 1U) != b.target || a.inputs.size() != b.inputs.size() ||
        uint64_t(a.k) + b.k != a.inputs.size() + 1)
        return false;
    if (std::equal(a.inputs.begin(), a.inputs.end(), b.inputs.begin(),
                   [](auto x, auto y) { return x == (y ^ 1U); }))
        return true;
    auto negated = a.inputs, other = b.inputs;
    for (auto &x : negated)
        x ^= 1U;
    std::sort(negated.begin(), negated.end());
    std::sort(other.begin(), other.end());
    return negated == other;
}

struct Network {
    uint32_t n = 0;
    Rows rows;
    std::vector<uint32_t> show;
    std::vector<Threshold> rules;
};

namespace reduction {
struct Unsupported {};

// The same BDD manager can be shared across cones, numbering their signed
// leaves by local rank. A threshold is certified by the minimum number of
// ones reaching true and the minimum number of zeros reaching false.
class Diagram {
    struct Node {
        int var, lo, hi;
        bool operator==(const Node &) const = default;
    };
    struct Hash {
        size_t operator()(const Node &v) const {
            auto h = uint64_t(v.var) * 0x9e3779b97f4a7c15ULL ^ uint64_t(v.lo) * 0xc2b2ae3d27d4eb4fULL ^
                     uint64_t(v.hi) * 0x165667b19e3779f9ULL;
            return h ^ (h >> 32);
        }
    };
    circuit::Budget &budget;
    std::vector<Node> nodes{{INT_MAX, 0, 0}, {INT_MAX, 1, 1}};
    // Node interning must be collision-safe. The apply cache may evict
    // old entries, but only an exact key match can supply a result.
    struct Entry {
        Node key{};
        int value = 0;
    };
    static constexpr size_t max_table = 1u << 22;
    std::vector<uint32_t> table;
    std::vector<Entry> cache;
    std::vector<int> ones{INT_MAX / 2, 0}, zeros{0, INT_MAX / 2};

    // Several small formulas have many distinct BDD nodes per input row.
    // Grow only the unique table, preserving node IDs and the apply cache.
    void grow() {
        if (table.size() == max_table)
            throw Unsupported{};
        budget.charge(2 * table.size() + nodes.size());
        table.assign(2 * table.size(), 0);
        for (uint32_t id = 2; id < nodes.size(); ++id) {
            size_t p = Hash{}(nodes[id]) & (table.size() - 1);
            while (table[p]) {
                budget.charge();
                p = (p + 1) & (table.size() - 1);
            }
            table[p] = id;
        }
    }

  public:
    Diagram(circuit::Budget &b, size_t rows) : budget(b) {
        size_t scale = 4096;
        while (scale < rows && scale < max_table)
            scale *= 2;
        budget.charge(2 * scale);
        table.resize(scale);
        cache.resize(scale);
    }
    // Independent cones share only the interning and apply caches.
    // A shuffled traversal can destroy most of that sharing. Leave
    // headroom for the next cone without increasing the table limit.
    void recycle() {
        if (nodes.size() < max_table * 5 / 8)
            return;
        budget.charge(table.size() + 4ULL * cache.size());
        std::fill(table.begin(), table.end(), 0);
        std::fill(cache.begin(), cache.end(), Entry{});
        nodes.resize(2);
        ones.resize(2);
        zeros.resize(2);
    }
    int make(int v, int lo, int hi) {
        if (lo == hi)
            return lo;
        budget.charge(6);
        Node key{v, lo, hi};
        size_t p = Hash{}(key) & (table.size() - 1);
        while (table[p]) {
            budget.charge();
            if (nodes[table[p]] == key)
                return table[p];
            p = (p + 1) & (table.size() - 1);
        }
        if (nodes.size() * 4 >= table.size() * 3) {
            grow();
            return make(v, lo, hi);
        }
        int id = int(nodes.size());
        table[p] = id;
        nodes.push_back(key);
        ones.push_back(std::min(ones[lo], ones[hi] + 1));
        zeros.push_back(std::min(zeros[lo] + 1, zeros[hi]));
        return id;
    }
    int apply(int a, int b, bool either) {
        budget.charge();
        if (a > b)
            std::swap(a, b);
        if (a == b)
            return a;
        if (a < 2)
            return either ? (a ? 1 : b) : (a ? b : 0);
        Node key{either, a, b};
        const size_t p = Hash{}(key) & (cache.size() - 1);
        if (cache[p].key == key)
            return cache[p].value;
        const auto x = nodes[a], y = nodes[b];
        const int v = std::min(x.var, y.var);
        int l = apply(v == x.var ? x.lo : a, v == y.var ? y.lo : b, either);
        int h = apply(v == x.var ? x.hi : a, v == y.var ? y.hi : b, either);
        int result = make(v, l, h);
        cache[p] = {key, result};
        return result;
    }
    int threshold(int root, int n) const {
        return root > 1 && ones[root] + zeros[root] == n + 1 ? ones[root] : -1;
    }
};

using RowIds = std::vector<uint32_t>;

// A literal can own a clause if every other variable is smaller. To choose
// that literal as a definition we require it to own *all* its occurrences.
// The other polarity may still occur anywhere. Shown variables never own.
// If both polarities qualify, either choice is sound, but one side holds the
// definition and the other its use, typically one binary clause linking an
// output to a target. Take the side with more literals as the definition.
// The order of the clauses must not decide: the wrong side hides the link.
class Definitions {
    std::vector<int8_t> sign;
    RowIds start, indices;

    // Return the highest literal of each row. Reject repeated occurrences of
    // the highest variable: the definition would otherwise refer to itself.
    std::vector<Lit> select(const Rows &rows, const RowIds &show, circuit::Budget &budget) {
        struct Signs {
            uint8_t seen = 0, excluded = 0;
            int64_t balance = 0; // literals in rows headed by v minus those headed by !v
        };
        std::vector<Signs> info(sign.size());
        for (auto v : show)
            info[v].excluded = 3;
        std::vector<Lit> heads;
        heads.reserve(rows.size());
        for (const auto &row : rows) {
            if (row.empty())
                throw Unsupported{};
            budget.charge(4ULL * row.size());
            const Lit top =
                *std::max_element(row.begin(), row.end(), [](Lit a, Lit b) { return a.var() < b.var(); });
            bool found = false;
            for (auto l : row) {
                auto &s = info[l.var()];
                const uint8_t bit = 1u << l.sign();
                s.seen |= bit;
                if (l.var() != top.var())
                    s.excluded |= bit;
                else if (found)
                    throw Unsupported{};
                else
                    found = true;
            }
            info[top.var()].balance += top.sign() ? -int64_t(row.size()) : int64_t(row.size());
            heads.push_back(top);
        }
        for (uint32_t v = 0; v < sign.size(); ++v) {
            const auto s = info[v];
            auto eligible = s.seen & ~s.excluded;
            if (eligible == 3)
                eligible = s.balance >= 0 ? 1 : 2;
            if (eligible)
                sign[v] = (eligible == 2);
        }
        return heads;
    }

  public:
    std::map<uint32_t, RowIds> groups;
    std::vector<uint8_t> keep;

    bool hidden(uint32_t v) const { return sign[v] >= 0; }
    bool owns(Lit l) const { return sign[l.var()] == int(l.sign()); }
    std::span<const uint32_t> rows_for(uint32_t v) const {
        return std::span<const uint32_t>(indices).subspan(start[v], start[v + 1] - start[v]);
    }

    Definitions(const Rows &rows, uint32_t n, const RowIds &show, circuit::Budget &budget)
        : sign(n, -1), start(size_t(n) + 1), keep(rows.size(), 1) {
        const auto heads = select(rows, show, budget);
        for (uint32_t i = 0; i < rows.size(); ++i) {
            if (owns(heads[i])) {
                ++start[heads[i].var()];
                keep[i] = 0;
                continue;
            }
            // (target or gate) is the implication !gate -> target.
            const auto &c = rows[i];
            if (c.size() == 2 && hidden(c[0].var()) != hidden(c[1].var())) {
                Lit target = hidden(c[0].var()) ? c[1] : c[0];
                groups[target.toInt()].push_back(i);
            }
        }
        // Store all row IDs in one flat array. Filling backwards converts
        // cumulative end offsets to start offsets and preserves input order.
        for (size_t v = 1; v < start.size(); ++v)
            start[v] += start[v - 1];
        indices.resize(start.back());
        for (size_t i = rows.size(); i--;)
            if (!keep[i])
                indices[--start[heads[i].var()]] = uint32_t(i);

        // A gate may also be linked to one of its own inputs, as in an
        // equivalence. Keep that feedback in CNF: including it with the
        // other implications can hide a threshold on unrelated inputs.
        for (auto &[target, group] : groups) {
            std::erase_if(group, [&](uint32_t i) {
                const auto &c = rows[i];
                auto gate = c[0].toInt() == target ? c[1] : c[0];
                for (auto j : rows_for(gate.var())) {
                    budget.charge(1 + rows[j].size());
                    for (auto l : rows[j])
                        if (l.var() == target / 2)
                            return true;
                }
                return false;
            });
        }
    }
};

// For an owner L in clauses (L or C_i), choose L = OR_i(!C_i).
// This is a canonical witness: increasing variable order fixes all inputs
// first. Changing a superfluous true L to false only helps clauses outside
// its definition, since they can contain only !L.
class Cone {
    const Rows &rows;
    const Definitions &defs;
    circuit::Budget &budget;
    Diagram diagram;
    std::vector<int> function;
    std::vector<int8_t> polarity;
    RowIds order, leaves, touched;

    bool visit(Lit lit, unsigned depth) {
        budget.charge();
        const auto v = lit.var();
        if (depth > 512)
            return false;
        // A variable reached in both polarities needs a more general
        // representation. Leave the entire group in CNF in this case.
        if (polarity[v] >= 0)
            return polarity[v] == int(lit.sign());
        polarity[v] = lit.sign();
        touched.push_back(v);
        if (!defs.hidden(v)) {
            leaves.push_back(v);
            return leaves.size() <= 512;
        }
        const bool owner = defs.owns(lit);
        for (auto i : defs.rows_for(v))
            for (auto l : rows[i])
                if (l.var() != v && !visit(owner ? ~l : l, depth + 1))
                    return false;
        order.push_back(v);
        return true;
    }

    int build_gate(uint32_t v) {
        // For L use OR of ANDs, and for !L use AND of ORs. visit()
        // already oriented every child for the chosen expression.
        const bool outer_or = defs.owns(Lit(v, polarity[v]));
        int result = !outer_or;
        for (auto i : defs.rows_for(v)) {
            int term = outer_or;
            for (auto l : rows[i])
                if (l.var() != v)
                    term = diagram.apply(term, function[l.var()], !outer_or);
            result = diagram.apply(result, term, outer_or);
        }
        return result;
    }

  public:
    Cone(const Rows &rows_, const Definitions &defs_, uint32_t n, circuit::Budget &budget_)
        : rows(rows_), defs(defs_), budget(budget_), diagram(budget_, rows_.size()), function(n),
          polarity(n, -1) {}

    bool recover(uint32_t target, const RowIds &group, Network &net, bool recycle) {
        // visit() rebuilds every reachable function before it is read.
        // No node ID escapes into a recovered threshold.
        if (recycle)
            diagram.recycle();
        for (auto v : touched)
            polarity[v] = -1;
        touched.clear();
        order.clear();
        leaves.clear();
        auto trigger = [&](uint32_t i) {
            const auto &c = rows[i];
            return ~(c[0].toInt() == target ? c[1] : c[0]);
        };
        for (auto i : group)
            if (!visit(trigger(i), 0))
                return false;
        if (leaves.empty())
            return false;
        for (int j = 0; j < int(leaves.size()); ++j)
            function[leaves[j]] = diagram.make(j, 0, 1);
        for (auto v : order)
            function[v] = build_gate(v);
        int root = 0;
        for (auto i : group)
            root = diagram.apply(root, function[trigger(i).var()], true);
        int k = diagram.threshold(root, int(leaves.size()));
        if (k < 1)
            return false;
        auto &inputs = net.rules.emplace_back(Threshold{target, uint32_t(k), {}}).inputs;
        inputs.reserve(leaves.size());
        for (auto v : leaves)
            inputs.push_back(2 * v + polarity[v]);
        // Leaf order affects diagram size. Canonicalize only after the
        // threshold proof so dual rules align in the evaluation plan.
        budget.charge(inputs.size() * 10ULL);
        std::sort(inputs.begin(), inputs.end());
        return true;
    }
};

// Every unresolved use needs its original definition, including definitions
// shared with successful groups. A descending pass closes the live set since
// every edge in a definition leads to a smaller variable.
inline bool compact(Network &net, Definitions &defs, const Rows &rows, uint32_t n, const RowIds &show) {
    std::vector<uint32_t> id(n, UINT32_MAX);
    for (auto v : show)
        id[v] = 0;
    for (const auto &rule : net.rules) {
        id[rule.target / 2] = 0;
        for (auto l : rule.inputs)
            id[l / 2] = 0;
    }
    auto mark = [&](uint32_t i) {
        defs.keep[i] = 1;
        for (auto l : rows[i])
            id[l.var()] = 0;
    };
    for (uint32_t i = 0; i < rows.size(); ++i)
        if (defs.keep[i])
            mark(i);
    for (uint32_t v = n; v--;)
        if (id[v] == 0)
            for (auto i : defs.rows_for(v))
                mark(i);
    for (auto &i : id)
        if (i == 0)
            i = net.n++;
    if (net.n > n / 2)
        return false;
    for (auto v : show)
        net.show.push_back(id[v]);
    auto remap = [&](uint32_t l) { return 2 * id[l / 2] + (l & 1); };
    for (auto &rule : net.rules) {
        rule.target = remap(rule.target);
        for (auto &l : rule.inputs)
            l = remap(l);
    }
    for (uint32_t i = 0; i < rows.size(); ++i)
        if (defs.keep[i]) {
            auto &c = net.rows.emplace_back();
            c.reserve(rows[i].size());
            for (auto l : rows[i])
                c.emplace_back(id[l.var()], l.sign());
        }
    return true;
}

inline std::optional<Network> reduce(const Rows &rows, uint32_t n, const std::vector<uint32_t> &show,
                                     circuit::Budget &budget, bool recycle = false) try {
    if (rows.size() >= UINT32_MAX)
        return {};
    budget.charge(12ULL * n + 5ULL * rows.size());
    Definitions defs(rows, n, show, budget);
    if (defs.groups.empty())
        return {};
    Network net;
    {
        Cone cone(rows, defs, n, budget);
        for (const auto &[target, group] : defs.groups)
            if (cone.recover(target, group, net, recycle))
                for (auto i : group)
                    defs.keep[i] = 0;
    } // Release the diagram before building the residual formula.
    if (net.rules.empty() || !compact(net, defs, rows, n, show))
        return {};
    return net;
} catch (const Unsupported &) {
    return {};
}
} // namespace reduction
} // namespace GanakInt::project_enum
