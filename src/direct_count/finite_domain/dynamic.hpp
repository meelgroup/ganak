// SPDX-License-Identifier: MIT
#pragma once

#include "problem.hpp"

#include <map>
#include <set>

namespace GanakInt::finite_domain::dynamic {

using Row = circuit::Clause;
using Pair = std::pair<int, int>;

// A column describes the value of one Boolean variable on every label.
// Each accepted group enumerates all assignments satisfying its defining
// clauses exactly once. Project *all* rows afterwards, including definitions.
enum class Encoding { one_hot, order, binary };
struct Column {
    int group = -1, index = 0;
    bool flipped = false;
};

struct Decoder {
    const Clauses &rows;
    Budget &budget;
    std::vector<Column> columns;
    Row sizes;
    std::vector<Row> codes;
    Encoding encoding;

    Decoder(unsigned n, const Clauses &cs, Budget &b, Encoding e)
        : rows(cs), budget(b), columns(n + 1), encoding(e) {}

    void add(const Row &literals, int size) {
        for (int i = 0; i < int(literals.size()); ++i) {
            Column &c = columns[std::abs(literals[i])];
            require(c.group < 0);
            c = {int(sizes.size()), i, literals[i] < 0};
        }
        sizes.push_back(size);
    }

    // Require disjoint at-least-one clauses, each with a complete
    // pairwise at-most-one proof. Duplicate binaries never replace a pair.
    void one_hot() {
        for (const auto &row : rows)
            if (row.size() > 2) add(row, int(row.size()));
        for (size_t i = 1; i < columns.size(); ++i)
            require(columns[i].group >= 0);
        std::vector<Row> pairs(columns.size());
        for (const auto &row : rows) {
            if (row.size() != 2) continue;
            const auto a = columns[std::abs(row[0])], b = columns[std::abs(row[1])];
            if (a.group == b.group && a.flipped == (row[0] > 0) && b.flipped == (row[1] > 0))
                pairs[std::abs(row[0])].push_back(b.index);
        }
        // Rows are normalized in ascending order of absolute variable.
        for (size_t i = 1; i < columns.size(); ++i) {
            auto &p = pairs[i];
            budget.charge(p.size() * std::bit_width(p.size()));
            std::sort(p.begin(), p.end());
            auto c = columns[i];
            require(std::unique(p.begin(), p.end()) - p.begin() == sizes[c.group] - c.index - 1);
        }
    }

    // Recover implication paths. Endpoint exclusions can be binary too.
    // Prefer links whose opposite pair appears in a wider clause (a test
    // for the value at this transition). No inference relies on that hint.
    void order(unsigned witnesses) {
        std::map<Pair, unsigned> tests;
        if (witnesses) {
            // Only a binary row can become a chain link. Storing unrelated
            // pairs from wide constraints can otherwise use quadratic space.
            for (const auto &r : rows) {
                if (r.size() != 2) continue;
                require(tests.size() < (1u << 19));
                tests.try_emplace({r[0], r[1]}, 0);
            }
            if (tests.empty()) throw Unsupported{};
            for (const auto &r : rows) {
                if (r.size() < 3) continue;
                budget.charge(r.size() * r.size());
                for (size_t j = 1; j < r.size(); ++j)
                    for (size_t i = 0; i < j; ++i) {
                        auto it = tests.find({-r[i], -r[j]});
                        if (it != tests.end() && it->second < witnesses) ++it->second;
                    }
            }
        }
        std::vector<std::vector<Pair>> links(columns.size());
        for (const auto &r : rows)
            if (r.size() == 2) {
                auto it = tests.find({r[0], r[1]});
                if (witnesses && (it == tests.end() || it->second < witnesses)) continue;
                links[std::abs(r[0])].emplace_back(r[0], r[1]);
                links[std::abs(r[1])].emplace_back(r[1], r[0]);
            }
        for (int v = 1; v < int(columns.size()); ++v) {
            if (columns[v].group >= 0 || links[v].size() != 1) continue;
            Row path{-links[v].front().first};
            int previous = 0, here = v;
            for (;;) {
                require(links[here].size() <= 2);
                int next = 0;
                for (auto [x, y] : links[here]) {
                    if (std::abs(y) == previous) continue;
                    require(x == -path.back());
                    next = y;
                }
                if (!next) break;
                path.push_back(next);
                previous = here;
                here = std::abs(next);
            }
            add(path, int(path.size() + 1));
        }
        for (size_t i = 1; i < columns.size(); ++i)
            require(columns[i].group >= 0);
    }

    void binary() {
        // Equal clause-incidence vectors form words. Remove codes forbidden
        // by a full-word unary clause before planning any products.
        std::vector<Row> incidence(columns.size());
        for (int i = 0; i < int(rows.size()); ++i)
            for (int x : rows[i]) incidence[std::abs(x)].push_back(i);
        std::map<Row, Row> words;
        for (int v = 1; v < int(columns.size()); ++v) {
            if (incidence[v].empty()) add({v}, 2);
            else words[std::move(incidence[v])].push_back(v);
        }
        codes.resize(sizes.size());
        uint64_t patterns = 0;
        for (const auto &[support, word] : words) {
            require(word.size() < 31); // table indices must fit in int
            int limit = 1 << word.size();
            patterns += limit;
            require(patterns <= (1u << 22)); // at most 16 MiB of code indices
            budget.charge(limit);
            std::vector<bool> valid(limit, true);
            for (int i : support) {
                if (rows[i].size() != word.size()) continue;
                // The row contains all bits of this word by construction.
                // Both are sorted by absolute variable.
                int bad = 0;
                for (int j = 0; j < int(word.size()); ++j)
                    if (rows[i][j] < 0) bad |= 1 << j;
                valid[bad] = false;
            }
            auto &values = codes.emplace_back();
            for (int k = 0; k < limit; ++k)
                if (valid[k]) values.push_back(k);
            add(word, int(values.size()));
        }
    }

    Row forbidden(int u, const Row &clause) {
        Row result;
        budget.charge(uint64_t(sizes[u]) * clause.size());
        for (int k = 0; k < sizes[u]; ++k) {
            bool satisfied = false;
            for (int x : clause) {
                const auto c = columns[std::abs(x)];
                if (c.group != u) continue;
                // Order label k has k false literals, then only true ones.
                bool value = encoding == Encoding::order ? c.index >= k :
                             encoding == Encoding::one_hot ? c.index == k : (codes[u][k] >> c.index) & 1;
                if ((value != c.flipped) == (x > 0)) {
                    satisfied = true;
                    break;
                }
            }
            if (!satisfied) result.push_back(k);
        }
        return result;
    }
};

// Eliminate vertices of degree <= 2, making their neighbors adjacent.
// Every message is a scalar, a vector or a matrix. Check the entire
// schedule and reserve work and space before allocating any GMP tables.
struct Tables {
    Decoder &d;
    const Row &size;
    std::map<Pair, std::vector<mpz_class>> factors;
    std::vector<std::set<int>> adj;
    Row order;
    uint64_t cells = 0;

    explicit Tables(Decoder &decoder) : d(decoder), size(d.sizes), adj(size.size()) {}

    void join(int u, int v) {
        if (u > v) std::swap(u, v);
        if (factors.try_emplace({u, v}).second) {
            cells += uint64_t(size[u]) * (u == v ? 1 : size[v]);
            // Each subtotal counts assignments to at most n Boolean bits.
            require(cells <= (128u << 20) / (64 + d.columns.size() / 8));
        }
        if (u != v) {
            adj[u].insert(v);
            adj[v].insert(u);
        }
    }

    Pair scope(const Row &row) {
        int u = d.columns[std::abs(row.front())].group, v = u;
        for (int x : row) {
            int w = d.columns[std::abs(x)].group;
            if (w == u || w == v) continue;
            require(u == v);
            v = w;
        }
        return {std::min(u, v), std::max(u, v)};
    }

    void plan() {
        for (int i = 0; i < int(size.size()); ++i) join(i, i);
        for (const auto &row : d.rows) {
            auto [u, v] = scope(row);
            join(u, v);
        }
        Row ready;
        for (int i = 0; i < int(size.size()); ++i)
            if (adj[i].size() <= 2) ready.push_back(i);
        std::vector<bool> done(size.size());
        uint64_t terms = 0;
        while (!ready.empty()) {
            int i = ready.back();
            ready.pop_back();
            if (done[i]) continue;
            done[i] = true;
            order.push_back(i);
            if (adj[i].size() == 2) join(*adj[i].begin(), *adj[i].rbegin());
            uint64_t cost = size[i];
            for (int j : adj[i]) {
                cost *= size[j];
                adj[j].erase(i);
                if (adj[j].size() <= 2) ready.push_back(j);
            }
            terms += cost;
            require(terms <= d.budget.remaining());
        }
        require(order.size() == size.size());
        d.budget.charge(cells + 8 * terms);
    }

    mpz_class count() {
        plan();
        for (auto &[key, f] : factors) {
            auto [u, v] = key;
            f.assign(size[u] * (u == v ? 1 : size[v]), 1);
        }
        for (const auto &row : d.rows) {
            auto [u, v] = scope(row);
            auto &f = factors.at({u, v});
            Row a = d.forbidden(u, row);
            if (u == v) {
                for (int i : a) f[i] = 0;
            } else {
                Row b = d.forbidden(v, row);
                d.budget.charge(a.size() * b.size());
                for (int i : a)
                    for (int j : b) f[i * size[v] + j] = 0;
            }
        }

        mpz_class total = 1;
        for (int i : order) {
            const auto &weights = factors.at({i, i});
            if (adj[i].empty()) {
                mpz_class sum = 0;
                for (const auto &w : weights) sum += w;
                total *= sum;
                continue;
            }
            const int a = *adj[i].begin(), b = *adj[i].rbegin();
            auto &out = factors.at({a, b});
            const auto &left = factors.at(std::minmax(i, a));
            const auto &right = factors.at(std::minmax(i, b));
            for (int x = 0; x < size[a]; ++x)
                for (int y = 0; y < (a == b ? 1 : size[b]); ++y) {
                    mpz_class sum = 0;
                    for (int z = 0; z < size[i]; ++z) {
                        mpz_class term = weights[z] * left[i < a ? z * size[a] + x : x * size[i] + z];
                        if (a != b)
                            term *= right[i < b ? z * size[b] + y : y * size[i] + z];
                        sum += term;
                    }
                    out[a == b ? x : x * size[b] + y] *= sum;
                }
        }
        return total;
    }
};

// Input clauses are normalized, nonempty, and range checked. An exhausted
// attempt is local: the Boolean solver can still use its remaining quota.
inline Result count(unsigned n, const Clauses &rows, Budget &budget, std::string &detail) {
    struct Attempt {
        Encoding encoding;
        const char *name;
        unsigned witnesses = 0;
    };
    constexpr Attempt attempts[] = {{Encoding::one_hot, "one-hot"}, {Encoding::order, "order", 2},
                                    {Encoding::order, "order", 1},
                                    {Encoding::order, "chain"}, {Encoding::binary, "log"}};
    for (auto [encoding, name, witnesses] : attempts) {
        bool recognized = false;
        try {
            budget.charge(n + rows.size());
            for (const auto &r : rows) budget.charge(r.size());
            Decoder d(n, rows, budget, encoding);
            if (encoding == Encoding::one_hot) d.one_hot();
            if (encoding == Encoding::order) d.order(witnesses);
            if (encoding == Encoding::binary) d.binary();
            recognized = true;
            if (std::find(d.sizes.begin(), d.sizes.end(), 0) != d.sizes.end()) return mpz_class(0);
            auto result = Tables(d).count();
            detail = std::string("dynamic ") + name + " groups=" + std::to_string(d.sizes.size());
            return result;
        } catch (const Unsupported &) {
            // A complete one-hot cover is unambiguous. Rebuilding the
            // dense binary conflict graph as chains is wasted work.
            if (recognized && encoding == Encoding::one_hot) return {};
        }
    }
    return {};
}
} // namespace GanakInt::finite_domain::dynamic
