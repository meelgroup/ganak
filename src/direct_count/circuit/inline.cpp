// SPDX-License-Identifier: MIT
#include "inline.hpp"

#include <algorithm>
#include <array>

namespace GanakInt::circuit {
namespace {

// A signed t with the four occurrences
//   (-t a b), (t -a), (t -b), (t ...)
// is exactly a | b, used once in that polarity. Inline it in the last
// clause and erase its definition. This is bijective, even if the use
// becomes a tautology or repeats a literal. Leave those to simplify().
struct Occurrences {
    unsigned size = 0, positive = 0;
    std::array<unsigned, 4> rows;
};

struct Replacement {
    int a = 0, b = 0;
};

std::optional<Formula> inline_disjunctions(unsigned n, const Clauses &clauses, Budget &budget,
                                           std::vector<uint8_t> *visible) {
    std::vector<Occurrences> occ(n + 1);
    for (unsigned i = 0; i < clauses.size(); ++i) {
        budget.charge(1 + clauses[i].size());
        for (int l : clauses[i]) {
            if (!l || l < -int(n) || l > int(n))
                return {};
            auto &o = occ[var_of(l)];
            if (o.size < 4)
                o.rows[o.size] = i;
            ++o.size;
            o.positive += l > 0;
        }
    }

    // Selected definitions are disjoint from all other selected rows.
    // Two substitutions can share a use but never reference each other.
    enum Role : uint8_t { Open, Definition, Use };
    std::vector<Role> role(clauses.size(), Open);
    std::vector<Replacement> replacement(n + 1);
    unsigned removed = 0;
    for (int v = 1; v <= int(n); ++v) {
        budget.charge();
        if (occ[v].size != 4 || (visible && (*visible)[v]))
            continue;
        const auto &rows = occ[v].rows;
        if (std::adjacent_find(rows.begin(), rows.end()) != rows.end())
            continue;
        for (unsigned d : rows) {
            if (role[d] != Open || clauses[d].size() != 3)
                continue;
            const auto &c = clauses[d];
            const unsigned p = var_of(c[0]) == v ? 0 : var_of(c[1]) == v ? 1 : 2;
            const int t = -c[p], a = c[(p + 1) % 3], b = c[(p + 2) % 3];
            if (var_of(a) == var_of(b))
                continue;
            unsigned da = d, db = d, use = d;
            for (unsigned i : rows) {
                if (i == d)
                    continue;
                const auto &bin = clauses[i];
                if (bin.size() == 2 && role[i] == Open) {
                    const int x = bin[0] == t ? bin[1] : bin[1] == t ? bin[0] : 0;
                    if (x == -a && da == d) {
                        da = i;
                        continue;
                    }
                    if (x == -b && db == d) {
                        db = i;
                        continue;
                    }
                }
                use = i;
            }
            if (da == d || db == d || role[use] == Definition)
                continue;
            // The chosen three rows contain two t and one -t.
            if (occ[v].positive != (t > 0 ? 3u : 1u))
                continue;
            role[d] = role[da] = role[db] = Definition;
            role[use] = Use;
            replacement[v] = {a, b};
            ++removed;
            break;
        }
    }
    if (!removed)
        return {};
    Formula out;
    std::vector<int> index(n + 1);
    for (unsigned v = 1; v <= n; ++v)
        if (!replacement[v].a)
            index[v] = int(++out.n);
    auto renumber = [&](int x) { return x < 0 ? -index[-x] : index[x]; };
    out.clauses.reserve(clauses.size() - 3 * removed);
    for (unsigned i = 0; i < clauses.size(); ++i) {
        if (role[i] == Definition)
            continue;
        budget.charge(1 + clauses[i].size());
        auto &c = out.clauses.emplace_back();
        c.reserve(clauses[i].size() + (role[i] == Use));
        for (int l : clauses[i]) {
            const auto r = replacement[var_of(l)];
            if (r.a) {
                c.push_back(renumber(r.a));
                c.push_back(renumber(r.b));
            } else
                c.push_back(renumber(l));
        }
    }
    if (visible) {
        std::vector<uint8_t> kept(out.n + 1);
        for (unsigned v = 1; v <= n; ++v)
            if ((*visible)[v])
                kept[index[v]] = 1;
        *visible = std::move(kept);
    }
    return out;
}

} // namespace

std::optional<Formula> inline_disjunction_tree(unsigned n, const Clauses &clauses, Budget &budget,
                                               Projection *visible) {
    // Limit passes as well as work on long chains. Partial expansion also
    // preserves all counts. Publish the remapped mask only on success.
    if (!within_limits(n, clauses)) return {};
    Projection mask;
    if (visible) {
        if (visible->size() != n + 1 || visible->front()) return {};
        budget.charge(n);
        mask = *visible;
    }
    std::optional<Formula> current;
    for (unsigned round = 0; round < 16; ++round) {
        const auto &rows = current ? current->clauses : clauses;
        if (rows.size() < 4 || std::none_of(rows.begin(), rows.end(),
                [](const Clause &row) { return row.size() == 3; })) break;
        auto next = inline_disjunctions(n, rows, budget, visible ? &mask : nullptr);
        if (!next) break;
        n = next->n;
        current = std::move(next);
    }
    if (current && visible) *visible = std::move(mask);
    return current;
}

} // namespace GanakInt::circuit
