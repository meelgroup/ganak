// SPDX-License-Identifier: MIT
#include "count.hpp"

#if defined(__SIZEOF_INT128__)
#include "blocks.hpp"

#include <unordered_map>

namespace GanakInt::coverage {
namespace {
using Word = uint64_t;
using Family = std::vector<Word>;
using generic::Part;

// For one fixed local projection, different hidden witnesses can offer
// different row sets. Keep all maximal alternatives, not their union:
// two different witnesses cannot both be used in the same model.
void insert(Family &f, Word mask, Budget &budget) {
    budget.charge(1 + f.size());
    for (Word s : f)
        if (!(mask & ~s)) return;
    std::erase_if(f, [&](Word s) { return !(s & ~mask); });
    need(f.size() < 2048, "wide support family");
    f.push_back(mask);
}

struct Hash {
    size_t operator()(const Family &s) const {
        Word h = s.size();
        for (Word x : s) h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return size_t(h);
    }
};
using Counts = std::unordered_map<Family, Word, Hash>;

// Each visible valuation has one key: shown private bits and shown active
// selector literals. Sign inversion of a selector is a bijection. Hidden
// selectors can all be activated when their implications are satisfied.
Counts enumerate(const Part &part, Budget &budget) {
    using namespace generic::truth;
    need(part.variables <= 18, "projected private width");
    const unsigned count = 1u << part.variables;
    std::map<std::pair<Word, Word>, Family> by_visible;
    std::vector<Word> active(part.rows.size());
    for (unsigned base = 0; base < count; base += 64) {
        Word alive = valid(part.variables);
        std::fill(active.begin(), active.end(), alive);
        for (const auto &g : part.guards) {
            budget.charge(g.terms.size() + 1);
            Word sat = clause(g.terms, base);
            if (g.active < 0) alive &= sat;
            else active[g.active] &= sat;
        }
        for (; alive; alive &= alive - 1) {
            budget.charge(1 + part.rows.size());
            const Word v = (base + std::countr_zero(alive)) & part.visible_private;
            Word support = 0;
            for (size_t j = 0; j < part.rows.size(); ++j)
                if (active[j] & (alive & -alive)) support |= Word(1) << part.rows[j];
            const Word choices = support & part.visible_rows;
            for (Word z = choices;; z = (z - 1) & choices) {
                budget.charge(12);
                insert(by_visible[{v, z}], (support & ~choices) | z, budget);
                need(by_visible.size() <= 8192, "large projection");
                if (!z) break;
            }
        }
    }
    Counts result;
    for (auto &[key, f] : by_visible) {
        std::sort(f.begin(), f.end());
        ++result[std::move(f)];
    }
    return result;
}

// Combine disjoint blocks, storing exactly one family per valuation.
// Equal families share an entry whose count is their multiplicity.
Counts combine(Counts x, const Counts &y, Budget &budget) {
    need(x.size() * y.size() <= 24'000'000, "large product");
    Counts out;
    size_t masks = 0;
    for (const auto &[a, w] : x)
        for (const auto &[b, v] : y) {
            Family f;
            for (Word s : a)
                for (Word t : b) insert(f, s | t, budget);
            std::sort(f.begin(), f.end());
            auto [i, fresh] = out.try_emplace(std::move(f), 0);
            i->second += w * v;
            if (fresh) {
                masks += i->first.size();
                need(masks <= 5'000'000 && out.size() <= 600'000, "large support map");
            }
        }
    return out;
}

// Test 64 right families simultaneously. For one left support, a right
// family qualifies when at least one of its members covers every missing
// row. Intersect the rows at each fixed member index before OR-ing the
// indices. Reuse identical missing-row queries across left families.
Word join(const Counts &left, const Counts &right, unsigned rows, Budget &budget) {
    const Word all = (Word(1) << rows) - 1;
    std::vector<std::vector<unsigned>> queries;
    std::vector<Word> missing, weights;
    std::unordered_map<Word, unsigned> index;
    size_t uses = 0;
    for (const auto &[s, w] : left) {
        auto &q = queries.emplace_back();
        weights.push_back(w);
        for (auto x : s) {
            auto [it, fresh] = index.try_emplace(x, missing.size());
            if (fresh) missing.push_back(all ^ x);
            q.push_back(it->second);
            ++uses;
        }
    }
    std::vector<const Counts::value_type *> order;
    for (const auto &e : right) order.push_back(&e);
    std::sort(order.begin(), order.end(), [](const auto *a, const auto *b) {
        if (a->first.size() != b->first.size()) return a->first.size() < b->first.size();
        return a->first < b->first;
    });

    // Every batch pays for its support intersections and left-family
    // queries up front. Avoid an expensive partial join on a decline.
    for (size_t i = 0; i < order.size(); i += 64) {
        const auto rank = order[std::min(order.size(), i + 64) - 1]->first.size();
        budget.charge(uses + 2 * rank * missing.size() + rank * 64 * rows);
    }
    Word total = 0;
    std::vector<Word> answer(missing.size());
    for (size_t i = 0; i < order.size(); i += 64) {
        const size_t end = std::min(order.size(), i + 64);
        std::vector<std::vector<Word>> rank(order[end - 1]->first.size(), std::vector<Word>(rows));
        Word valid = 0;
        for (size_t j = i; j < end; ++j) {
            const Word bit = Word(1) << (j - i);
            valid |= bit;
            const auto &s = order[j]->first;
            for (size_t k = 0; k < s.size(); ++k)
                for (Word mask = s[k]; mask; mask &= mask - 1)
                    rank[k][std::countr_zero(mask)] |= bit;
        }
        for (size_t j = 0; j < missing.size(); ++j) {
            Word hit = 0;
            for (const auto &member : rank) {
                Word good = valid;
                for (Word x = missing[j]; good && x; x &= x - 1)
                    good &= member[std::countr_zero(x)];
                hit |= good;
            }
            answer[j] = hit;
        }
        for (size_t j = 0; j < queries.size(); ++j) {
            Word matched = 0, sum = 0;
            for (unsigned q : queries[j]) matched |= answer[q];
            for (; matched; matched &= matched - 1)
                sum += order[i + std::countr_zero(matched)]->second;
            total += weights[j] * sum;
        }
    }
    return total;
}

Word solve(const generic::Layout &layout, Budget &budget) {
    need(layout.parts.size() >= 2 && layout.parts.size() <= 12 && layout.rows <= 60, "selector dimensions");
    std::vector<std::pair<Word, Counts>> blocks;
    Word bound = 1;
    for (const auto &[id, part] : layout.parts) {
        auto table = budget.limited(20'000'000, [&](Budget &work) { return enumerate(part, work); });
        Word options = 0;
        for (const auto &[family, count] : table) options += count;
        if (!options) return 0;
        // The product bounds every multiplicity, pair product and sum.
        need(bound <= UINT64_MAX / options, "projection count bound");
        bound *= options;
        blocks.emplace_back(options, std::move(table));
    }
    std::stable_sort(blocks.begin(), blocks.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
    std::array<std::vector<Counts>, 2> sides;
    std::array<Word, 2> size{1, 1};
    for (auto &[options, table] : blocks) {
        unsigned side = size[0] > size[1];
        size[side] *= options;
        sides[side].push_back(std::move(table));
    }
    auto build = [&](std::vector<Counts> &side) {
        Counts result{{{0}, 1}};
        while (!side.empty()) {
            result = combine(std::move(result), side.back(), budget);
            side.pop_back();
        }
        return result;
    };
    auto a = build(sides[0]), b = build(sides[1]);
    return a.size() < b.size() ? join(a, b, layout.rows, budget) : join(b, a, layout.rows, budget);
}
} // namespace

std::optional<mpz_class> project_selectors(unsigned n, const circuit::Clauses &rows,
                                          const circuit::Projection &visible, uint64_t work,
                                          std::string &method, uint64_t *used) {
    return circuit::with_budget(work, method, used, [&](Budget &budget) -> std::optional<mpz_class> {
        if (n > 2048 || rows.size() > 25'000 || visible.size() != size_t(n) + 1) return {};
        try {
            generic::CNF cnf(n, rows, budget);
            for (const auto &cut : cnf.selectors) {
                auto p = generic::separate(cnf, cut, generic::RowKind::Selector, budget, &visible);
                auto count = solve(p, budget);
                method = std::to_string(p.parts.size()) + " blocks " + std::to_string(p.rows) + " rows";
                return as_mpz(count);
            }
        } catch (const Unsupported &e) {
            method = e.what();
        }
        return {};
    });
}
} // namespace GanakInt::coverage
#else
namespace GanakInt::coverage {
std::optional<mpz_class> project_selectors(unsigned, const circuit::Clauses &, const circuit::Projection &,
                                          uint64_t, std::string &, uint64_t *) { return {}; }
}
#endif
