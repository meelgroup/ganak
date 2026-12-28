// SPDX-License-Identifier: MIT
#include "exclusions.hpp"
#include "projected_exclusions.hpp"
#include "../circuit/formula.hpp"

#include <algorithm>
#include <bit>
#include <map>
#include <vector>

namespace GanakInt::coverage {
namespace {
using Mask = uint32_t;
using Histogram = std::map<Mask, mpz_class>;
using circuit::Budget;
using Variables = std::vector<unsigned>;

struct Price {
    mpz_class off = 1, on = 1;
};

// One factor for each connected component. Its terms are the independent
// sets of the component, grouped by exactly which positive clauses they hit.
struct Block {
    std::vector<uint64_t> conflict;
    std::vector<Mask> hits;
    std::vector<Price> price;
    Histogram histogram;

    void visit(uint64_t left, Mask covered, mpz_class mass, Budget &budget) {
        budget.charge(50 + 10 * mpz_size(mass.get_mpz_t()));
        if (budget.used() > 15'000'000) throw circuit::OutOfBudget{};
        if (!left) {
            histogram[covered] += mass;
            return;
        }
        const unsigned v = std::countr_zero(left);
        left &= left - 1;
        visit(left, covered, mass * price[v].off, budget);
        mass *= price[v].on;
        // Every excluded neighbour still present has exactly one value.
        for (auto s = left & conflict[v]; s; s &= s - 1)
            mass *= price[std::countr_zero(s)].off;
        visit(left & ~conflict[v], covered | hits[v], std::move(mass), budget);
    }
};

// For allowed clauses T, each factor evaluates to the sum of its terms
// whose support is a subset of T. Visit the bits of T from high to low.
// On allowing bit i, add only terms with lowest bit i. The delta depends
// on a short window of higher bits even when the factor spans many rows.
struct Delta {
    unsigned factor;
    std::vector<mpz_class> table;
    const mpz_class &at(Mask higher) const { return table[higher & (table.size() - 1)]; }
};

struct Level {
    std::vector<Delta> changes;
    Variables complete;
    mpz_class yes, no;
    bool crossing = false;
    Variables live;
    std::map<std::vector<mpz_class>, mpz_class> cache;
};

struct Sweep {
    std::vector<Level> levels;
    std::vector<mpz_class> current;
    mpz_class constant = 1;
    size_t cells = 0, entries = 0;
    Budget &budget;
    explicit Sweep(Budget &work) : budget(work) {}

    bool add(const Histogram &h) {
        if (h.size() == 1) {
            // The empty independent set always has positive mass.
            constant *= h.at(0);
            return true;
        }
        const unsigned factor = current.size();
        current.push_back(h.at(0));
        Mask all = 0;
        for (const auto &[mask, mass] : h) all |= mask;
        levels[std::countr_zero(all)].complete.push_back(factor);
        for (unsigned i = std::countr_zero(all); i < levels.size(); ++i)
            levels[i].live.push_back(factor);

        // Allocate only occupied windows. Never allocate a 2^rows table.
        std::vector<unsigned> widths(levels.size());
        for (const auto &[mask, mass] : h) {
            if (!mask) continue;
            const unsigned i = std::countr_zero(mask);
            for (unsigned j = i; j + 1 < std::bit_width(mask); ++j) levels[j].crossing = true;
            widths[i] = std::max(widths[i], unsigned(std::bit_width(mask)) - i);
        }
        for (unsigned i = 0; i < widths.size(); ++i) {
            if (!widths[i]) continue;
            if (widths[i] > 18) return false;
            const unsigned count = 1u << (widths[i] - 1);
            cells += count;
            if (cells > 500'000) return false;
            budget.charge(uint64_t(count) * widths[i]);
            levels[i].changes.push_back({factor, std::vector<mpz_class>(count)});
        }
        for (const auto &[mask, mass] : h) {
            if (!mask) continue;
            const unsigned i = std::countr_zero(mask);
            levels[i].changes.back().table[mask >> (i + 1)] = mass;
        }
        for (unsigned i = 0; i < widths.size(); ++i) {
            if (!widths[i]) continue;
            auto &t = levels[i].changes.back().table;
            for (unsigned bit = 1; bit < t.size(); bit <<= 1)
                for (unsigned j = 0; j < t.size(); ++j)
                    if (j & bit) t[j] += t[j ^ bit];
        }
        return true;
    }

    // Subtract the branch forbidding each row: assignments missing it
    // cancel. Pull a completed factor out of the remaining lower-bit sum.
    // The two branches use separate scratch integers at each depth.
    void sum(unsigned depth, Mask higher, mpz_class &out) {
        if (!depth) {
            out = 1;
            return;
        }
        auto &level = levels[depth - 1];
        budget.charge(5 + level.changes.size() * 4 + level.complete.size() * 8);
        // Where no support straddles the cut, all higher choices affect
        // lower factors only through their current sums. Merge exactly
        // equal vectors. Discarding the cache only loses this shortcut.
        std::vector<mpz_class> key;
        if (!level.crossing && depth >= 7 && entries < 500'000) {
            budget.charge(10 + 16 * level.live.size());
            key.reserve(level.live.size());
            for (auto f : level.live) key.push_back(current[f]);
            if (auto found = level.cache.find(key); found != level.cache.end()) {
                out = found->second;
                return;
            }
        }
        sum(depth - 1, higher << 1, level.no);
        for (unsigned f : level.complete) level.no *= current[f];
        for (const auto &d : level.changes) current[d.factor] += d.at(higher);
        sum(depth - 1, (higher << 1) | 1, level.yes);
        for (unsigned f : level.complete) level.yes *= current[f];
        for (const auto &d : level.changes) current[d.factor] -= d.at(higher);
        out = level.yes - level.no;
        if (!key.empty()) {
            entries += key.size() + 16;
            level.cache.emplace(std::move(key), out);
        }
    }
};

std::optional<mpq_class> solve(const ArjunNS::SimplifiedCNF &f, bool weighted, Budget &budget,
                               unsigned &rows) {
    const unsigned n = f.nVars();
    const auto &clauses = f.get_clauses();
    if (n > 2048 || clauses.size() > 100'000 || clauses.empty()) return {};
    std::vector<Variables> edges(n), needs;
    std::vector<int> fixed(n, -1);
    for (const auto &c : clauses) {
        if (c.empty() || c.size() > n) return {};
        budget.charge(c.size() + 1);
        if (c[0].sign()) {
            if (c.size() != 2 || !c[1].sign()) return {};
            const unsigned u = c[0].var(), v = c[1].var();
            if (u == v) return {};
            edges[u].push_back(v);
            edges[v].push_back(u);
        } else {
            if (needs.size() == projected::width) return {};
            auto &row = needs.emplace_back();
            for (auto l : c) {
                if (l.sign()) return {};
                row.push_back(l.var());
            }
        }
    }
    if (needs.empty() || needs.size() == clauses.size()) return {};

    std::vector<bool> shown(n);
    for (auto v : f.get_sampl_vars()) shown[v] = true;
    std::vector<Price> price(n);
    mpz_class denominator = 1;
    unsigned bits = n;
    for (const auto &[v, w] : f.get_weights()) {
        auto *p = dynamic_cast<const ArjunNS::FMpq *>(w.pos.get());
        auto *q = dynamic_cast<const ArjunNS::FMpq *>(w.neg.get());
        if (!weighted || !p || !q || p->val <= 0 || q->val <= 0) return {};
        if (!shown[v] && (p->val != 1 || q->val != 1)) return {};
        for (auto *r : {p, q})
            if (mpz_size(r->val.get_num_mpz_t()) > 64 || mpz_size(r->val.get_den_mpz_t()) > 64)
                return {};
        mpz_class scale;
        mpz_lcm(scale.get_mpz_t(), p->val.get_den_mpz_t(), q->val.get_den_mpz_t());
        auto &a = price[v];
        a.on = p->val.get_num() * (scale / p->val.get_den());
        a.off = q->val.get_num() * (scale / q->val.get_den());
        bits += std::max(mpz_sizeinbase(a.on.get_mpz_t(), 2), mpz_sizeinbase(a.off.get_mpz_t(), 2)) - 1;
        if (bits > 4096) return {};
        denominator *= scale;
    }

    if (f.get_projected() || f.get_sampl_vars().size() < n) {
        rows = needs.size();
        std::stable_sort(needs.begin(), needs.end(),
                         [](const auto &a, const auto &b) { return a.size() < b.size(); });
        auto total = budget.limited(300'000'000, [&](Budget &work) {
            return projected::count(edges, needs, shown, price, work);
        });
        if (!total) return {};
        mpq_class result(*total, denominator);
        result.canonicalize();
        return result;
    }

    // Propagate monotone requirements before choosing the subset order.
    bool changed;
    do {
        changed = false;
        for (auto &row : needs) {
            if (row.empty()) continue;
            budget.charge(row.size());
            if (std::any_of(row.begin(), row.end(), [&](auto v) { return fixed[v] == 1; })) {
                row.clear();
                continue;
            }
            std::erase_if(row, [&](auto v) { return fixed[v] == 0; });
            if (row.empty()) return mpq_class(0);
            if (row.size() != 1) continue;
            const unsigned v = row.front();
            fixed[v] = 1;
            for (unsigned u : edges[v]) {
                if (fixed[u] == 1) return mpq_class(0);
                fixed[u] = 0;
            }
            row.clear();
            changed = true;
        }
    } while (changed);
    std::erase_if(needs, [](const auto &r) { return r.empty(); });
    rows = needs.size();
    if (rows > 30) return {};

    // Put the cheapest changes in the most frequently visited levels.
    std::sort(needs.begin(), needs.end(), [](const auto &a, const auto &b) { return a.size() < b.size(); });
    std::vector<Mask> hits(n);
    for (unsigned i = 0; i < rows; ++i)
        for (auto v : needs[i]) hits[v] |= Mask(1) << i;

    Sweep sweep(budget);
    sweep.levels.resize(rows);
    std::vector<int> index(n, -1);
    // Expensive local independent-set enumeration has a separate cap.
    for (unsigned v = 0; v < n; ++v) {
        if (fixed[v] >= 0) {
            sweep.constant *= fixed[v] ? price[v].on : price[v].off;
            continue;
        }
        if (index[v] >= 0) continue;
        Variables vars{v};
        index[v] = 0;
        for (size_t j = 0; j < vars.size(); ++j) {
            for (unsigned u : edges[vars[j]]) {
                if (fixed[u] >= 0 || index[u] >= 0) continue;
                if (vars.size() == 63) return {};
                index[u] = int(vars.size());
                vars.push_back(u);
            }
        }
        Block block;
        for (unsigned x : vars) {
            uint64_t mask = 0;
            for (unsigned y : edges[x])
                if (fixed[y] < 0) mask |= uint64_t(1) << index[y];
            block.conflict.push_back(mask);
            block.hits.push_back(hits[x]);
            block.price.push_back(price[x]);
        }
        block.visit((uint64_t(1) << vars.size()) - 1, 0, 1, budget);
        if (!sweep.add(block.histogram)) return {};
    }
    mpz_class total;
    sweep.sum(rows, 0, total);
    total *= sweep.constant;
    mpq_class result(total, denominator);
    result.canonicalize();
    return result;
}
} // namespace

std::optional<mpq_class> exclusions(const ArjunNS::SimplifiedCNF &f, bool weighted,
                                    uint64_t limit, uint64_t &used, unsigned &rows) {
    Budget budget(limit);
    std::optional<mpq_class> value;
    try {
        value = solve(f, weighted, budget, rows);
    } catch (const circuit::OutOfBudget &) {
    }
    used = budget.used();
    return value;
}

} // namespace GanakInt::coverage
