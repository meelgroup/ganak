// SPDX-License-Identifier: MIT
#include "problem.hpp"

#include <map>

namespace GanakInt::finite_domain {
namespace {
using circuit::Clause;
using circuit::var_of;
constexpr unsigned max_vars = 1024;

unsigned slot(int x) { return 2 * (var_of(x) - 1) + (x < 0); }

// All original clauses participate in propagation. A certified choice
// clause also supplies a disjoint, exhaustive set of branches. No global
// orientation or partition is needed, even for opposite signs in two rows.
struct Choices {
    Budget &budget;
    struct Row {
        const Clause *clause;
        size_t impact = 0;
    };
    std::vector<Row> rows;
    std::vector<const Clause *> side;
    std::vector<std::vector<const Clause *>> falsified;
    std::vector<int> value, trail;
    using Key = std::vector<Word>;
    std::map<Key, mpz_class> memo;
    uint64_t hits = 0;

    Choices(unsigned n, Budget &b) : budget(b), falsified(2 * n), value(n + 1) {}

    bool assign(int x) {
        int &v = value[var_of(x)];
        if (v) return v == x;
        v = x;
        trail.push_back(x);
        return true;
    }

    bool propagate(size_t head) {
        while (head < trail.size()) {
            for (auto c : falsified[slot(trail[head++])]) {
                budget.charge(1 + c->size());
                int unit = 0;
                bool open = false;
                for (int x : *c) {
                    int v = value[var_of(x)];
                    if (v == x || (!v && unit)) {
                        open = true; // satisfied or at least two unset
                        break;
                    }
                    if (!v) unit = x;
                }
                if (!open && (!unit || !assign(unit))) return false;
            }
        }
        return true;
    }

    mpz_class solve() {
        const Clause *best = nullptr;
        size_t width = value.size(), impact = 0;
        for (auto [c, score] : rows) {
            budget.charge(1 + c->size());
            size_t live = 0;
            for (int x : *c) live += !value[var_of(x)];
            if (live && (live < width || (live == width && score > impact))) {
                best = c;
                width = live;
                impact = score;
            }
        }
        // Every used variable occurs in a choice. At propagation fixpoint
        // a satisfied choice has no unset member, by its binary exclusions.
        if (!best) return 1;
        // A dense implication network can force most remaining choices
        // after a few decisions. Avoid building huge keys in that case.
        if (side.size() > 4096) return branch(*best);

        // Equal unset sets leave identical residual choices and binaries.
        // A binary with one assigned endpoint is satisfied, since otherwise
        // propagation would have assigned the other one. For each other
        // clause, record whether a true literal has already discharged it.
        const size_t words = (value.size() + side.size() + 63) / 64;
        budget.charge(value.size() + words * (2 + std::bit_width(memo.size())));
        Key key(words);
        auto mark = [&](size_t i) { key[i / 64] |= bit(i % 64); };
        for (size_t i = 1; i < value.size(); ++i)
            if (!value[i]) mark(i);
        for (size_t i = 0; i < side.size(); ++i) {
            budget.charge(1 + side[i]->size());
            for (int x : *side[i])
                if (value[var_of(x)] == x) {
                    mark(value.size() + i);
                    break;
                }
        }
        if (auto it = memo.find(key); it != memo.end()) {
            ++hits;
            return it->second;
        }

        mpz_class total = branch(*best);
        if (memo.size() < 32768) memo.emplace(std::move(key), total);
        return total;
    }

    mpz_class branch(const Clause &row) {
        mpz_class total = 0;
        const size_t top = trail.size();
        for (int x : row) {
            if (value[var_of(x)]) continue;
            assign(x);
            if (propagate(top)) total += solve();
            while (trail.size() > top) {
                value[var_of(trail.back())] = 0;
                trail.pop_back();
            }
        }
        return total;
    }
};
} // namespace

Result count_choices(unsigned n, const Clauses &cs, Budget &budget, std::string &detail) {
    if (n > max_vars || cs.size() > 200000) return {};
    budget.charge(cs.size() + n);
    size_t binary = 0, wide = 0;
    for (const auto &c : cs) {
        if (c.empty()) return mpz_class(0);
        binary += c.size() == 2;
        wide += c.size() >= 3;
    }
    if (binary < 3 || !wide) return {};
    budget.charge(64 * n + binary);
    std::vector<std::bitset<2 * max_vars>> excluded(2 * n);
    for (const auto &c : cs)
        if (c.size() == 2) {
            excluded[slot(-c[0])].set(slot(-c[1]));
            excluded[slot(-c[1])].set(slot(-c[0]));
        }

    Choices search(n, budget);
    std::vector<bool> covered(n + 1);
    auto exact = [&](const Clause &c) {
        for (size_t i = 1; i < c.size(); ++i) {
            budget.charge(i);
            for (size_t j = 0; j < i; ++j)
                if (!excluded[slot(c[i])][slot(c[j])]) return false;
        }
        return true;
    };
    for (const auto &c : cs) {
        budget.charge(2 * c.size() + 1);
        for (int x : c) search.falsified[slot(-x)].push_back(&c);
        if (c.size() == 1 && !search.assign(c[0])) return mpz_class(0);
        if (c.size() < 3) continue;
        if (exact(c)) {
            search.rows.push_back({&c});
            for (int x : c) covered[var_of(x)] = true;
        } else {
            search.side.push_back(&c);
        }
    }
    unsigned free = 0;
    for (unsigned v = 1; v <= n; ++v)
        if (!covered[v]) {
            if (!search.falsified[slot(v)].empty() || !search.falsified[slot(-int(v))].empty())
                return {};
            ++free;
        }
    // Break minimum-width ties in favor of likely propagation. Count
    // occurrences falsified by choosing each member of a row. In particular
    // a frequent antecedent scores above a passive consequent.
    for (auto &row : search.rows) {
        budget.charge(1 + row.clause->size());
        for (int x : *row.clause) row.impact += search.falsified[slot(x)].size();
    }
    mpz_class answer = search.propagate(0) ? search.solve() : mpz_class(0);
    detail = "choices rows=" + std::to_string(search.rows.size()) + " side=" +
             std::to_string(search.side.size()) + " hits=" + std::to_string(search.hits);
    return answer << free;
}
} // namespace GanakInt::finite_domain
