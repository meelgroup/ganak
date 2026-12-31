// SPDX-License-Identifier: MIT
#include "count.hpp"

#if defined(__SIZEOF_INT128__)
#include "../circuit/inline.hpp"
#include "domains.hpp"
#include "moments.hpp"
#include "incidence.hpp"
#include "obligations.hpp"
#include "pivot.hpp"
#endif

namespace GanakInt::coverage {
#if defined(__SIZEOF_INT128__)
namespace {
using namespace generic;
using Result = std::optional<mpz_class>;

// An ordinary crossing clause has a fixed truth value in each block.
// After the subset transform, table[T] counts local assignments whose
// satisfied rows are contained in T. Inclusion-exclusion keeps full covers.
mpz_class sum_covers(const System &system, Budget &budget) {
    if (system.rows > 16)
        return mixed::solve(system, budget);
    const unsigned size = 1u << system.rows;
    std::vector<mpz_class> products(size, 1);
    std::vector<unsigned> table(size);
    for (const auto &[histogram, copies] : system.types) {
        budget.charge(uint64_t(size) * (system.rows + copies));
        std::fill(table.begin(), table.end(), 0);
        // All partial sums are bounded by the 2^24 private assignments.
        for (auto [mask, mass] : histogram)
            table[unsigned(mask)] = unsigned(mass);
        for (unsigned bit = 1; bit < size; bit <<= 1)
            for (unsigned base = 0; base < size; base += 2 * bit)
                for (unsigned j = base; j < base + bit; ++j)
                    table[j + bit] += table[j];
        for (unsigned t = 0; t < size; ++t)
            for (unsigned i = 0; i < copies; ++i)
                products[t] *= table[t];
    }
    mpz_class answer = 0;
    for (unsigned t = 0; t < size; ++t) {
        if ((system.rows - std::popcount(t)) & 1)
            answer -= products[t];
        else
            answer += products[t];
    }
    return answer * system.independent;
}

// Prefer to keep clauses whose variables often occur together. This can
// isolate bridges even when every clause has the same width and polarity.
// The score only proposes a partition. separate() rechecks the entire CNF.
Cut cluster_cut(const CNF &cnf, Budget &budget) {
    DisjointSets sets(cnf.n + 1);
    std::vector<unsigned> sizes(cnf.n + 1, 1);
    // Unordered pairs, including diagonal entries for repeated literals.
    std::vector<unsigned> frequency(cnf.n * (cnf.n + 1) / 2);
    auto index = [](int a, int b) {
        unsigned x = std::abs(a), y = std::abs(b);
        if (x > y)
            std::swap(x, y);
        return (y - 1) * y / 2 + x - 1;
    };
    for (const auto &row : cnf.cls) {
        if (row.size() > max_cut_variables)
            continue;
        budget.charge(row.size() * row.size());
        for (unsigned j = 1; j < row.size(); ++j)
            for (unsigned i = 0; i < j; ++i)
                ++frequency[index(row[i], row[j])];
    }
    std::vector<std::pair<unsigned, unsigned>> order;
    for (unsigned id = 0; id < cnf.cls.size(); ++id) {
        const auto &row = cnf.cls[id];
        if (row.size() > max_cut_variables)
            continue;
        unsigned strength = 0;
        for (unsigned j = 1; j < row.size(); ++j)
            for (unsigned i = 0; i < j; ++i)
                strength += frequency[index(row[i], row[j])];
        if (strength > row.size() * (row.size() - 1) / 2)
            order.emplace_back(strength, id);
    }
    std::stable_sort(order.begin(), order.end(), [](auto a, auto b) { return a.first > b.first; });
    for (const auto &[score, id] : order) {
        const auto &row = cnf.cls[id];
        unsigned a = sets.find(std::abs(row.front()));
        for (int literal : row) {
            unsigned b = sets.find(std::abs(literal));
            if (a == b || sizes[a] + sizes[b] > max_cut_variables)
                continue;
            sizes[b] += sizes[a];
            sets.join(a, b);
            a = b;
        }
    }
    Cut cut;
    for (const auto &row : cnf.cls) {
        unsigned root = sets.find(std::abs(row.front()));
        cut.push_back(
            std::any_of(row.begin(), row.end(), [&](int l) { return sets.find(std::abs(l)) != root; }));
    }
    return cut;
}

// Joint moments support heterogeneous histograms. The two multiset
// counters need identical blocks, but can handle more rows than moments.
Result selectors(const Layout &layout, Budget &budget, std::string &method) {
    if (layout.blocks < 2 || layout.blocks > 32)
        return {};
    const auto system = decode(layout, budget);
    if (system.independent == 0) {
        method = "local contradiction";
        return 0;
    }
    const bool multiset = system.types.size() == 1 && layout.blocks <= 7;
    if (!multiset || !layout.wide) {
        try {
            auto result = mixed::solve(system, budget);
            method = "joint moments";
            return result;
        } catch (const Unsupported &) {
            if (!multiset)
                return {};
        }
    }
    const auto &[hist, copies] = *system.types.begin();
    mpz_class result;
    try {
        result = layout.wide ? domains::Cover(budget).run(hist, copies, system.rows)
                             : split::Counter(budget).run(hist, copies, system.rows);
        method = layout.wide ? "domain closure" : "pivot cover";
    } catch (const Unsupported &) {
        result = incidence::Counter(budget).run(hist, copies, system.rows);
        method = "incidence cover";
    }
    return result * system.independent;
}

Result attempt(const CNF &cnf, Budget &budget, std::string &method) {
    for (const Cut &cut : cnf.selectors) {
        try {
            auto layout = separate(cnf, cut, RowKind::Selector, budget);
            if (auto z = selectors(layout, budget, method))
                return z;
        } catch (const Unsupported &) {
        }
    }
    // Repeated conditional clauses can present a wide separator even
    // when just a few requests survive between consecutive blocks.
    try {
        auto trial = [&](Budget &work) { return obligations::Counter(work).run(cnf, method); };
        if (auto answer = budget.limited(100'000'000, trial))
            return answer;
    } catch (const Unsupported &) {
    } catch (const circuit::OutOfBudget &) {
        if (!budget.remaining())
            throw;
    }
    if (cnf.longest < 2 || cnf.n > 1024 || cnf.cls.size() > 10000)
        return {};
    auto try_cut = [&](const Cut &cut) -> Result {
        const auto candidates = std::count(cut.begin(), cut.end(), true);
        if (!candidates || candidates > max_fragment_rows || candidates + 2 > int(cnf.cls.size()))
            return {};
        try {
            auto layout = separate(cnf, cut, RowKind::Fragment, budget);
            need(layout.connected >= 2 && layout.blocks <= 32, "separator components");
            auto result = sum_covers(decode(layout, budget), budget);
            method = "clause separator";
            return result;
        } catch (const Unsupported &) {
            return {};
        }
    };
    Cut wide;
    if (cnf.longest >= 3) {
        for (const auto &row : cnf.cls)
            wide.push_back(row.size() == cnf.longest);
        if (auto answer = try_cut(wide))
            return answer;
    }
    auto clustered = cluster_cut(cnf, budget);
    return clustered == wide ? Result{} : try_cut(clustered);
}

} // namespace

Result count(unsigned n, const circuit::Clauses &rows, Budget &budget, std::string &method) try {
    method.clear();
    if (!budget.remaining() || !n || n > max_variables || rows.empty() || rows.size() > max_clauses)
        return {};
    size_t volume = 0;
    for (const auto &row : rows)
        if (row.size() > 128 || (volume += row.size()) > 2'000'000)
            return {};
    if (auto answer = attempt({n, rows, budget}, budget, method))
        return answer;
    // OR definitions can hide a bridge or join unrelated local blocks.
    // Their outputs have unique extensions, preserving the full count.
    if (auto reduced = circuit::inline_disjunction_tree(n, rows, budget)) {
        if (auto answer = attempt({reduced->n, reduced->clauses, budget}, budget, method)) {
            method = "inlined ORs, " + method;
            return answer;
        }
    }
    return {};
} catch (const Unsupported &) {
    return {};
}
#else
std::optional<mpz_class> count(unsigned, const circuit::Clauses &, circuit::Budget &, std::string &method) {
    method.clear();
    return {};
}
#endif

std::optional<mpz_class> count(unsigned n, const circuit::Clauses &rows, uint64_t work,
                               std::string &method, uint64_t *work_used) {
    return circuit::with_budget(work, method, work_used, [&](circuit::Budget &budget) {
        return count(n, rows, budget, method);
    });
}
} // namespace GanakInt::coverage
