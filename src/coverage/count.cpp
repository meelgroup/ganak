// SPDX-License-Identifier: MIT
#include "count.hpp"

#if defined(__SIZEOF_INT128__)
#include "../circuit/inline.hpp"
#include "domains.hpp"
#include "moments.hpp"
#include "obligations.hpp"

namespace GanakInt::coverage {
namespace {
using namespace generic;
using Result = std::optional<mpz_class>;

// An ordinary crossing clause has a fixed truth value in each block.
// After the subset transform, table[T] counts local assignments whose
// satisfied rows are contained in T. Inclusion-exclusion keeps full covers.
mpz_class sum_covers(const System &system, Budget &budget) {
    if (system.rows > 16)
        return mixed::solve(system, budget, true);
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
std::vector<bool> cluster_cut(const CNF &cnf, Budget &budget) {
    constexpr unsigned max_width = 18;
    DisjointSets sets(cnf.n + 1);
    std::vector<unsigned> sizes(cnf.n + 1, 1);
    std::vector<unsigned> frequency(size_t(cnf.n + 1) * (cnf.n + 1));
    auto index = [&](int a, int b) {
        int x = std::abs(a), y = std::abs(b);
        if (x > y)
            std::swap(x, y);
        return x * (cnf.n + 1) + y;
    };
    for (const auto &row : cnf.cls) {
        if (row.size() > max_width)
            continue;
        budget.charge(row.size() * row.size());
        for (unsigned j = 1; j < row.size(); ++j)
            for (unsigned i = 0; i < j; ++i)
                ++frequency[index(row[i], row[j])];
    }
    std::vector<std::pair<unsigned, unsigned>> order;
    for (unsigned id = 0; id < cnf.cls.size(); ++id) {
        const auto &row = cnf.cls[id];
        if (row.size() > max_width)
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
            if (a == b || sizes[a] + sizes[b] > max_width)
                continue;
            sizes[b] += sizes[a];
            sets.join(a, b);
            a = b;
        }
    }
    std::vector<bool> cut;
    for (const auto &row : cnf.cls) {
        unsigned root = sets.find(std::abs(row.front()));
        cut.push_back(
            std::any_of(row.begin(), row.end(), [&](int l) { return sets.find(std::abs(l)) != root; }));
    }
    return cut;
}

Result attempt(const CNF &cnf, Budget &budget, std::string &method) {
    for (unsigned threshold : {2u, 1u}) {
        try {
            auto layout = extract(cnf, threshold, budget);
            auto blocks = std::count_if(layout.parts.begin(), layout.parts.end(),
                                        [](const auto &part) { return !part.second.rows.empty(); });
            need(blocks >= 2 && blocks <= 32, "block limit");
            const bool wide = std::any_of(layout.parts.begin(), layout.parts.end(),
                                          [](const auto &part) { return part.second.local.size() > 24; });
            const auto system = wide ? domains::decode_wide(layout, budget) : decode(layout, budget);
            if (system.independent == 0) {
                method = "local contradiction";
                return 0;
            }
            if (wide && system.types.size() == 1 && blocks <= 7) {
                const auto &[hist, copies] = *system.types.begin();
                auto result = domains::Cover(budget).run(hist, copies, system.rows);
                result *= system.independent;
                method = "domain closure";
                return result;
            }
            try {
                auto result = mixed::solve(system, budget);
                method = "joint moments";
                return result;
            } catch (const Unsupported &) {
                if (system.types.size() != 1)
                    continue;
            }
            const auto &[hist, copies] = *system.types.begin();
            auto result = split::Counter(budget).run({copies, system.rows, hist});
            method = "pivot cover";
            result *= system.independent;
            return result;
        } catch (const Unsupported &) {
        }
    }
    // Repeated conditional clauses can present a wide separator even
    // when just a few requests survive between consecutive blocks.
    try {
        if (auto answer = obligations::Counter(budget).run(cnf, method))
            return answer;
    } catch (const Unsupported &) {
    }
    if (cnf.n > 1024 || cnf.cls.size() > 10000)
        return {};
    size_t longest = 0;
    for (const auto &row : cnf.cls)
        longest = std::max(longest, row.size());
    auto try_cut = [&](const std::vector<bool> &cut) -> Result {
        const auto candidates = std::count(cut.begin(), cut.end(), true);
        if (!candidates || candidates > 60 || candidates + 2 > int(cnf.cls.size()))
            return {};
        try {
            auto layout = separate(cnf, cut, budget);
            unsigned connected = 0, blocks = 0;
            for (const auto &[id, p] : layout.parts)
                if (!p.rows.empty()) {
                    ++blocks;
                    connected += p.local.size() >= 2;
                }
            need(connected >= 2 && blocks <= 32, "separator components");
            auto result = sum_covers(decode(layout, budget), budget);
            method = "clause separator";
            return result;
        } catch (const Unsupported &) {
            return {};
        }
    };
    if (longest >= 3) {
        std::vector<bool> wide;
        for (const auto &row : cnf.cls)
            wide.push_back(row.size() == longest);
        if (auto answer = try_cut(wide))
            return answer;
    }
    return try_cut(cluster_cut(cnf, budget));
}

Result run(const CNF &cnf, Budget &budget, std::string &method) {
    size_t volume = 0;
    for (const auto &row : cnf.cls) {
        if (row.empty() || row.size() > 128 || (volume += row.size()) > 2000000)
            return {};
        budget.charge(row.size() + 1);
        for (int lit : row)
            if (!lit || lit < -int(cnf.n) || lit > int(cnf.n))
                return {};
    }
    if (auto answer = attempt(cnf, budget, method))
        return answer;
    // OR definitions can hide a bridge or join unrelated local blocks.
    // Their outputs have unique extensions, preserving the full count.
    if (auto reduced = circuit::inline_disjunction_tree(cnf.n, cnf.cls, budget)) {
        if (auto answer = attempt({reduced->n, reduced->clauses}, budget, method)) {
            method = "inlined ORs, " + method;
            return answer;
        }
    }
    return {};
}
} // namespace

Result count(unsigned variables, const circuit::Clauses &clauses, uint64_t work, std::string &method,
             uint64_t *work_used) {
    method.clear();
    Budget budget(work);
    Result answer;
    try {
        if (work && variables && variables <= max_variables && !clauses.empty() && clauses.size() <= max_clauses)
            answer = run({variables, clauses}, budget, method);
    } catch (const circuit::OutOfBudget &) {
        method = "work limit";
    } catch (const std::bad_alloc &) {
    }
    if (work_used)
        *work_used = budget.used();
    return answer;
}
} // namespace GanakInt::coverage
#else
namespace GanakInt::coverage {
std::optional<mpz_class> count(unsigned, const circuit::Clauses &, uint64_t, std::string &method,
                               uint64_t *work_used) {
    method.clear();
    if (work_used)
        *work_used = 0;
    return {};
}
} // namespace GanakInt::coverage
#endif
