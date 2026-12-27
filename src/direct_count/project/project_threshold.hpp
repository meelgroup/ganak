// SPDX-License-Identifier: MIT
#pragma once
#include "project_reorder.hpp"
#include <array>
#include <bit>
#include <set>

namespace GanakInt::project_enum::threshold {

// After substituting the signed aliases, keep a small cut between the
// projection and the hidden CNF. A test is a threshold over projected
// literals. It either forces a hidden output to its exact value or is a
// clause on the projection, in which case it must be true.
struct Test {
    std::vector<Lit> inputs;
    unsigned required;
    std::optional<uint32_t> output;
};
struct Cut {
    Rows hidden;
    std::vector<Test> tests;
};
struct Stats {
    size_t outputs = 0, peak = 0, queries = 0;
};
constexpr size_t max_tests = 24, max_outputs = 10, max_states = 150'000;

// Use signed pairs of binary clauses as equality proofs. Names in the
// substitution table refer to positions in show, not variable numbers.
using Names = std::vector<std::optional<Lit>>;
inline Names aliases(const Network &net) {
    Names projected(net.n);
    for (unsigned i = 0; i < net.show.size(); ++i)
        projected[net.show[i]] = Lit(i, false);
    Names names = projected;
    std::map<std::pair<uint32_t, Lit>, unsigned> directions;
    for (const auto &row : net.rows) {
        if (row.size() != 2)
            continue;
        Lit a = row[0], b = row[1];
        if (!projected[a.var()])
            std::swap(a, b);
        if (!projected[a.var()] || projected[b.var()])
            continue;
        const Lit match = *projected[a.var()] ^ (a.sign() == b.sign());
        auto &seen = directions[{b.var(), match}];
        seen |= 1U << b.sign();
        if (seen == 3)
            names[b.var()] = match;
    }
    return names;
}

inline void check_size(const Network &net) {
    if (net.n > 65536 || net.rows.size() > 65536 || net.rules.size() > 8192)
        throw Decline{};
}

// A different numbering can expose one direction of a small gate in
// the hidden circuit, or leave clauses already satisfied by units.
// Restore each short implication as a conjunction of ordinary clauses.
// At least k hits implies head iff every k-subset implies head.
inline void restore_hidden_rules(Network &net, circuit::Budget &budget) {
    check_size(net);
    budget.charge(4ULL * net.n + 20ULL * net.rows.size());
    const auto names = aliases(net);
    std::vector<std::optional<bool>> units(net.n);
    for (const auto &row : net.rows)
        if (row.size() == 1)
            units[row[0].var()] = !row[0].sign();
    std::erase_if(net.rules, [&](const Threshold &r) {
        const auto n = r.inputs.size();
        budget.charge(n + 1);
        if (n > 8 || std::all_of(r.inputs.begin(), r.inputs.end(), [&](auto l) {
            return names[l / 2] || units[l / 2];
        }))
            return false;
        budget.charge((1U << n) * (n + 2));
        for (unsigned subset = 0; subset < (1U << n); ++subset) {
            if (unsigned(std::popcount(subset)) != r.k)
                continue;
            if (net.rows.size() >= 65536)
                throw Decline{};
            auto &row = net.rows.emplace_back();
            row.push_back(Lit::toLit(r.target));
            for (unsigned i = 0; i < n; ++i)
                if (subset & (1U << i))
                    row.push_back(~Lit::toLit(r.inputs[i]));
        }
        return true;
    });
    std::erase_if(net.rows, [&](const auto &row) {
        budget.charge(row.size() + 1);
        return row.size() > 1 && std::any_of(row.begin(), row.end(), [&](auto l) {
            return units[l.var()] && *units[l.var()] != l.sign();
        });
    });
}

inline Cut split(const Network &net, circuit::Budget &budget, Stats &stats) {
    check_size(net);
    budget.charge(net.n + 8 * net.rows.size());
    const auto names = aliases(net);
    Cut cut;
    std::vector<bool> live(net.n);
    std::vector<std::optional<bool>> units(net.n);
    for (const auto &row : net.rows) {
        budget.charge(2 * row.size());
        std::set<Lit> visible;
        bool tautology = false;
        for (auto l : row) {
            if (!names[l.var()])
                continue;
            const Lit x = *names[l.var()] ^ l.sign();
            tautology |= visible.contains(~x);
            visible.insert(x);
        }
        if (tautology)
            continue;
        if (visible.empty()) {
            cut.hidden.push_back(row);
            for (auto l : row)
                live[l.var()] = true;
            if (row.size() == 1)
                units[row[0].var()] = !row[0].sign();
        } else {
            for (auto l : row)
                if (!names[l.var()])
                    throw Decline{};
            cut.tests.push_back({{visible.begin(), visible.end()}, 1, {}});
            if (cut.tests.size() > max_tests)
                throw Decline{};
        }
    }

    // Only independent, fully defined heads may disappear. Even an unused
    // head must have a consistent definition, and no head can feed another
    // rule unless the input was fixed by a unit or signed alias.
    std::vector<bool> defined(net.n);
    for (size_t i = 0; i < net.rules.size(); i += 2) {
        const auto &rule = net.rules[i];
        const auto v = rule.target / 2;
        budget.charge(20 * rule.inputs.size() + 1);
        if (i + 1 == net.rules.size() || names[v] || defined[v] || !complementary(rule, net.rules[i + 1]))
            throw Decline{};
        defined[v] = true;
        Test test{{}, rule.k, rule.target};
        for (auto code : rule.inputs) {
            const Lit input = Lit::toLit(code);
            const auto u = input.var();
            if (names[u])
                test.inputs.push_back(*names[u] ^ input.sign());
            else if (!units[u])
                throw Decline{};
            else if (*units[u] != input.sign() && test.required)
                --test.required;
        }
        // Check the inputs even for an unused rule. A cyclic set of
        // definitions can be inconsistent despite having no outside uses.
        if (!live[v])
            continue;
        if (++stats.outputs > max_outputs || cut.tests.size() == max_tests || test.inputs.size() > max_show)
            throw Decline{};
        cut.tests.push_back(std::move(test));
    }
    return cut;
}

// A prefix only matters through the number of further hits each test
// needs. Once an outcome is forced, every prefix with that outcome shares
// one state. Counts remain distinct from mass even for zero or signed weights.
using State = std::array<uint8_t, max_tests>;
constexpr uint8_t impossible = 255;
struct Tally {
    mpz_class count = 0, numerator = 0;
};
using Table = std::map<State, Tally>;

inline Table states(const Cut &cut, const ScaledPrices &prices, circuit::Budget &budget, Stats &stats) {
    std::vector<std::array<State, 2>> hit(prices.values.size());
    State need{}, remaining{};
    for (unsigned j = 0; j < cut.tests.size(); ++j) {
        const auto &t = cut.tests[j];
        remaining[j] = t.inputs.size();
        need[j] = t.required > remaining[j] ? impossible : t.required;
        for (auto l : t.inputs)
            ++hit[l.var()][!l.sign()][j];
    }
    // Bound the combined size of integer numerators as well as the state count.
    const size_t capacity = std::min(max_states, (size_t(64) << 20) / (64 + prices.bits / 8));
    Table current{{need, {1, 1}}};
    for (unsigned i = 0; i < hit.size(); ++i) {
        budget.charge(current.size() * (50 + 4 * cut.tests.size()));
        for (unsigned j = 0; j < cut.tests.size(); ++j)
            remaining[j] -= hit[i][0][j] + hit[i][1][j];
        Table next;
        for (const auto &[state, total] : current) {
            for (unsigned bit : {0U, 1U}) {
                State key = state;
                bool rejected = false;
                for (unsigned j = 0; j < cut.tests.size(); ++j) {
                    const int missing = int(state[j]) - hit[i][bit][j];
                    key[j] = missing > remaining[j] ? impossible : std::max(missing, 0);
                    if (key[j] == impossible && !cut.tests[j].output) {
                        rejected = true;
                        break;
                    }
                }
                if (rejected)
                    continue;
                auto &sum = next[key];
                if (next.size() > capacity)
                    throw Decline{};
                sum.count += total.count;
                sum.numerator += total.numerator * prices.values[i][bit];
            }
        }
        stats.peak = std::max(stats.peak, next.size());
        current.swap(next);
    }
    return current;
}

inline Result count_cut(const Network &net, const ScaledPrices &prices, circuit::Budget &budget,
                        Stats &stats) {
    const auto cut = split(net, budget, stats);
    const auto table = states(cut, prices, budget, stats);
    Result result;
    mpz_class numerator = 0;
    for (const auto &[key, total] : table) {
        std::vector<Lit> assumptions;
        for (unsigned j = 0; j < cut.tests.size(); ++j) {
            const auto output = cut.tests[j].output;
            if (output)
                assumptions.push_back(Lit::toLit(*output) ^ (key[j] != 0));
        }
        ++stats.queries;
        const auto answer = Search(cut.hidden, {}, {}, budget).count(net.n, assumptions);
        if (!answer)
            throw Decline{};
        if (answer->models != 0) {
            result.models += total.count;
            numerator += total.numerator;
        }
    }
    result.mass = prices.mass(numerator);
    return result;
}

template <class Formula>
std::optional<Result> count(const Formula &f, const std::vector<Price> &prices, circuit::Budget &budget,
                            Stats &stats) try {
    const auto &show = f.get_sampl_vars();
    if (!eligible_network(f))
        return {};
    auto network = reduction::reduce(f.get_clauses(), f.nVars(), show, budget);
    if (!network) {
        // With a small cut, a useful boundary can have modest fanout.
        // The retry shares the budget and keeps the original show positions.
        network = reduction::retry(f.get_clauses(), f.nVars(), show, budget, 12);
        if (!network)
            return {};
        restore_hidden_rules(*network, budget);
    }
    return count_cut(*network, ScaledPrices(show, prices), budget, stats);
} catch (const circuit::OutOfBudget &) {
    return {};
} catch (const Decline &) {
    return {};
}
} // namespace GanakInt::project_enum::threshold
