// SPDX-License-Identifier: MIT
#include "src/direct_count/priced/count.hpp"
#include "src/direct_count/placement/placement_count.hpp"

#include <algorithm>
#include <climits>
#include <numeric>
#include <iostream>
#include <random>
#include <stdexcept>

namespace {
using namespace GanakInt::priced;
using GanakInt::circuit::Budget;
using GanakInt::circuit::Clause;
using GanakInt::circuit::Clauses;
using GanakInt::circuit::Projection;

void check(bool ok, const std::string &message) {
    if (!ok)
        throw std::runtime_error(message);
}

Prices units(unsigned n) { return Prices(n + 1, {Price{1, 0}, Price{1, 0}}); }

Price multiply(const Price &x, const Price &y) {
    return {x.real * y.real - x.imag * y.imag, x.real * y.imag + x.imag * y.real};
}

// Enumerate full witnesses, deduplicate their restrictions, then sum
// directly in rational complex arithmetic.
Answer oracle(const Clauses &rows, const Projection &visible, const Prices &prices) {
    const unsigned n = unsigned(visible.size() - 1);
    check(n <= 12, "oracle bound");
    unsigned mask = 0;
    for (unsigned v = 1; v <= n; ++v)
        mask |= unsigned(visible[v]) << (v - 1);
    std::vector<bool> seen(1u << n);
    Answer answer{{0, 0}, false};
    for (unsigned m = 0; m < seen.size(); ++m) {
        if (seen[m & mask])
            continue;
        auto satisfied = [&](const Clause &row) {
            for (int x : row)
                if (((m >> (std::abs(x) - 1)) & 1U) == unsigned(x > 0))
                    return true;
            return false;
        };
        if (!std::all_of(rows.begin(), rows.end(), satisfied))
            continue;
        seen[m & mask] = true;
        answer.feasible = true;
        Price term{1, 0};
        for (unsigned v = 1; v <= n; ++v)
            if (visible[v])
                term = multiply(term, prices[v][(m >> (v - 1)) & 1u]);
        answer.total.real += term.real;
        answer.total.imag += term.imag;
    }
    return answer;
}

uint64_t compare(const Clauses &rows, const Projection &visible, const Prices &prices, const Answer &expected,
                 const std::string &method = "", uint64_t limit = default_work) {
    Budget budget(limit);
    std::string detail;
    auto answer = count(unsigned(visible.size() - 1), rows, visible, prices, budget, detail);
    check(answer.has_value(), "unexpected decline " + detail + " for n=" + std::to_string(visible.size() - 1) +
                                  " at " + std::to_string(budget.used()) + " expected " + method);
    check(answer->feasible == expected.feasible && answer->total.real == expected.total.real &&
              answer->total.imag == expected.total.imag,
          "incorrect count " + detail);
    check(detail.starts_with(method), "unexpected method " + detail);
    return budget.used();
}

void tiny() {
    compare({}, {0}, units(0), {{1, 0}, true});
    compare({{}}, {0}, units(0), {{0, 0}, false});
    compare({{1}, {-1}}, {0, 1}, units(1), {{0, 0}, false});
    compare({{1, 2}, {-1, -2}}, {0, 0, 0}, units(2), {{1, 0}, true});
    Prices p = units(4);
    p[1] = {Price{-2, 1}, Price{2, -1}};
    // The true assignment has more hidden witnesses than the false one.
    compare({{1, 2}}, {0, 1, 0, 0, 0}, p, {{0, 0}, true});
    p[1][1] = {0, 0};
    compare({{1}, {-1, 2}}, {0, 1, 0, 0, 0}, p, {{0, 0}, true});
    compare({{1, -1, 2}, {-1, -1}}, {0, 1, 0, 0, 0}, p, {{-2, 1}, true});
}

void random_oracle() {
    std::mt19937 gen(15467);
    auto pick = [&](unsigned maximum) { return unsigned(gen() % maximum); };
    auto rational = [&]() {
        mpq_class q(int(pick(11)) - 5, 1 + pick(7));
        q.canonicalize();
        return q;
    };
    for (unsigned trial = 0; trial < 1800; ++trial) {
        unsigned n = 1 + pick(9);
        Projection visible(n + 1);
        auto p = units(n);
        for (unsigned v = 1; v <= n; ++v) {
            visible[v] = trial % 4 == 0 || (trial % 9 != 0 && pick(2));
            if (visible[v])
                for (auto &price : p[v])
                    price = {rational(), trial % 3 ? rational() : 0};
        }
        Clauses rows(pick(15));
        for (auto &row : rows) {
            unsigned k = 1 + pick(n + 1);
            for (unsigned i = 0; i < k; ++i) {
                int v = int(1 + pick(n));
                row.push_back(pick(2) ? v : -v);
            }
        }
        if (trial % 5 == 0) {
            Clause row;
            for (int v = 1; v <= int(n); ++v)
                row.push_back(pick(2) ? v : -v);
            std::shuffle(row.begin(), row.end(), gen);
            rows.push_back(row);
        }
        compare(rows, visible, p, oracle(rows, visible, p));
    }
}

void bounded_width() {
    // All nonempty subsets for one long positive disjunction.
    constexpr int n = 1000;
    Clause long_clause;
    for (int v = 1; v <= n; ++v)
        long_clause.push_back(v);
    Projection visible(n + 1, 1);
    visible[0] = 0;
    Prices p = units(n);
    compare({long_clause}, visible, p, {{(mpz_class(1) << n) - 1, 0}, true}, "priced width=");
    // One free witness can satisfy the entire clause for every restriction.
    visible[n] = 0;
    compare({long_clause}, visible, p, {{mpz_class(1) << (n - 1), 0}, true}, "priced width=");
    visible[n] = 1;
    Clauses path;
    mpz_class prev = 1, total = 1;
    for (int v = 1; v <= n; ++v) {
        if (v > 1)
            path.push_back({1 - v, -v});
        p[v][1] = {2, 0};
        mpz_class next = total + 2 * prev;
        prev = total;
        total = next;
    }
    const Answer expected{{total, 0}, true};
    auto used = compare(path, visible, p, expected, "priced width=1 ");
    check(compare(path, visible, p, expected, "priced width=1 ", used) == used, "work changed");
    Budget short_budget(used - 1);
    std::string detail;
    check(!count(n, path, visible, p, short_budget, detail), "incomplete result escaped");
}

void gate_chain() {
    // Two encodings of the same disjunction over priced visible inputs.
    // The second introduces existential outputs and three witnesses per
    // satisfying tuple. Only deterministic outputs may be promoted.
    constexpr int k = 48, n = k * 2 + 1;
    Projection visible(n + 1);
    auto p = units(n);
    mpz_class total = 1;
    int a = -1;
    Clause flat{a};
    Clauses gates;
    for (int v = 1; v <= k; ++v) {
        visible[v] = 1;
        p[v][1] = {2, 0};
        total *= 3;
        if (v == 1)
            continue;
        flat.push_back(v);
        const int t = k + v - 1;
        gates.push_back({-a, t});
        gates.push_back({-v, t});
        gates.push_back({a, v, -t});
        a = t;
    }
    gates.push_back({a});
    gates.push_back({-a, n - 1, n});
    const Answer expected{{total - 2, 0}, true};
    compare({flat}, visible, p, expected, "priced width=");
    compare(gates, visible, p, expected, "priced width=");
}

void shared_support() {
    // Three existential choices each have all 18 visible neighbors.
    // All three support tables are live before the first weighted sum.
    constexpr int m = 18, k = 3;
    Projection visible(m + k + 1);
    auto prices = units(m + k);
    Clauses rows;
    for (int v = 1; v <= m; ++v) {
        visible[v] = 1;
        prices[v][1] = {2, 0};
        for (int j = 1; j <= k; ++j) {
            const int hidden = m + j;
            rows.push_back({v, v == j ? hidden : -hidden});
        }
    }
    // Each of the first k variables must be true or all others must
    // be true. Overlapping witnesses of the all-true tuple count once.
    mpz_class expected = 1 << k;
    for (int v = k + 1; v <= m; ++v)
        expected *= 3;
    expected += k * (1 << (m - 1));
    compare(rows, visible, prices, {{expected, 0}, true}, "priced width=18 ");
}

void sparse() {
    // A dense equality graph forces the conditioning route. The only possible
    // projections are all true and all false, including when some are hidden.
    constexpr int n = 23;
    Clauses dense;
    for (int i = 1; i <= n; ++i)
        for (int j = i + 1; j <= n; ++j) {
            dense.push_back({-i, j});
            dense.push_back({i, -j});
        }
    Projection visible(n + 1, 1);
    visible[0] = 0;
    Prices p = units(n);
    p[1] = {Price{-1, 2}, Price{1, 0}};
    p[2] = {Price{2, 1}, Price{0, -2}};
    p[3] = {Price{1, 0}, Price{0, 1}};
    p[4] = {Price{0, 1}, Price{0, 1}};
    // i * ((-1+2i)(2+i) + (-2i)i)
    const Answer expected{{-3, -2}, true};
    auto cost = compare(dense, visible, p, expected, "priced asymmetric pins=3");
    check(compare(dense, visible, p, expected, "priced asymmetric pins=3", cost) == cost,
          "conditioning budget changed");
    Budget tight(cost - 1);
    std::string info;
    check(!count(n, dense, visible, p, tight, info), "partial pin sum escaped");
    visible[n] = visible[n - 1] = 0;
    compare(dense, visible, p, {{-3, -2}, true}, "priced asymmetric pins=3");
    // Two independent copies have six unequal pairs globally. Each
    // projected component can use circuit conditioning with three pins.
    auto doubled = dense;
    for (auto row : dense) {
        for (int &x : row)
            x += x > 0 ? n : -n;
        doubled.push_back(std::move(row));
    }
    auto mask = visible;
    mask.insert(mask.end(), visible.begin() + 1, visible.end());
    auto prices = p;
    prices.insert(prices.end(), p.begin() + 1, p.end());
    compare(doubled, mask, prices, {{5, 12}, true}, "priced conditioning branches=0");

    p[1][0] = p[2][1] = {0, 0};
    compare(dense, visible, p, {{0, 0}, true}, "priced asymmetric pins=3");
    p[5][0] = p[6][0] = {0, -2};
    compare(dense, visible, p, {{0, 0}, true}, "priced conditioning branches=1");
    dense.push_back({1});
    compare(dense, visible, p, {{0, 0}, true}, "priced width=0 ");
    dense.push_back({-n});
    compare(dense, visible, p, {{0, 0}, false}, "priced contradiction");
}

void coupled_blocks() {
    // False selector forces every block true. True selector releases
    // independent choices. Each block contains 21 equal bits, interleaved
    // in the input, with one existential copy and 20 unequal price pairs.
    constexpr int k = 12, size = 21, n = k * size + 1;
    Clauses rows;
    Projection visible(n + 1, 1);
    visible[0] = 0;
    Prices p = units(n);
    p[n] = {Price{mpq_class(-1, 3), 0}, Price{0, mpq_class(2, 5)}};
    Price forced = p[n][0], released = p[n][1];
    for (int i = 1; i <= k; ++i) {
        visible[i] = 0;
        Price t{1, 0};
        for (int v = i; v < n; v += k) {
            rows.push_back({n, v});
            for (int u = i; u < v; u += k) {
                rows.push_back({-v, u});
                rows.push_back({v, -u});
            }
            if (visible[v]) {
                p[v][1] = {mpq_class(i + 1, i + 2), 1};
                t = multiply(t, p[v][1]);
            }
        }
        forced = multiply(forced, t);
        t.real += 1;
        released = multiply(released, t);
    }
    const Answer expected{{forced.real + released.real, forced.imag + released.imag}, true};
    const std::string method = "priced conditioning branches=13";
    auto work = compare(rows, visible, p, expected, method);
    check(compare(rows, visible, p, expected, method, work) == work, "block budget changed");
    Budget short_budget(work - 1);
    std::string detail;
    check(!count(n, rows, visible, p, short_budget, detail), "partial block product escaped");

    // A separator need not be asymmetric itself.
    p[n][1] = p[n][0];
    released = multiply(released, {0, mpq_class(5, 6)});
    compare(rows, visible, p, {{forced.real + released.real, forced.imag + released.imag}, true}, method);

    // A genuinely free cancelling price must not suppress an UNSAT block.
    visible.push_back(1);
    p.push_back({Price{1, 0}, Price{-1, 0}});
    compare(rows, visible, p, {{0, 0}, true}, method);
    rows.push_back({1, 1 + k});
    rows.push_back({-1, -1 - k});
    compare(rows, visible, p, {{0, 0}, false}, "priced conditioning");
}

void wide_oracle() {
    // Extend bit 1 by a clique of signed copies with unique extensions.
    // The clique forces a wide graph even when the small original has few
    // clauses. Its prices and witness multiplicities are unchanged.
    std::mt19937 gen(41771);
    for (unsigned trial = 0; trial < 120; ++trial) {
        constexpr int n = 10, extra = 21;
        Projection visible(n + 1, 1);
        visible[0] = 0;
        auto p = units(n);
        for (int v = 1; v <= n; ++v) {
            if (v > 6 && gen() % 2) {
                visible[v] = 0;
                continue;
            }
            p[v][0] = {int(gen() % 5) - 2, mpq_class(1, 3)};
            p[v][1] = {mpq_class(-3, 5), int(gen() % 3) - 1};
        }
        Clauses rows;
        for (int j = 0; j < 12; ++j) {
            Clause row;
            while (row.size() < 3) {
                int x = 1 + int(gen() % n);
                if (std::none_of(row.begin(), row.end(), [&](int y) { return std::abs(y) == x; }))
                    row.push_back(gen() % 2 ? x : -x);
            }
            rows.push_back(row);
        }
        if (trial % 3 == 0)
            rows.push_back({-5});
        Answer expected = oracle(rows, visible, p);
        Clause copies{1};
        for (int j = 1; j <= extra; ++j) {
            int x = j % 2 ? n + j : -(n + j);
            for (int y : copies) {
                rows.push_back({-y, x});
                rows.push_back({y, -x});
            }
            copies.push_back(x);
            p.push_back({Price{1, 0}, Price{1, 0}});
            visible.push_back(trial % 2);
        }
        std::shuffle(rows.begin(), rows.end(), gen);
        compare(rows, visible, p, expected, "priced conditioning");
    }
}

void depth_limit() {
    // Each positive decision removes only one vertex of this clique.
    // The true branch reaches the depth cap while still too wide.
    constexpr int n = 50;
    Clauses rows;
    auto p = units(n);
    Projection visible(n + 1, 1);
    visible[0] = 0;
    for (int i = 1; i <= n; ++i) {
        p[i][1] = {2, 0};
        for (int j = 1; j < i; ++j)
            rows.push_back({i, j});
    }
    Budget budget(default_work);
    std::string detail;
    check(!count(n, rows, visible, p, budget, detail) && detail == "priced unsupported",
          "depth-limited partial count escaped");
}

// Use the same signed-literal interface as the command line decoder.
struct TestLit {
    int value;
    unsigned var() const { return std::abs(value) - 1; }
    bool sign() const { return value < 0; }
};

auto decode(unsigned n, const Clauses &rows, Budget *work = nullptr) {
    std::vector<std::vector<TestLit>> clauses;
    for (const auto &row : rows) {
        auto &target = clauses.emplace_back();
        for (auto lit : row) target.push_back({lit});
    }
    return GanakInt::placement::decode(n, clauses, work);
}

void decoding_work() {
    // Two-by-two matching with all four exactly-one constraints explicit.
    Clauses rows{{1, 2}, {3, 4}, {1, 3}, {2, 4}, {-1, -2}, {-3, -4}, {-1, -3}, {-2, -4}};
    // Eight rows, sixteen literals, four generated pairs and three
    // search nodes scanning four variables (including the terminal node).
    constexpr unsigned cost = 8 + 16 + 4 + 3 * 4;
    Budget full(cost);
    check(decode(4, rows, &full) && !full.remaining(), "decode work mismatch");
    for (unsigned limit : {7u, 23u, 27u, cost - 1}) {
        Budget short_budget(limit);
        try {
            decode(4, rows, &short_budget);
            check(false, "decode escaped budget");
        } catch (const GanakInt::circuit::OutOfBudget &) {
            check(!short_budget.remaining(), "missing decode charge");
        }
    }
}

void weighted_placements() {
    // Match k labels to k cells. Both explicit exact-one rows and
    // disjoint cell cliques with the incidence proof force permutations.
    std::mt19937 rng(170538);
    for (unsigned round = 0; round < 240; ++round) {
        unsigned k = 2 + round % 2, n = k*k;
        bool dense = round % 4 < 2;
        std::vector<int> names(n);
        std::iota(names.begin(), names.end(), 1);
        std::shuffle(names.begin(), names.end(), rng);
        Clauses rows;
        auto at_most_one = [&](const Clause &c) {
            for (unsigned i = 0; i < k; ++i)
                for (unsigned j = 0; j < i; ++j) rows.push_back({-c[i], -c[j]});
        };
        for (unsigned i = 0; i < k; ++i) {
            Clause cell, label;
            for (unsigned j = 0; j < k; ++j) {
                cell.push_back(names[i*k+j]);
                label.push_back(names[j*k+i]);
            }
            at_most_one(cell);
            rows.push_back(label);
            if (dense) {
                rows.push_back(cell);
                at_most_one(label);
            }
        }
        if (round % 3 == 0) rows.push_back({names[0]});
        if (round % 5 == 0) rows.push_back({names[1]});
        if (round % 7 == 0) rows.push_back({-names[0]});
        std::shuffle(rows.begin(), rows.end(), rng);
        for (auto &row : rows) std::shuffle(row.begin(), row.end(), rng);
        auto structure = decode(n, rows);
        check(bool(structure), "missed matching");
        auto p = units(n);
        auto random_price = [&] {
            mpq_class x = int(rng()%7) - 3;
            return mpq_class(x / (1 + rng()%5));
        };
        for (unsigned v = 1; v <= n; ++v) {
            for (auto &a : p[v]) a = {random_price(), random_price()};
            if (rng()%5 == 0) p[v][0] = p[v][1];
        }
        Projection visible(n+1, 1);
        visible[0] = 0;
        Budget work(default_work);
        std::string info;
        auto z = count_placements(*structure, visible, p, 1000, work, info);
        auto expected = oracle(rows, visible, p);
        check(z && z->feasible == expected.feasible && z->total.real == expected.total.real &&
              z->total.imag == expected.total.imag, "weighted placement mismatch " + info);
        Budget small(work.used() - 1);
        check(!count_placements(*structure, visible, p, 1000, small, info), "partial histogram escaped");
        visible[1] = 0;
        check(!count_placements(*structure, visible, p, 1000, work, info), "projection accepted");
    }

    // Ordinary Latin squares. At order 5 each unrestricted label has
    // 120 placements, crossing a word boundary. Restricting two cells
    // exercises the join with two small terminal domains.
    for (unsigned k : {4u, 5u, 6u, 8u}) {
        unsigned n = k*k*k;
        auto cell = [&](unsigned i, unsigned j, unsigned l) { return int(1 + i*k*k + j*k + l); };
        Clauses rows;
        for (unsigned i = 0; i < k; ++i)
            for (unsigned j = 0; j < k; ++j) {
                Clause x, y;
                for (unsigned l = 0; l < k; ++l) {
                    x.push_back(cell(i, l, j));
                    y.push_back(cell(l, i, j));
                    for (unsigned b = 0; b < l; ++b)
                        rows.push_back({-cell(i,j,l), -cell(i,j,b)});
                }
                rows.push_back(x);
                rows.push_back(y);
            }
        auto p = units(n);
        p[1][1] = {2, 1};
        Projection visible(n+1, 1);
        visible[0] = 0;
        if (k >= 6) {
            // The six-label domains fit but the join is hopeless under
            // this allowance. At eight labels even the first domain exceeds
            // the storage cap, despite the larger user limit.
            auto s = decode(n, rows);
            check(bool(s), "missed unrestricted Latin square");
            std::string info;
            Budget budget(10'000'000);
            check(!count_placements(*s, visible, p, 50000, budget, info), "oversized join accepted");
            if (k == 6)
                check(info.ends_with("(estimated join too large)") && budget.remaining() > 1'000'000,
                      "missing early decline " + info);
            else
                check(info == "domain limit 16384", "missing effective domain cap");
            continue;
        }
        // Count independently by permuting each row and rejecting
        // repeated symbols in a column.
        std::vector<unsigned> occupied(k);
        auto latin = [&](auto &self, unsigned depth) -> unsigned {
            if (depth == k) return 1;
            unsigned sum = 0;
            std::vector<unsigned> perm(k);
            std::iota(perm.begin(), perm.end(), 0);
            do {
                bool ok = true;
                for (unsigned j = 0; j < k; ++j) ok &= !(occupied[j] & (1u << perm[j]));
                if (!ok) continue;
                for (unsigned j = 0; j < k; ++j) occupied[j] ^= 1u << perm[j];
                sum += self(self, depth + 1);
                for (unsigned j = 0; j < k; ++j) occupied[j] ^= 1u << perm[j];
            } while (std::next_permutation(perm.begin(), perm.end()));
            return sum;
        };
        unsigned total = latin(latin, 0);
        // Label permutations give equal counts at every first-cell value.
        for (unsigned clues = 0; clues <= 2; ++clues) {
            if (clues) rows.push_back({cell(0, clues - 1, clues - 1)});
            auto s = decode(n, rows);
            check(bool(s), "missed Latin square");
            std::string info;
            Budget budget(default_work);
            auto ans = count_placements(*s, visible, p, 1000, budget, info);
            unsigned matches = clues < 2 ? total/k : total/(k*(k-1));
            unsigned feasible = clues ? matches : total;
            check(ans && ans->feasible && ans->total.real == feasible + matches &&
                  ans->total.imag == matches, "Latin mass mismatch");
            if (clues == 2) {
                // Labels 2..k-1 are equiprobable in the next cell.
                // One of them is the forced complement. At order 5
                // this exercises its bit in the packed four-way join.
                auto varied = units(n);
                for (unsigned l = 2; l < k; ++l)
                    varied[cell(0, 2, l)][1] = {2 * int(l), -1};
                auto next = count_placements(*s, visible, varied, 1000, budget, info);
                check(next && next->feasible && next->total.real == (k + 1) * feasible &&
                      next->total.imag == -int(feasible), "forced label price mismatch");
            }
            if (k == 5 && clues == 2) {
                // Both given labels have 24 placements, the other three
                // have 72 each. After reserving one for the complement
                // this leaves two wide groups. A negative unit reduces
                // one more to 48 without changing the other domains.
                for (unsigned banned = 0; banned <= 1; ++banned) {
                    if (banned) rows.push_back({-cell(0, 2, 2)});
                    auto square = decode(n, rows);
                    check(bool(square), "missed constrained Latin square");
                    GanakInt::placement::Stats stats;
                    auto plain = GanakInt::placement::count(*square, default_work, 1000, stats);
                    check(std::count(stats.domains.begin(), stats.domains.end(), 72) == 3 - banned,
                          "unexpected wide domain count");
                    auto z = count_placements(*square, visible, units(n), 1000, budget, info);
                    check(plain && *plain == feasible * (3 - banned) / 3 && z && z->feasible &&
                          z->total.real == *plain && z->total.imag == 0, "wide group count mismatch");
                    // At the root all four groups fit finish(). The probe
                    // charges just the words + live candidates + pairs.
                    // It skips all deeper levels, including the histogram.
                    const unsigned setup = banned ? 5 + 168 + 9792 : 6 + 192 + 12672;
                    check(info.find("estimated work " + std::to_string(setup) + ".") != std::string::npos,
                          "packed tail overcounted: " + info);
                }
            }
            if (!clues) {
                auto cancelled = p;
                cancelled[1][1] = {1 - int(k), 0};
                auto zero = count_placements(*s, visible, cancelled, 1000, budget, info);
                check(zero && zero->feasible && zero->total.real == 0 && zero->total.imag == 0,
                      "zero mass need not mean UNSAT");
                auto dense = p;
                for (auto &pair : dense) pair[1] = {2, 0};
                check(!count_placements(*s, visible, dense, 1000, budget, info) &&
                      info.ends_with("profile limit)"), "oversized histogram accepted");
                check(!count_placements(*s, visible, p, 1, budget, info) && info == "domain limit 1",
                      "domain limit ignored");
            }
        }
    }
}

void malformed() {
    auto reject = [](const Clauses &rows, const Projection &visible, const Prices &p, uint64_t limit = default_work) {
        Budget budget(limit);
        std::string detail;
        check(!count(1, rows, visible, p, budget, detail), "invalid or over-budget input accepted");
    };
    reject({{0}}, {0, 1}, units(1));
    reject({{INT_MIN}}, {0, 1}, units(1));
    reject({{2}}, {0, 1}, units(1));
    reject({}, {}, units(1));
    reject({}, {1, 1}, units(1));
    reject({}, {0, 2}, units(1));
    reject({}, {0, 1}, units(2));
    reject({}, {0, 1}, units(1), 0);
    auto p = units(1);
    p[1][0] = {1, -1};
    reject({}, {0, 0}, p);
    p[1][0].real = mpz_class(1) << 17000;
    reject({}, {0, 1}, p);
}
} // namespace

int main() {
    tiny();
    random_oracle();
    bounded_width();
    gate_chain();
    shared_support();
    sparse();
    coupled_blocks();
    wide_oracle();
    depth_limit();
    decoding_work();
    weighted_placements();
    malformed();
    std::cout << "Priced counts passed, including 1920 exhaustive CNFs and 240 weighted placements\n";
}
