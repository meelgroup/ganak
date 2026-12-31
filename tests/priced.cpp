// SPDX-License-Identifier: MIT
#include "src/direct_count/priced/count.hpp"
#include "src/direct_count/circuit/products.hpp"
#include "src/direct_count/priced/integer.hpp"
#include "src/direct_count/priced/walsh.hpp"

#include <algorithm>
#include <climits>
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
    check(n <= 14, "oracle bound");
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

void products_witness() {
    // g = h XOR x. If z is false the side clauses force g = y. If z
    // is true they force h = 0. Some input rows admit neither witness.
    // No single set of side clauses defines g or h without the XOR.
    const int x = 1, y = 2, z = 3, h = 4, g = 5;
    Clauses rows{{-x, -h, -g}, {-x, h, g}, {x, -h, g}, {x, h, -g},
                 {-g, y}, {g, -y, z}, {-h, -z}};
    Projection visible{0, 1, 1, 1, 0, 0};
    auto p = units(5);
    p[x][0].real = mpq_class(2, 3);
    p[z][1].real = 5;
    auto run = [&]() {
        Budget budget(default_work);
        std::string detail;
        return GanakInt::circuit::count_products(5, rows, visible, &p, budget, detail);
    };
    check(run() == oracle(rows, visible, p).total.real, "implicit witness count");
    p[h][0].real = 3;
    check(!run(), "hidden price accepted");
    p[h][0].real = 1;
    p[y][1].real = 0;
    check(!run(), "zero price accepted");
    p[y][1].real = 1;
    rows.pop_back();
    auto result = run();
    check(!result || result == oracle(rows, visible, p).total.real, "ambiguous witness multiplicity");
}

void products_oracle() {
    // Random acyclic Boolean circuits with overlapping fan-in, projected
    // aliases and arbitrary extra clauses. Enumerate *all* witnesses.
    std::mt19937 rng(154681);
    unsigned hits = 0, expansions = 0;
    for (unsigned trial = 0; trial < 500; ++trial) {
        const int n = 14, leaves = 3 + int(rng() % 3);
        Clause name;
        for (int v = 1; v <= n; ++v) name.push_back(v);
        std::shuffle(name.begin(), name.end(), rng);
        auto p = units(n);
        Projection visible(n + 1);
        for (int i = 0; i < leaves; ++i) {
            visible[name[i]] = 1;
            if (trial % 2) {
                for (auto &price : p[name[i]]) {
                    price.real = mpq_class(1 + rng() % 7, 1 + rng() % 5);
                    price.real.canonicalize();
                }
            }
        }
        Clauses rows;
        if (trial % 5 == 0) {
            rows.push_back({name[0], name[1]});
            rows.push_back({-name[0], -name[1]});
        }
        for (int i = leaves; i < n; ++i) {
            const int a = name[i - 1], b = name[i - 2], c = name[i - 3];
            const unsigned table = trial % 4 == 0 ? 0x96u : rng() & 255;
            for (int r = 0; r < 8; ++r) {
                rows.push_back({r & 1 ? -a : a, r & 2 ? -b : b, r & 4 ? -c : c,
                                (table >> r) & 1 ? name[i] : -name[i]});
            }
        }
        rows.push_back({name.back(), -name[n - 2], name[0]});
        if (trial % 3 == 0) rows.push_back({-name.back(), name[n - 2], name[0]});
        if (trial % 5 == 2) {
            rows.push_back({name[0], name[n - 4]});
            rows.push_back({name[0], -name[n - 5], name[n - 3]});
        }
        if (trial % 7 == 0) {
            visible[name[1]] = 0;
            p[name[1]] = {Price{1, 0}, Price{1, 0}};
        }
        for (auto &row : rows) std::shuffle(row.begin(), row.end(), rng);
        std::shuffle(rows.begin(), rows.end(), rng);
        Budget budget(default_work);
        std::string detail;
        auto answer = GanakInt::circuit::count_products(n, rows, visible, trial % 2 ? &p : nullptr, budget, detail);
        if (!answer) continue;
        ++hits;
        expansions += !detail.starts_with("signed products 1 terms");
        const auto expected = oracle(rows, visible, p);
        check(*answer == expected.total.real, "wrong projected product mass at " + std::to_string(trial));
        // A smaller allowance can switch to a different factorization.
        // Either decline or complete the alternative exactly.
        Budget short_work(rng() % budget.used());
        auto small = GanakInt::circuit::count_products(n, rows, visible, trial % 2 ? &p : nullptr, short_work, detail);
        check(!small || *small == *answer, "partial sum escaped");
    }
    std::cout << "Projected products checked " << hits << ", including " << expansions << " expansions\n";
    check(hits >= 50 && expansions >= 10, "insufficient product coverage");
}

// Feed the affine retry itself: the normal small-width solver would take
// every tiny instance first. Include aliases of opposite signs, redundant
// clauses, conflicting equations, unconstrained bits and cancellation.
void affine_oracle() {
    std::mt19937 gen(42831);
    auto pick = [&](unsigned maximum) { return unsigned(gen() % maximum); };
    auto price = [&] {
        mpq_class x(int(pick(7)) - 3, 1 + pick(5));
        x.canonicalize();
        return x;
    };
    unsigned completed = 0;
    for (unsigned trial = 0; trial < 1200; ++trial) {
        const unsigned n = 1 + pick(9);
        Projection visible(n + 1, 1);
        visible.at(0) = 0;
        auto p = units(n);
        for (unsigned v = 1; v <= n; ++v)
            if (pick(4))
                for (auto &value : p[v])
                    value = {price(), trial % 2 ? price() : 0};

        Clauses rows;
        const unsigned equations = 1 + pick(n + 2);
        for (unsigned j = 0; j < equations; ++j) {
            Clause vars;
            const unsigned k = 1 + pick(std::min(n, 4u));
            while (vars.size() < k) {
                int x = 1 + int(pick(n));
                if (std::find(vars.begin(), vars.end(), x) == vars.end())
                    vars.push_back(x);
            }
            unsigned parity = pick(2);
            for (unsigned b = 0; b < (1u << k); ++b) {
                unsigned sum = 0;
                Clause row;
                for (unsigned i = 0; i < k; ++i) {
                    const bool bit = b & (1u << i);
                    sum += bit;
                    row.push_back(bit ? -vars[i] : vars[i]);
                }
                if (sum % 2 == parity) continue;
                if (!pick(5)) row.push_back(row.back());
                std::shuffle(row.begin(), row.end(), gen);
                rows.push_back(row);
                if (!pick(7)) rows.push_back(row);
            }
        }
        // An incomplete parity must either decline or agree with the oracle.
        if (trial % 8 == 0) rows.pop_back();
        rows.push_back({1, -1});
        std::shuffle(rows.begin(), rows.end(), gen);

        Budget structure(default_work), arithmetic(default_affine_work);
        std::string detail;
        auto result = count_affine(n, rows, visible, p, structure, arithmetic, detail);
        if (!result) continue;
        ++completed;
        auto expected = oracle(rows, visible, p);
        check(result->feasible == expected.feasible && result->total.real == expected.total.real &&
              result->total.imag == expected.total.imag, "incorrect affine price");
        Budget short_structure(structure.used() - 1), ample(default_affine_work);
        check(!count_affine(n, rows, visible, p, short_structure, ample, detail), "structure overshoot");
        if (arithmetic.used()) {
            Budget retry(default_work), short_arithmetic(arithmetic.used() - 1);
            check(!count_affine(n, rows, visible, p, retry, short_arithmetic, detail), "arithmetic overshoot");
        }
    }
    check(completed >= 1000, "few affine cases exercised");
    std::cout << "Weighted affine: " << completed << " exhaustive comparisons\n";
    Budget structure(default_work), arithmetic(default_affine_work);
    std::string detail;
    check(!count_affine(2, {{1, -2}, {-1, 2}}, {0, 1, 0}, units(2), structure, arithmetic, detail),
          "projected affine price");
    auto p = units(2);
    p[2] = {Price{0, -1}, Price{0, 1}};
    auto vanishes = count_affine(2, {{1}}, {0, 1, 1}, p, structure, arithmetic, detail);
    check(vanishes && vanishes->feasible && vanishes->total.real == 0 && vanishes->total.imag == 0,
          "affine cancellation");

    // Equality copies anchor each x_i as a free coordinate. The extra
    // paid variable initially spans all five x bits. Replacing coordinates
    // with shorter prefixes must preserve the exhaustive count.
    Clauses prefixes;
    for (int i = 1; i <= 5; ++i) {
        prefixes.push_back({i, -(i + 5)});
        prefixes.push_back({-i, i + 5});
    }
    for (unsigned b = 0; b < 64; ++b) {
        Clause row;
        unsigned parity = 0;
        for (int i = 0; i < 6; ++i) {
            const bool bit = b & (1u << i);
            const int v = i == 5 ? 11 : i + 1;
            parity += bit;
            row.push_back(bit ? v : -v);
        }
        if (parity % 2) prefixes.push_back(row);
    }
    for (const Clause &row : Clauses{{-1, 2, 12}, {1, -2, 12}, {1, 2, -12}, {-1, -2, -12}})
        prefixes.push_back(row);
    auto wide = units(12);
    for (unsigned i = 1; i <= 12; ++i)
        wide[i][1] = {mpq_class(1, i + 1), -int(i)};
    Projection shown(13, 1);
    shown[0] = 0;
    const auto exact = oracle(prefixes, shown, wide);
    auto reduced = count_affine(12, prefixes, shown, wide, structure, arithmetic, detail);
    check(reduced && reduced->feasible && reduced->total.real == exact.total.real &&
              reduced->total.imag == exact.total.imag, "affine column change");

}

// Brute force operates on independent bits, never on a table, a cardinality
// kernel or a chosen separator. Generate both odd and even clique orders,
// missing edges, overlapping cliques, and random negative and zero prices.
void clique_oracle() {
    using integer::Factor;
    using integer::Gaussian;
    std::mt19937 gen(311369);
    auto pick = [&](unsigned maximum) { return unsigned(gen() % maximum); };
    auto number = [&] { return Gaussian{int(pick(7)) - 3, int(pick(7)) - 3}; };
    unsigned completed = 0, declined = 0;
    for (unsigned trial = 0; trial < 400; ++trial) {
        const unsigned n = 6 + pick(6);
        std::vector<int> labels;
        for (unsigned i = 1; i <= n; ++i) labels.push_back(int(i));
        std::shuffle(labels.begin(), labels.end(), gen);
        std::vector<Factor> factors;
        auto add = [&](Clause vars, Gaussian a, Gaussian b) {
            std::sort(vars.begin(), vars.end());
            factors.push_back({std::move(vars), {std::move(a), std::move(b)}});
        };
        auto clique = [&](unsigned begin, unsigned size, bool gap) {
            auto a = number(), b = number();
            if (trial % 13 == 0) a = {0, 0};
            if (trial % 17 == 0) b = {0, 0};
            for (unsigned i = begin; i < begin + size; ++i)
                for (unsigned j = i + 1; j < begin + size; ++j)
                    if (!gap || i != begin || j != i + 1)
                        add({labels[i], labels[j]}, a, b);
        };
        unsigned first = n >= 9 ? 4 : n - 2;
        clique(0, first, trial % 7 == 0);
        if (n >= 9) clique(n - 6, 4, false);
        if (pick(2)) add({}, number(), number());
        for (unsigned i = 0; i < n; ++i) {
            if (pick(2)) add({labels[i]}, number(), number());
            if (i + 2 < n && pick(2))
                add({labels[i], labels[n - 1], labels[n - 2]}, number(), number());
        }
        if (pick(2)) add({labels[n - 1], labels[n - 2]}, number(), number());
        if (trial % 3 && n > 6)
            add({labels[0], labels[1], labels[2]}, number(), number());
        std::shuffle(factors.begin(), factors.end(), gen);
        std::string info;
        auto attempt = [&](Budget &s, Budget &a) -> std::optional<Gaussian> {
            try {
                return integer::sum_cliques(n, factors, s, a, info);
            } catch (const integer::Unsupported &) {
                return {};
            } catch (const GanakInt::circuit::OutOfBudget &) {
                return {};
            }
        };
        Budget structure(default_work), arithmetic(default_affine_work);
        auto answer = attempt(structure, arithmetic);
        if (!answer) {
            ++declined;
            continue;
        }
        ++completed;
        mpz_class real = 0, imag = 0;
        for (unsigned m = 0; m < (1u << n); ++m) {
            mpz_class r = 1, i = 0;
            for (const auto &f : factors) {
                unsigned bit = 0;
                for (int v : f.vars) bit ^= (m >> (v - 1)) & 1;
                const auto &z = f.prices[bit];
                mpz_class t = r * z.real - i * z.imag;
                i = r * z.imag + i * z.real;
                r.swap(t);
            }
            real += r;
            imag += i;
        }
        check(answer->real == real && answer->imag == imag, "clique sum differs from enumeration");
        Budget s1(structure.used() - 1), a1(default_affine_work), s2(default_work), a2(arithmetic.used() - 1);
        check(!attempt(s1, a1) && !attempt(s2, a2), "clique budget overrun");
    }
    check(completed >= 250 && declined, "clique test coverage");
    std::cout << "Clique sums: " << completed << " exhaustive comparisons, " << declined << " declines\n";

    // Complete dual parity encodings test the integration from CNF.
    // Two independent bits are unpriced and must contribute a factor four.
    constexpr unsigned size = 20, edges = size * (size - 1) / 2;
    constexpr unsigned n = size + 2 + edges;
    auto p = units(n);
    Projection visible(n + 1, 1);
    visible[0] = 0;
    Clauses rows;
    int v = size + 2;
    for (int x = 1; x <= int(size); ++x) {
        for (int y = x + 1; y <= int(size); ++y) {
            ++v;
            p[v] = {Price{0, 1}, Price{-1, 0}};
            rows.insert(rows.end(), {{-x, y, v}, {x, -y, v}, {x, y, -v}, {-x, -y, -v}});
        }
    }
    Price expected{0, 0};
    for (unsigned k = 0; k <= size; ++k) {
        mpz_class binomial;
        mpz_bin_uiui(binomial.get_mpz_t(), size, k);
        Price t{4 * binomial, 0};
        for (unsigned j = 0; j < edges; ++j)
            t = multiply(t, p[v][j < k * (size - k)]);
        expected.real += t.real;
        expected.imag += t.imag;
    }
    Budget s(default_work), a(default_affine_work);
    std::string info;
    auto ans = count_affine(n, rows, visible, p, s, a, info);
    check(ans && ans->feasible && ans->total.real == expected.real && ans->total.imag == expected.imag &&
          info.find("cliques=1") != std::string::npos, "CNF clique sum " + info);
}

void adaptive_oracle() {
    // All 20 primary variables are adjacent, forcing a static width of at
    // least 19. Each extra output is exactly the AND of a pair of inputs.
    // Unpriced outputs contribute constant messages. Only the first k
    // inputs interact after those messages are reduced.
    std::mt19937 gen(729123);
    for (unsigned trial = 0; trial < 160; ++trial) {
        constexpr unsigned inputs = 20;
        const unsigned k = trial < 6 ? 12 : 5 + gen() % 4;
        const unsigned n = inputs + inputs * (inputs - 1) / 2;
        Projection visible(n + 1, 1);
        visible[0] = 0;
        auto p = units(n);
        Clauses rows;
        std::vector<std::array<unsigned, 3>> gates;
        unsigned next = inputs;
        for (unsigned a = 1; a <= inputs; ++a) {
            for (unsigned b = 1; b < a; ++b) {
                unsigned v = ++next;
                rows.push_back({-int(v), int(a)});
                rows.push_back({-int(v), int(b)});
                rows.push_back({int(v), -int(a), -int(b)});
                if (a > k)
                    continue;
                gates.push_back({a, b, v});
                if (trial < 6)
                    p[v][1] = {2 + int(gen() % 4), 0};
                else if (gen() % 4)
                    p[v][1] = {mpq_class(int(gen() % 7) - 3, 5), int(gen() % 3) - 1};
            }
        }
        for (unsigned v = 1; v <= k; ++v)
            p[v][1] = {mpq_class(-int(gen() % 5), 7), int(gen() % 3) - 1};
        for (auto &pair : p)
            pair[1].real.canonicalize();
        if (trial % 9 == 0)
            p[inputs][1] = {-1, 0}; // exact cancellation, still SAT
        Price sum{0, 0};
        for (unsigned m = 0; m < (1u << k); ++m) {
            auto bit = [&](unsigned v) { return (m >> (v - 1)) & 1u; };
            Price term{1, 0};
            for (unsigned v = 1; v <= k; ++v)
                term = multiply(term, p[v][bit(v)]);
            for (auto [a, b, v] : gates)
                if (bit(a) && bit(b))
                    term = multiply(term, p[v][1]);
            sum.real += term.real;
            sum.imag += term.imag;
        }
        // Sum the unused inputs independently, including the cancelling bit.
        for (unsigned v = k + 1; v <= inputs; ++v)
            sum = multiply(sum, Price{1 + p[v][1].real, p[v][1].imag});

        std::vector<int> rename(n + 1);
        for (unsigned v = 1; v <= n; ++v)
            rename[v] = int(v);
        std::shuffle(rename.begin() + 1, rename.end(), gen);
        auto permuted = units(n);
        for (unsigned v = 1; v <= n; ++v)
            permuted[rename[v]] = p[v];
        for (auto &row : rows) {
            for (int &x : row)
                x = x > 0 ? rename[x] : -rename[-x];
            std::shuffle(row.begin(), row.end(), gen);
        }
        std::shuffle(rows.begin(), rows.end(), gen);
        const Answer expected{sum, true};
        const auto work = compare(rows, visible, permuted, expected, "priced adaptive");
        if (trial == 1) {
            Budget normal(default_work), slices(default_slice_work);
            std::string detail;
            auto got = count(n, rows, visible, permuted, normal, detail, {}, nullptr, nullptr, &slices);
            check(got && normal.used() == work && slices.used() > 0, "missing or unstable sliced retry");
            Budget second(default_work), short_slices(slices.used() - 1);
            auto retry = count(n, rows, visible, permuted, second, detail, {}, nullptr, nullptr, &short_slices);
            check(!detail.starts_with("priced adaptive"), "partial slices escaped");
            if (retry)
                check(retry->feasible && retry->total.real == sum.real && retry->total.imag == sum.imag,
                      "wrong fallback after slice exhaustion");
        }
    }
}

void walsh_tables() {
    // Directly compare sums in the two bases. Include affine slices
    // missing the origin, phase signs, empty support and free bits.
    std::mt19937 gen(190873);
    constexpr unsigned n = 7;
    for (unsigned trial = 0; trial < 240; ++trial) {
        Budget work(default_work);
        walsh::Expansion e(n, n, work);
        std::vector<mpz_class> terms(1u << n, 1);
        for (unsigned j = 0; j < 3; ++j) {
            walsh::Row vars;
            for (unsigned i = 1; i <= n; ++i)
                if (gen() % 2 && vars.size() < 4)
                    vars.push_back(i);
            const unsigned size = 1u << vars.size();
            unsigned mask = gen() % size;
            std::vector<mpz_class> values;
            for (unsigned m = 0; m < size; ++m) {
                int weight = int(gen() % 9) - 4;
                bool odd = std::popcount(m & mask) & 1;
                if (j == 0) weight = odd ? 1 : -1;
                if (j == 1 && odd != bool(trial % 2)) weight = 0;
                values.emplace_back(weight);
            }
            e.add(vars, values, 3);
            for (unsigned m = 0; m < terms.size(); ++m) {
                unsigned index = 0;
                for (unsigned i = 0; i < vars.size(); ++i)
                    index |= ((m >> (vars[i] - 1)) & 1u) << i;
                terms[m] *= values[index];
            }
        }
        e.solve();
        e.sparsify();
        mpz_class expected, result;
        for (auto &t : terms)
            expected += t;
        check(e.basis.size() <= 12, "too many bits in Walsh oracle");
        for (unsigned m = 0; m < (1u << e.basis.size()); ++m) {
            mpz_class point = e.particular;
            for (unsigned j = 0; j < e.basis.size(); ++j)
                if (m >> j & 1u) point ^= e.basis[j];
            mpz_class term = 1;
            for (const auto &f : e.factors)
                term *= f.values[e.extract(f, point)];
            result += term;
        }
        check(e.finish(result) == expected, "Walsh table mismatch");
    }
}

void walsh_oracle() {
    // All 64 primary bits have only unit literal prices. Their priced
    // XOR outputs enforce equality inside each class on every term of
    // nonzero mass. Thus enumerating class bits alone gives an oracle.
    // Unpriced gates make a clique forcing the initial planner to stop.
    std::mt19937 gen(827341);
    for (unsigned trial = 0; trial < 96; ++trial) {
        constexpr unsigned inputs = 64;
        unsigned k = 4 + gen() % 4;
        Clauses rows;
        auto prices = units(inputs);
        auto gate = [&](unsigned a, unsigned b, bool parity, Price price) {
            int v = int(prices.size());
            prices.push_back({Price{1, 0}, price});
            int x = int(a), y = int(b);
            if (parity) {
                rows.insert(rows.end(), {{x, y, -v}, {-x, y, v}, {x, -y, v}, {-x, -y, -v}});
            } else {
                rows.insert(rows.end(), {{-x, -y, v}, {x, -v}, {y, -v}});
            }
        };
        for (unsigned a = 1; a <= inputs; ++a)
            for (unsigned b = 1; b < a; ++b) {
                if ((a - b) % k == 0)
                    gate(a, b, true, {0, 0});
                else if (a <= 20)
                    gate(a, b, false, {1, 0});
            }
        std::vector<mpq_class> terms(1u << k, 1);
        for (unsigned i = 0; i < 6; ++i) {
            unsigned a = 1 + gen() % inputs, b = 1 + gen() % inputs;
            if (a == b) b = b % inputs + 1;
            bool parity = (gen() % 2) != 0;
            mpq_class q(int(gen() % 13) - 6, 5);
            q.canonicalize();
            if (trial % 8 == 0) {
                // A lone negative character between distinct classes
                // cancels on the whole assignment space.
                parity = true;
                a = 1;
                b = 2;
                q = i ? 1 : -1;
            }
            gate(a, b, parity, {q, 0});
            for (unsigned m = 0; m < terms.size(); ++m) {
                const auto x = (m >> ((a - 1) % k)) & 1u;
                const auto y = (m >> ((b - 1) % k)) & 1u;
                if (parity ? x != y : x && y)
                    terms[m] *= q;
            }
        }
        mpq_class expected;
        for (auto &value : terms)
            expected += value;
        unsigned n = unsigned(prices.size() - 1);
        Projection visible(n + 1, 1);
        visible[0] = 0;
        std::vector<unsigned> rename(n + 1);
        for (unsigned j = 1; j <= n; ++j)
            rename[j] = j;
        std::shuffle(rename.begin() + 1, rename.end(), gen);
        auto permuted = units(n);
        for (unsigned j = 1; j <= n; ++j)
            permuted[rename[j]] = prices[j];
        for (auto &c : rows) {
            for (int &x : c)
                x = x > 0 ? int(rename[x]) : -int(rename[-x]);
            std::shuffle(c.begin(), c.end(), gen);
        }
        std::shuffle(rows.begin(), rows.end(), gen);
        Budget normal(default_work), tail(default_slice_work);
        std::string info;
        auto got = count(n, rows, visible, permuted, normal, info, {}, nullptr, nullptr, &tail);
        check(got && got->feasible && got->total.real == expected && got->total.imag == 0,
              "bad Walsh result " + info);
        check(info.find("Walsh bits=") != std::string::npos && tail.used(), "missed Walsh test " + info);
        if (trial < 10) {
            Budget limit(default_work), short_tail(tail.used() - 1);
            auto retry = count(n, rows, visible, permuted, limit, info, {}, nullptr, nullptr, &short_tail);
            check(!retry || (retry->total.real == expected && retry->total.imag == 0 && retry->feasible),
                  "partial Walsh result escaped");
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
    products_witness();
    products_oracle();
    affine_oracle();
    clique_oracle();
    adaptive_oracle();
    walsh_tables();
    walsh_oracle();
    malformed();
    std::cout << "Priced counts passed, including 1920 exhaustive CNFs, 160 adaptive systems and 96 Walsh systems plus 240 tables\n";
}
