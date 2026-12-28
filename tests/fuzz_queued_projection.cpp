// SPDX-License-Identifier: MIT
#include "direct_count/queued_projection.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <set>

using namespace GanakInt;
using circuit::Clause;
using circuit::Clauses;

static unsigned brute(int n, const Clauses &rows, const Clause &show) {
    std::set<int> distinct;
    for (int mask = 0; mask < (1 << n); ++mask) {
        auto lit = [mask](int x) { return ((mask >> (std::abs(x) - 1)) & 1) == (x > 0); };
        bool sat = true;
        for (const auto &row : rows)
            if (!std::any_of(row.begin(), row.end(), lit)) {
                sat = false;
                break;
            }
        if (!sat) continue;
        int projection = 0;
        for (int x : show) projection = 2 * projection + lit(x);
        distinct.insert(projection);
    }
    return distinct.size();
}

static auto run(int n, const Clauses &rows, const Clause &show, uint64_t limit, std::string &detail) {
    return circuit::with_budget(limit, detail, nullptr, [&](circuit::Budget &work) {
        return queued_projection::count(n, rows, show, [](int x) { return x; }, work, detail);
    });
}

int main() {
    std::string detail;
    // The production size and density checks precede any allocation.
    if (queued_projection::eligible(100000, 200000, 1) ||
        queued_projection::eligible(100001, 199999, 1) ||
        !queued_projection::eligible(100001, 200000, 1)) return 1;
    // Adding unused hidden IDs changes eligibility but never the projected
    // answer. Distinguish the density boundary from the variable ceiling.
    using queued_projection::eligible;
    if (!eligible(100001, 199998, 2) || eligible(100002, 199998, 2) ||
        !eligible(200000, 500001, 2) || eligible(200001, 500001, 2)) return 1;
    // The counter itself is independent of the caller's dispatch heuristic.
    // Move the hidden bit and both shown bits to opposite ends of the range.
    auto padded = run(100002, {{100002, 431}, {-431, 1}}, {100002, 1},
                      1000000, detail);
    if (!padded || *padded != 3) return 1;
    // In the first two cases a hidden bit is not functionally determined.
    // The third case has conflicting requirements only when bit 1 is false.
    auto pure = run(2, {{1, -2}}, {1}, 10000, detail);
    if (!pure || *pure != 2 || detail.find("witnesses 1") == std::string::npos) return 1;
    auto chain = run(3, {{2}, {2, 3}}, {1}, 10000, detail);
    if (!chain || *chain != 2) return 1;
    auto overlap = run(2, {{1, 2}, {1, -2}}, {1}, 10000, detail);
    if (!overlap || *overlap != 1) return 1;
    // A one-sided choice can expose another hidden literal. In the
    // chain (a OR x), (NOT x OR y), (NOT y OR b), only a=b=0 fails.
    // Reversing the chain or flipping hidden polarities cannot change it.
    for (int x : {3, -3}) for (int y : {4, -4}) {
        Clauses implication{{1, x}, {-x, y}, {-y, 2}};
        for (int direction = 0; direction < 2; ++direction) {
            auto result = run(4, implication, {1, 2}, 10000, detail);
            if (!result || *result != 3) return 1;
            std::reverse(implication.begin(), implication.end());
        }
    }
    // Duplicate occurrences can drive a pending row through one to zero
    // in a single assignment. It must still be checked exactly once.
    auto duplicate = run(2, {{2}, {-2, -2, 1}}, {1}, 10000, detail);
    if (!duplicate || *duplicate != 1) return 1;
    auto cycle = run(3, {{2, -3}, {-2, 3}}, {1}, 10000, detail);
    if (cycle || detail != "unresolved hidden variables 2") return 1;
    if (run(2, {{1}}, {1, 1}, 10000, detail) || run(2, {{3}}, {1}, 10000, detail)) return 1;
    auto clash = run(2, {{2}, {-2}}, {1}, 10000, detail);
    if (!clash || *clash != 0) return 1;
    // A wide equality checks the interleaved order on actual live variables.
    Clause bits(64);
    std::iota(bits.begin(), bits.end(), 1);
    Clauses equal{{65}};
    for (int i = 1; i <= 32; ++i) {
        equal.push_back({i, -(i+32)});
        equal.push_back({-i, i+32});
    }
    auto wide = run(65, equal, bits, 1000000, detail);
    if (!wide || *wide != (mpz_class(1) << 32)) return 1;
    // Prefix AND chains expose successive stages through ternary clauses.
    // Equality of the visible words still has exactly 2^32 projections.
    // Separate the input IDs from their stage order and flip both hidden
    // and shown literals. A numeric order would exhaust the small budget.
    {
        Clauses ripple = equal;
        int n = 65;
        for (int first : {1, 33}) {
            int prefix = first;
            for (int bit = first + 1; bit < first + 32; ++bit) {
                int out = ++n;
                ripple.push_back({out, -prefix, -bit});
                ripple.push_back({-out, prefix});
                ripple.push_back({-out, bit});
                prefix = out;
            }
        }
        std::mt19937 gen(823);
        Clause perm(n+1);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin()+1, perm.end(), gen);
        Clause shown;
        for (int v : bits) shown.push_back(perm[v]);
        std::sort(shown.begin(), shown.end());
        for (int &v : perm) if (gen() % 2) v = -v;
        for (auto &row : ripple) {
            for (int &x : row) x = x > 0 ? perm[x] : -perm[-x];
            std::shuffle(row.begin(), row.end(), gen);
        }
        std::shuffle(ripple.begin(), ripple.end(), gen);
        // Exercise both the canonical list and lists shuffled independently
        // of variable IDs, polarity and clause order.
        for (int attempt = 0; attempt < 8; ++attempt) {
            if (attempt) std::shuffle(shown.begin(), shown.end(), gen);
            auto result = run(n, ripple, shown, 1000000, detail);
            if (!result || *result != *wide) return 1;
        }
    }

    std::mt19937 rnd(19709);
    int completed = 0, stopped = 0;
    for (int test = 0; test < 500; ++test) {
        int n = 5 + rnd() % 6;
        int p = 1 + rnd() % (n - 2);
        Clause show(p);
        std::iota(show.begin(), show.end(), 1);
        Clauses rows;
        // Mix forced networks with arbitrary relations. Constraints can
        // overlap a definition or force its opposite sign.
        if (test % 4) {
            for (int x = p + 1; x <= n; ++x) {
                int a = 1 + rnd() % (x - 1), b = 1 + rnd() % (x - 1);
                if (rnd() % 2) a = -a;
                if (rnd() % 2) b = -b;
                rows.push_back({x, -a, -b});
                rows.push_back({-x, a});
                rows.push_back({-x, b});
            }
        }
        int m = rnd() % 10;
        while (m--) {
            Clause row;
            int width = 1 + rnd() % 4;
            while (width--) row.push_back((1 + int(rnd() % n)) * (rnd() % 2 ? 1 : -1));
            rows.push_back(row);
        }
        if (test % 17 == 0) rows.emplace_back();
        mpz_class expected = brute(n, rows, show);
        if (test % 5 == 0) {
            int pad = 64 - p;
            expected <<= pad;
            while (pad--) show.push_back(++n);
        }
        Clause rename(n + 1);
        std::iota(rename.begin(), rename.end(), 0);
        std::shuffle(rename.begin() + 1, rename.end(), rnd);
        for (int &v : show) v = rename[v];
        for (auto &row : rows) {
            for (int &x : row) x = x > 0 ? rename[x] : -rename[-x];
            std::shuffle(row.begin(), row.end(), rnd);
        }
        std::shuffle(rows.begin(), rows.end(), rnd);
        for (unsigned limit : {1U, 20U + unsigned(rnd() % 300), 1000000U}) {
            auto answer = run(n, rows, show, limit, detail);
            if (!answer) {
                if (detail == "work limit") ++stopped;
                continue;
            }
            if (*answer != expected) {
                std::cerr << "case " << test << " expected " << expected << " got " << *answer << '\n';
                return 1;
            }
            if (limit == 1000000U) ++completed;
        }
    }
    std::cout << completed << "/500 full-budget answers, " << stopped << " budget stops\n";
    return completed < 300 || stopped < 500;
}
