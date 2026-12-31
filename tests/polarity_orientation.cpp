// SPDX-License-Identifier: MIT
#include "direct_count/polarity/count.hpp"
#include <algorithm>
#include <array>
#include <iostream>
#include <random>

using namespace GanakInt::polarity;

namespace {

using Rows = std::vector<std::vector<int>>;
constexpr unsigned n = 10, shown = 4;
constexpr uint64_t limit = 1'000'000;
const std::vector<char> visible{0, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0};

unsigned brute(const Rows &rows, bool weighted) {
    std::array<bool, 1u << shown> found{};
    for (unsigned mask = 0; mask < (1u << n); ++mask) {
        auto holds = [mask](int x) {
            return bool(mask & (1u << (std::abs(x)-1))) == (x > 0);
        };
        bool sat = true;
        for (const auto &row : rows)
            if (!std::any_of(row.begin(), row.end(), holds)) {
                sat = false;
                break;
            }
        if (sat) found[mask % found.size()] = true;
    }
    unsigned answer = 0;
    for (unsigned mask = 0; mask < found.size(); ++mask)
        if (found[mask]) answer += weighted ? ((mask & 1) ? 3 : 2) * ((mask & 2) ? 7 : 5) : 1;
    return answer;
}

Rows chain(std::mt19937 &rng, unsigned trial) {
    // Every hidden variable has a possible head and a test. The pairs are
    // directed along a chain and the triples add forward dependencies.
    auto input = [&]() { return 1 + int(rng() % shown); };
    Rows rows;
    for (int h = 5; h <= 10; ++h) {
        rows.push_back({h, input()});
        rows.push_back({-h, input()});
        if (h > 5) rows.push_back({1-h, h, input()});
        if (h > 6 && (trial == 0 || rng() % 2)) rows.push_back({2-h, 1-h, h, input()});
    }
    std::array<int, n+1> sign{};
    for (unsigned v = 1; v <= n; ++v)
        sign[v] = (trial == 0 ? (v % 2) : (rng() % 2)) ? -1 : 1;
    for (auto &row : rows) {
        for (int &x : row) x *= sign[std::abs(x)];
        std::shuffle(row.begin(), row.end(), rng);
    }
    std::shuffle(rows.begin(), rows.end(), rng);
    return rows;
}

} // namespace

int main() {
    constexpr unsigned seed = 521, cases = 96;
    std::mt19937 rng(seed);
    const Prices prices{{1, {2, 3}}, {2, {5, 7}}};
    unsigned hits = 0;
    for (unsigned trial = 0; trial < cases; ++trial) {
        auto rows = chain(rng, trial);
        const bool weighted = trial % 2;
        const auto expected = brute(rows, weighted);
        Stats stats;
        std::string detail;
        const auto got = count(n, rows, visible, limit, stats, detail, weighted ? &prices : nullptr);
        if (got) ++hits;
        if ((!trial && !got) || (got && (*got != expected || stats.work > limit))) {
            std::cerr << "seed " << seed << " case " << trial << " expected " << expected
                      << " got " << (got ? got->get_str() : detail) << '\n';
            return 1;
        }
    }

    // Three same-sign edges cannot all be reversed into opposite signs.
    Rows cycle{{5, 1}, {-5, 2}, {6, 1}, {-6, 2}, {7, 1}, {-7, 2},
               {5, 6, 3}, {-6, -7, 3}, {5, 7, 3}};
    Stats stats;
    std::string detail;
    if (count(n, cycle, visible, limit, stats, detail) || hits * 5 < cases * 4) {
        std::cerr << "inconsistent cycle accepted or poor coverage, hits " << hits << '\n';
        return 1;
    }
    std::cout << hits << '/' << cases << " signed chains matched exhaustive projected counts\n";
}
