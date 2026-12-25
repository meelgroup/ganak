// SPDX-License-Identifier: MIT
#include "src/direct_count/control/priority.hpp"
#include <iostream>
#include <numeric>
#include <stdexcept>

using GanakInt::control::priorities;
using Clauses = std::vector<std::vector<int>>;

static void check(bool ok) {
    if (!ok) throw std::runtime_error("control priority test failed");
}

// The busiest switches drive unrelated outputs. Only the quieter group
// shares outputs with opposing implications. Optional equivalent copies
// model definitions outside the eligible support.
struct Circuit {
    int n = 24;
    Clauses rows;
    Circuit(bool copies, bool conflicts) {
        std::vector<int> gate(25);
        for (int i = 1; i <= 24; ++i) {
            int g = i;
            if (copies) {
                g = ++n;
                rows.push_back({g, -i});
                rows.push_back({-g, i});
            }
            gate[i] = g;
            int width = i <= 8 ? 10 : 16;
            std::vector<int> reverse{g};
            for (int j = 0; j < width; ++j) {
                int x = ++n;
                rows.push_back({-g, x});
                reverse.push_back(-x);
            }
            rows.push_back(reverse);
            // Ensure one use in the other direction, separate from the definition.
            rows.push_back({g, ++n});
        }
        if (conflicts) {
            for (int i = 1; i <= 8; i += 2) {
                int y = ++n;
                rows.push_back({-gate[i], y});
                rows.push_back({-gate[i + 1], -y});
            }
        }
    }
};

int main() {
    std::mt19937 rng(1731);
    unsigned baseline = 0, guided = 0;
    for (bool copies : {false, true}) {
        for (int k = 0; k < 24; ++k) {
            Circuit c(copies, true);
            std::vector<int> name(c.n + 1);
            std::iota(name.begin(), name.end(), 0);
            if (k) {
                std::shuffle(name.begin() + 1, name.begin() + 25, rng);
                std::shuffle(name.begin() + 25, name.end(), rng);
                for (auto &x : name)
                    if (rng() & 1) x = -x;
                for (auto &row : c.rows) {
                    for (int &x : row) x = x < 0 ? -name[-x] : name[x];
                    std::shuffle(row.begin(), row.end(), rng);
                }
                std::shuffle(c.rows.begin(), c.rows.end(), rng);
            }
            const auto input = c.rows;
            auto r = priorities(c.n, 25, c.rows);
            auto again = priorities(c.n, 25, c.rows, r.work);
            check(input == c.rows && r.score.size() == unsigned(c.n + 1));
            check(again.score == r.score && again.work == r.work);
            check(priorities(c.n, 25, c.rows, r.work - 1).score.empty());
            check(r.candidates == 24 && r.training && r.guided > r.baseline);
            check(r.guided_steps < r.base_steps);
            for (int v = 1; v <= c.n; ++v) check((r.score[std::abs(name[v])] > 0) == (v <= 8));
            baseline += r.baseline;
            guided += r.guided;
        }
    }
    std::cout << "Holdout conflicts on 48 variants: frequency " << baseline << " guided " << guided << " of "
              << 48 * 48 << '\n';
    Circuit inert(false, false);
    auto r = priorities(inert.n, 25, inert.rows);
    check(r.candidates == 24 && !r.training && r.score.empty());
    check(priorities(32, 33, {{1, -2}, {2, -3}}).score.empty());
    check(priorities(32, 33, {{-33}}).score.empty());
    check(priorities(100001, 33, {}).work == 0);
    // If frequency already finds the same conflicts, keep the old order.
    Circuit obvious(false, true);
    for (int i = 1; i <= 8; ++i)
        for (int j = 0; j < 12; ++j) obvious.rows.push_back({-i, ++obvious.n});
    auto no_gain = priorities(obvious.n, 25, obvious.rows);
    check(no_gain.training > 0 && no_gain.guided == no_gain.baseline && no_gain.score.empty());
    Circuit c(false, true);
    c.rows.push_back({1});
    c.rows.push_back({2});
    check(priorities(c.n, 25, c.rows).score.empty());
}
