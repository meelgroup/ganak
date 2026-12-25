// SPDX-License-Identifier: MIT
// Optional test, links CaDiCaL in addition to the standalone counter.
#include "src/direct_count/control/backbone.hpp"

#include <algorithm>
#include <cstdlib>
#include <numeric>
#include <random>

using namespace GanakInt;
using namespace GanakInt::circuit;
namespace {
void require(bool ok) {
    if (!ok) std::abort();
}

unsigned brute(const Formula &f) {
    unsigned result = 0;
    for (unsigned j = 0; j < (1u << f.n); ++j) {
        bool valid = true;
        for (const auto &row : f.clauses) {
            bool sat = false;
            for (int l : row) sat |= bool(j >> (var_of(l) - 1) & 1) == (l > 0);
            if (!sat) {
                valid = false;
                break;
            }
        }
        result += valid;
    }
    return result;
}
} // namespace

int main() {
    std::mt19937 rng(481);
    std::string info;
    for (unsigned i = 0; i < 160; ++i) {
        // A certified OR, one removed gate and one genuinely free bit.
        Formula f{10, {{-1, 8}, {-2, 8}, {1, 2, -8}, {-3, 8}}};
        for (unsigned j = 0; j < i % 23; ++j) {
            Clause row;
            for (int k = 0; k < 3; ++k) row.push_back((rng() & 1 ? 1 : -1) * int(1 + rng() % 7));
            f.clauses.push_back(std::move(row));
        }
        Budget b(default_work_limit);
        auto z = control::count_backbone(f, {8}, 1, b, info);
        require(z && *z * 2 == brute(f));
        auto u = simplify(f, b);
        if (!u.unsatisfiable && u.formula.n) control::backbone::force(u, b);
        require((u.unsatisfiable ? 0u : brute(u.formula) << u.free) == brute(f));
    }
    Formula f{124, {{-1, 122}, {-2, 122}, {1, 2, -122}}};
    for (int x = 3; x <= 119; x += 3)
        for (int a : {-1, 1})
            for (int b : {-1, 1}) f.clauses.push_back({x, a * (x + 1), b * (x + 2)});
    Budget b(default_work_limit);
    auto z = control::count_backbone(f, {122}, 1, b, info);
    require(z && *z == (mpz_class(1) << (124 - 1 - 1 - 39)));
}
