// SPDX-License-Identifier: MIT
#include "src/direct_count/control/shared_guard.hpp"

#include <cstdlib>
#include <random>

using namespace GanakInt::circuit;
using GanakInt::control::count_shared;
using GanakInt::control::GuardMode;

static void require(bool ok) {
    if (!ok) std::abort();
}

static unsigned brute(unsigned n, const Clauses &rows) {
    unsigned result = 0;
    for (unsigned j = 0; j < (1u << n); ++j) {
        bool valid = true;
        for (const auto &row : rows) {
            bool sat = false;
            for (int l : row)
                if (bool(j >> (var_of(l) - 1) & 1) == (l > 0)) {
                    sat = true;
                    break;
                }
            if (!sat) {
                valid = false;
                break;
            }
        }
        result += valid;
    }
    return result;
}

int main() {
    std::mt19937 rng(3643);
    std::string info;
    for (int i = 0; i < 10; ++i) {
        Clause guard;
        for (int x = 1; x <= 16; ++x) guard.push_back(rng() & 1 ? x : -x);
        Clauses rows{guard, guard, {-guard[0], 17}, {guard[2], -18}, {-17, 18}, {1, -1}};
        rows[0].push_back(17);
        rows[1].push_back(-18);
        for (auto &row : rows) std::shuffle(row.begin(), row.end(), rng);
        std::shuffle(rows.begin(), rows.end(), rng);
        Budget b(default_work_limit);
        auto z = count_shared(19, rows, b, info).count;
        require(z && *z == brute(19, rows));
    }
    // A satisfied common guard frees all 20 payload bits. Its unique
    // falsifying assignment forces the whole payload. Seven unused bits.
    Clause guard;
    for (int x = 1; x <= 64; ++x) guard.push_back(x % 3 ? x : -x);
    Clauses rows;
    for (int x = 65; x <= 84; ++x) {
        rows.push_back(guard);
        rows.back().push_back(x);
        rows.back().push_back(x);
    }
    Budget b(default_work_limit);
    auto z = count_shared(91, rows, b, info).count;
    mpz_class expected = ((((mpz_class(1) << 64) - 1) << 20) + 1) << 7;
    require(z && *z == expected && info.find("guards=1 ") != std::string::npos);
    Budget small(b.used() - 1);
    const auto exhausted = count_shared(91, rows, small, info);
    require(!exhausted.count && exhausted.hit_limit);
    const auto skipped = count_shared(1, {{1}}, b, info, GuardMode::overlapping);
    require(!skipped.count && !skipped.hit_limit);
    require(!count_shared(1, {{2}}, b, info).count);
    require(!count_shared(1, {{0}}, b, info).count);
    require(count_shared(1, {{}}, b, info).count == 0);
    // A wide guard controls every variable of a path. When true,
    // the path admits all bit strings with no consecutive zeros.
    // When false, it forces the all-ones string.
    Clause prefix;
    for (int i = 1; i <= 20; ++i) prefix.push_back(i % 2 ? i : -i);
    Clauses path;
    mpz_class a = 1, next = 2;
    for (int i = 21; i <= 45; ++i) {
        path.push_back(prefix);
        path.back().push_back(i);
        if (i > 21) path.push_back({i - 1, i});
        mpz_class sum = a + next;
        a = next;
        next = sum;
    }
    Budget diagrams(default_work_limit);
    auto value = count_shared(52, path, diagrams, info, GuardMode::overlapping_with_diagrams).count;
    mpz_class wanted = ((((mpz_class(1) << 20) - 1) * a) + 1) << 7;
    require(value && *value == wanted && info.find("guards=1 ") != std::string::npos);
    require(info.find("diagrams=") != std::string::npos && info.find("diagrams=0") == std::string::npos);
    Budget limited(diagrams.used() - 1);
    require(count_shared(52, path, limited, info, GuardMode::overlapping_with_diagrams).hit_limit);
    return 0;
}
