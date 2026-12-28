// SPDX-License-Identifier: MIT
#include "src/direct_count/cliques/count.hpp"

#if defined(GANAK_PORTABLE_CLIQUE_TEST) && defined(__SIZEOF_INT128__)
#error "the portable clique test must build without __int128"
#endif

#include <bit>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>

namespace {
using namespace GanakInt;
using circuit::Formula;
std::mt19937 rng(170331);

void require(bool ok, const char *why) {
    if (!ok) {
        std::cerr << why << '\n';
        std::exit(1);
    }
}

void append(Formula &f, unsigned vertices, int k, int sign) {
    for (unsigned s = 0; s < (1u << vertices); ++s) {
        if (std::popcount(s) != k) continue;
        auto &row = f.clauses.emplace_back();
        int edge = 0;
        for (unsigned i = 1; i < vertices; ++i)
            for (unsigned j = 0; j < i; ++j) {
                ++edge;
                if ((s >> i) & (s >> j) & 1) row.push_back(sign * edge);
            }
        row.push_back((rng() % 2 ? 1 : -1) * int(++f.n));
    }
}

// Exhaust all variables for small cases. Otherwise exhaust the edges
// and count satisfying extensions by inspecting the original clauses,
// whose last literals are distinct private variables by construction.
mpz_class brute(const Formula &f, unsigned edges) {
    bool all = f.n <= 18;
    mpz_class answer = 0;
    for (unsigned a = 0; a < (1u << (all ? f.n : edges)); ++a) {
        unsigned free = 0;
        bool ok = true;
        for (const auto &row : f.clauses) {
            bool sat = false;
            for (int l : row) {
                unsigned v = circuit::var_of(l);
                if (!all && v > edges) continue;
                if (bool(a >> (v - 1) & 1) == (l > 0)) {
                    sat = true;
                    break;
                }
            }
            if (all && !sat) {
                ok = false;
                break;
            }
            if (!all && sat) ++free;
        }
        if (ok) answer += mpz_class(1) << free;
    }
    return answer;
}

std::optional<mpz_class> run(const Formula &f, uint64_t limit = 10'000'000) {
    std::string detail;
    return circuit::with_budget(limit, detail, nullptr, [&](circuit::Budget &work) {
        return cliques::count(f.n, f.clauses, work, detail);
    });
}

void permute(Formula &f) {
    std::vector<int> names(f.n + 1);
    std::iota(names.begin(), names.end(), 0);
    std::shuffle(names.begin() + 1, names.end(), rng);
    // Complementing any subset of the input variables preserves the
    // answer, including independently oriented shared edges.
    for (auto &v : names)
        if (rng() % 2) v = -v;
    std::shuffle(f.clauses.begin(), f.clauses.end(), rng);
    for (auto &row : f.clauses) {
        for (int &l : row) l = (l > 0 ? 1 : -1) * names[circuit::var_of(l)];
        std::shuffle(row.begin(), row.end(), rng);
    }
}
} // namespace

int main() {
    for (unsigned round = 0; round < 72; ++round) {
        unsigned n = round % 3 == 2 ? 6 : 5, edges = n * (n - 1) / 2;
        Formula f{edges, {}};
        append(f, n, 4, round % 2 ? -1 : 1);
        unsigned extra = round % 3 ? 1 + rng() % 4 : rng() % 2;
        for (unsigned j = 0; j < extra; ++j)
            append(f, n, round % 3 ? 3 + rng() % 3 : 5, rng() % 2 ? -1 : 1);
        mpz_class expected = brute(f, edges);
        require(run(f) == expected, "Wrong count or decline");
        require(!run(f, f.n + f.clauses.size() * 64), "Exhaustion must decline");
        auto padded = f;
        padded.n += 3;
        permute(padded);
        require(run(padded) == (expected << 3), "Unused variables lost");

        Formula bad = f;
        bad.clauses[0][0] *= -1;
        require(!run(bad), "Mixed signs accepted");
        bad = f;
        bad.clauses[0][0] = bad.clauses[0][1];
        require(!run(bad), "Repeated edge accepted");
        bad = f;
        bad.clauses[0].back() = bad.clauses[1].back();
        require(!run(bad), "Shared leaf accepted");
        bad = f;
        const int leaf = bad.clauses[0].back();
        bad.clauses[0] = bad.clauses.back();
        bad.clauses[0].back() = leaf;
        bad.clauses.pop_back();
        --bad.n;
        require(!run(bad), "Missing clique accepted");
        bad = f;
        std::swap(bad.clauses[0][3], bad.clauses[1][4]);
        require(!run(bad), "Incomplete support accepted");

        for (int i = 0; i < 3; ++i) {
            permute(f);
            require(run(f) == expected, "Permutation changed count");
        }
    }

    // On a complete 3-vertex core, six copies give a 60-bit bound
    // and seven give 69, straddling the portable accumulator limit.
    // Sixteen copies still fit each transform but give a 150-bit
    // bound. Eighty copies force direct pairs even with native 128.
    for (unsigned copies : {6u, 7u, 16u, 80u}) {
        Formula wide{10, {}};
        for (unsigned i = 0; i < copies; ++i) append(wide, 5, 3, 1);
        auto expected = brute(wide, 10);
        permute(wide);
        require(run(wide) == expected, "Wide fallback changed count");
    }

    // Exercise both bits above 64 and require recognition before giving
    // up at a small work cap, without building the order-ten graph table.
    Formula large{66, {}};
    append(large, 12, 3, 1);
    append(large, 12, 4, -1);
    for (int i = 0; i < 4; ++i) {
        permute(large);
        std::string detail;
        auto z = circuit::with_budget(100'000, detail, nullptr, [&](circuit::Budget &work) {
            return cliques::count(large.n, large.clauses, work, detail);
        });
        require(!z && detail == "work limit", "Large relabeling failed recognition");
    }
}
