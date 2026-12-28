// SPDX-License-Identifier: MIT
// Compare compiled existential witnesses against exhaustive projection.
#include "src/direct_count/circuit/forward.hpp"
#include "src/direct_count/circuit/projected_peel.hpp"

#include <bit>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>
#include <set>

using namespace GanakInt::circuit;
namespace {
std::mt19937 rng(25043);

void require(bool ok, const std::string &why) {
    if (!ok) {
        std::cerr << why << '\n';
        std::exit(1);
    }
}

unsigned brute(unsigned n, const Clauses &cs, const Projection &visible) {
    std::set<unsigned> models;
    unsigned mask = 0;
    for (unsigned v = 1; v <= n; ++v)
        if (visible[v]) mask |= 1u << (v - 1);
    for (unsigned x = 0; x < (1u << n); ++x) {
        auto holds = [&](int l) { return bool(x >> (var_of(l) - 1) & 1) == (l > 0); };
        auto clause = [&](const Clause &c) { return std::any_of(c.begin(), c.end(), holds); };
        if (std::all_of(cs.begin(), cs.end(), clause)) models.insert(x & mask);
    }
    return models.size();
}

unsigned trial(unsigned n, Clauses cs, Projection visible) {
    unsigned expected = brute(n, cs, visible), hits = 0;
    std::string detail;
    for (int copy = 0; copy < 2; ++copy) {
        auto got = with_budget(50'000'000, detail, nullptr, [&](Budget &b) {
            return count_witness(n, cs, visible, b, detail);
        });
        if (got) {
            require(*got == expected, "projected count mismatch " + detail);
            ++hits;
        }
        auto peeled = with_budget(32'000'000, detail, nullptr, [&](Budget &b) {
            return peel::count(n, cs, visible, b, detail);
        });
        require(peeled && *peeled == expected, "residual projection mismatch " + detail);
        if (copy) break;
        Clause perm(n + 1);
        std::iota(perm.begin(), perm.end(), 0);
        std::shuffle(perm.begin() + 1, perm.end(), rng);
        Projection other(n + 1);
        for (unsigned v = 1; v <= n; ++v) other[perm[v]] = visible[v];
        visible.swap(other);
        for (auto &row : cs) {
            for (int &l : row) l = l > 0 ? perm[l] : -perm[-l];
            std::shuffle(row.begin(), row.end(), rng);
        }
        std::shuffle(cs.begin(), cs.end(), rng);
    }
    return hits;
}

void splits() {
    // More than twelve hidden variables force the residual method to
    // consider a split. Both branches can witness the same projection.
    unsigned hits = 0;
    constexpr int n = 18;
    Projection visible(n + 1);
    for (int v = 1; v <= 4; ++v) visible[v] = 1;
    for (int i = 0; i < 16; ++i) {
        Clauses cs;
        for (int j = 0; j < 56; ++j) {
            Clause row;
            while (row.size() < 3) {
                int v = 1 + rng() % n;
                if (std::none_of(row.begin(), row.end(), [&](int x) { return var_of(x) == v; }))
                    row.push_back(rng() % 2 ? v : -v);
            }
            cs.push_back(std::move(row));
        }
        std::string detail;
        auto got = with_budget(32'000'000, detail, nullptr, [&](Budget &b) {
            return peel::count(n, cs, visible, b, detail);
        });
        require(got && *got == brute(n, cs, visible), "hidden split mismatch " + detail);
        if (detail.find(" calls 1 ") == std::string::npos) ++hits;
    }
    require(hits > 0, "no hidden split tested");
}

void large() {
    // All five-subsets must contain a true bit, so at most four zeros
    // are possible. A separate wide disjunction keeps 26 visible inputs
    // live. The many distinct tests exercise packed prefix evaluation.
    unsigned allowed = 0;
    Clauses cs;
    for (unsigned m = 0; m < (1u << 12); ++m) {
        if (std::popcount(m) < 5) ++allowed;
        if (std::popcount(m) != 5) continue;
        auto &c = cs.emplace_back();
        for (int i = 0; i < 12; ++i)
            if (m >> i & 1) c.push_back(i + 1);
    }
    cs.emplace_back();
    for (int i = 13; i <= 26; ++i) cs.back().push_back(i);
    Projection visible(27, 1);
    visible.front() = 0;
    std::string detail;
    auto run = [&](Budget &b) { return count_witness(26, cs, visible, b, detail); };
    require(!with_budget(1, detail, nullptr, run), "tiny budget accepted");
    auto got = with_budget(250'000'000, detail, nullptr, run);
    require(got && *got == allowed * ((1u << 14) - 1) && detail.find("prefix") != std::string::npos,
            "prefix count mismatch or decline " + detail);

    // Existentially eliminating t from (t OR A) AND (!t OR B) gives
    // A OR B. The all-false valuation is the only one with no witness.
    Clauses wide{{97}, {-97}};
    for (int v = 1; v <= 96; ++v) wide[v % 2].push_back(v);
    visible.assign(98, 1);
    visible.front() = visible.back() = 0;
    got = with_budget(32'000'000, detail, nullptr, [&](Budget &b) {
        return count_witness(97, wide, visible, b, detail);
    });
    require(got && *got == (mpz_class(1) << 96) - 1, "wide projection mismatch " + detail);
}

void batched() {
    // Independent unused visible coordinates lift the brute force
    // answer by a power of two. Unused hidden coordinates do not.
    constexpr unsigned bound = 16400;
    unsigned accepted = 0;
    for (unsigned attempt = 0; attempt < 128; ++attempt) {
        Clauses cs;
        Projection active(11);
        for (int i = 1; i <= 5; ++i) active[i] = 1;
        for (int y = 6; y <= 10; ++y) {
            int a = 1 + rng() % (y-1), b = 1 + rng() % (y-1);
            cs.insert(cs.end(), {{-y, a}, {-y, b}, {y, -a, -b}});
        }
        for (int j = 0; j < 5; ++j) {
            Clause clause;
            for (int k = 0; k < 3; ++k)
                clause.push_back((rng()%2 ? 1 : -1) * int(1 + rng()%10));
            cs.push_back(std::move(clause));
        }
        if (!attempt) cs = {{6, 1}, {-6, -1}};
        if (attempt == 1) cs = {{6}, {-6}};
        mpz_class expect = mpz_class(brute(10, cs, active)) << 59;
        Projection visible(bound + 1);
        std::copy(active.begin(), active.end(), visible.begin());
        std::fill(visible.begin() + 11, visible.begin() + 70, 1);
        std::string detail;
        for (uint64_t cap : {1u, 32'000'000u}) {
            auto result = with_budget(cap, detail, nullptr, [&](Budget &b) {
                return count_witness(bound, cs, visible, b, detail);
            });
            if (cap == 1) require(!result, "ignored batched witness work limit");
            if (cap > 1 && attempt < 2) require(bool(result), "constant witness declined");
            if (result) {
                require(*result == expect, "batched witness count mismatch at " +
                        std::to_string(attempt) + " got " + result->get_str() + " expected " + expect.get_str() + " " + detail);
                accepted += detail.find("batched witness") != std::string::npos;
            }
        }
    }
    require(accepted >= 64, "insufficient batched witness coverage");
    std::cout << accepted << " batched witnesses checked\n";
}
} // namespace

int main() {
    unsigned hits = 0;
    for (unsigned round = 0; round < 600; ++round) {
        const unsigned n = 5 + rng() % 6;
        Projection visible(n + 1);
        Clauses cs;
        for (unsigned v = 1; v <= n; ++v) visible[v] = rng() % 2;
        if (round % 2) {
            // Gate constraints with additional arbitrary uses of either
            // sign, plus unused variables, aliases and constants.
            for (int v = 3; v <= int(n); ++v) {
                int a = 1 + rng() % (v - 1), b = 1 + rng() % (v - 1);
                int y = rng() % 2 ? v : -v;
                if (rng() % 2) cs.insert(cs.end(), {{-y, a}, {-y, b}, {y, -a, -b}});
                else cs.insert(cs.end(), {{y, a, -b}, {y, -a, b}, {-y, a, b}, {-y, -a, -b}});
            }
        }
        const unsigned extra = 1 + rng() % 18;
        for (unsigned j = 0; j < extra; ++j) {
            auto &c = cs.emplace_back();
            const unsigned length = 2 + rng() % 4;
            for (unsigned k = 0; k < length; ++k) {
                int v = 1 + rng() % n;
                c.push_back(rng() % 2 ? v : -v);
            }
        }
        hits += trial(n, std::move(cs), std::move(visible));
    }
    require(hits >= 500, "insufficient successful compilations");
    splits();
    large();
    batched();
    std::cout << hits << " exhaustive checks and packed specialization passed\n";
}
