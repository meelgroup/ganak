// SPDX-License-Identifier: MIT
#include "src/direct_count/coverage/count.hpp"
#if defined(__SIZEOF_INT128__)
#include "src/direct_count/coverage/obligations.hpp"
#include <iostream>
#include <random>

namespace {
using namespace GanakInt::coverage;
using GanakInt::circuit::Clause;
using GanakInt::circuit::Formula;

std::mt19937 rng(1931);
void require(bool ok, const char *why) {
    if (!ok)
        throw std::runtime_error(why);
}

void scramble(Formula &f) {
    std::vector<int> perm;
    for (int v = 1; v <= int(f.n); ++v)
        perm.push_back(rng() % 2 ? -v : v);
    std::shuffle(perm.begin(), perm.end(), rng);
    std::shuffle(f.clauses.begin(), f.clauses.end(), rng);
    for (auto &row : f.clauses) {
        std::shuffle(row.begin(), row.end(), rng);
        for (int &lit : row)
            lit = (lit < 0 ? -1 : 1) * perm[std::abs(lit) - 1];
    }
}

void one_hot(Formula &f, int first, int size) {
    Clause choose;
    for (int i = first; i < first + size; ++i) {
        for (int j : choose)
            f.clauses.push_back({-i, -j});
        choose.push_back(i);
    }
    f.clauses.push_back(choose);
}

int either(Formula &f, int a, int b) {
    int t = int(++f.n);
    f.clauses.insert(f.clauses.end(), {{-t, a, b}, {t, -a}, {t, -b}});
    return t;
}

// Each group chooses one of six labels. The first three labels require
// another first-half choice in the next group. There are exactly k + 1
// monotone half sequences and three labelled choices at each position.
void chain(bool nested) {
    constexpr unsigned k = 97, unused = 5;
    Formula f{6 * k + unused, {}};
    mpz_class expected = (k + 1) << unused;
    for (int i = 1; i <= 6 * int(k); i += 6) {
        one_hot(f, i, 6);
        expected *= 3;
        if (i > 6) {
            for (int j = i - 6; j < i - 3; ++j) {
                if (nested) {
                    const int output = either(f, either(f, i, i + 1), i + 2);
                    f.clauses.push_back({-j, output});
                } else
                    f.clauses.push_back({-j, i, i + 1, i + 2});
            }
        }
    }
    scramble(f);
    std::string method;
    uint64_t used = 0, repeated = 0;
    require(count(f.n, f.clauses, default_work, method, &used) == expected, "chain count");
    require(method.find("conditional coverage supports=96 ") != std::string::npos, "live width");
    require(!nested || method.starts_with("inlined ORs"), "nested definition");
    require(used && count(f.n, f.clauses, used, method, &repeated) == expected && repeated == used,
            "exact work limit");
    require(!count(f.n, f.clauses, used - 1, method, &repeated) && repeated == used - 1 &&
                method == "work limit",
            "partial table escaped");
    require(!count(f.n, f.clauses, 0, method, &repeated) && !repeated, "disabled");
}

// Touch every bit in both the local choice and live support masks.
// Source i requires the pairs (i-1, i) and (i, i+1) at the destination,
// so exactly the same destination index must be chosen.
void full_width() {
    Formula f{128, {}};
    one_hot(f, 1, 64);
    one_hot(f, 65, 64);
    for (int i = 1; i <= 64; ++i) {
        int next = i % 64 + 1;
        f.clauses.push_back({-i, 64 + i, 64 + next});
        f.clauses.push_back({-next, 64 + i, 64 + next});
    }
    std::string method;
    Budget budget(default_work);
    require(obligations::Counter(budget).run({f.n, f.clauses, budget}, method) == 64, "full width count");
    require(method.find("width=64 ") != std::string::npos, "full width missing");
    f.clauses.push_back({-1, 65, 67});
    require(!obligations::Counter(budget).run({f.n, f.clauses, budget}, method), "65 simultaneous supports");
}

unsigned brute(const Formula &f) {
    unsigned result = 0;
    for (unsigned assignment = 0; assignment < (1u << f.n); ++assignment) {
        bool ok = true;
        for (const auto &row : f.clauses) {
            bool sat = false;
            for (int lit : row)
                sat |= bool(assignment & (1u << (std::abs(lit) - 1))) == (lit > 0);
            if (!sat) {
                ok = false;
                break;
            }
        }
        result += ok;
    }
    return result;
}

void mutations() {
    unsigned accepted = 0;
    for (unsigned trial = 0; trial < 500; ++trial) {
        // Paths rather than cliques allow several labels to be selected
        // locally. Exercise joint guards, mandatory clauses, cycles, and
        // suppliers in the requesting block.
        Formula f{12, {{-1, 5, 9}, {-2, 5, 9}, {-3, -1, 5, 9}, {-9, 1, 5}, {-10, 5, 1},
                       {-5, 6, 9}, {-6, 6, 9}, {-8, -9, 1}}};
        for (int i : {1, 5, 9}) {
            f.clauses.push_back({i, i + 1, i + 2, i + 3});
            for (int j = i; j < i + 3; ++j)
                f.clauses.push_back({-j, -j - 1});
        }
        if (trial % 2)
            f.clauses.push_back({5, 9, 5});
        if (trial % 3 == 0) {
            auto &row = f.clauses[rng() % f.clauses.size()];
            int &v = row[rng() % row.size()];
            v = -v;
        }
        for (unsigned k = rng() % 6; k; --k) {
            auto &row = f.clauses.emplace_back();
            for (unsigned j = 1 + rng() % 5; j; --j) {
                const int v = int(1 + rng() % f.n);
                row.push_back(rng() % 2 ? v : -v);
            }
        }
        scramble(f);
        const unsigned expected = brute(f);
        Budget budget(default_work);
        std::string method;
        const auto result = obligations::Counter(budget).run({f.n, f.clauses, budget}, method);
        if (result) {
            require(*result == expected, "kernel mismatch");
            ++accepted;
        }
        if (auto z = count(f.n, f.clauses, default_work, method))
            require(*z == expected, "dispatcher mismatch");
        for (auto &row : f.clauses)
            for (int &lit : row)
                if (std::abs(lit) % 2)
                    lit = -lit;
        Budget flipped(default_work);
        require(obligations::Counter(flipped).run({f.n, f.clauses, flipped}, method) == result &&
                    flipped.used() == budget.used(),
                "polarity-dependent work");
    }
    require(accepted > 350, "too many declines");
    std::cout << accepted << " conditional counts matched exhaustive enumeration\n";
}
} // namespace

int main() {
    chain(false);
    chain(true);
    full_width();
    mutations();
}
#else
int main() { return 0; }
#endif
