// SPDX-License-Identifier: MIT
// Brute-force fuzzer of the weighted selector-cover counter: random blocks
// with optional selectors over shared rows, rational weights on any literal,
// compared with the sum over all assignments.
#include "src/direct_count/coverage/count.hpp"
#if defined(__SIZEOF_INT128__)
#include "src/direct_count/coverage/weighted.hpp"
#include <cstdlib>
#include <iostream>
#include <random>

using namespace GanakInt;
using coverage::weighted::Weights;
using Q = mpq_class;
static std::mt19937_64 rng(90417);
static unsigned R(unsigned n) { return unsigned(rng() % n); }
static void require(bool ok, const char *why) {
    if (!ok) {
        std::cerr << "FAILED: " << why << std::endl;
        std::exit(1);
    }
}
struct Case {
    unsigned n = 0;
    circuit::Clauses cls;
    Weights w;
};
static Q random_weight(unsigned kind) {
    // kind 0: positive, 1: may be zero, 2: may be negative
    int num = int(R(9)) + 1;
    if (kind == 1 && !R(4))
        num = 0;
    if (kind == 2 && !R(3))
        num = -num;
    Q q(num, int(R(7)) + 1);
    q.canonicalize();
    return q;
}
// shape 0: unequal blocks; 1: copies of one block; 2: copies with a few weights
static Case generate(unsigned shape, unsigned kind, bool weighted) {
    while (true) {
        Case c;
        const unsigned blocks = 1 + R(4), rows = 1 + R(5);
        std::vector<std::vector<int>> row(rows);
        // The template of a block: private clauses, and per row the guards of its selector.
        struct Shape {
            unsigned priv;
            circuit::Clauses local;
            std::vector<circuit::Clauses> guards; // empty: no selector in this row
        };
        auto make = [&] {
            Shape s;
            s.priv = 1 + R(4);
            auto lit = [&] { return (R(2) ? 1 : -1) * int(1 + R(s.priv)); };
            for (unsigned i = R(3); i--;) {
                circuit::Clause x;
                for (unsigned j = 1 + R(3); j--;)
                    x.push_back(lit());
                s.local.push_back(x);
            }
            s.guards.resize(rows);
            for (unsigned r = 0; r < rows; r++) {
                if (r && !R(4)) { // repeat the previous row: interchangeable rows
                    s.guards[r] = s.guards[r - 1];
                    continue;
                }
                if (!R(4))
                    continue;
                for (unsigned i = 1 + R(2); i--;) {
                    circuit::Clause x;
                    for (unsigned j = 1 + R(2); j--;)
                        x.push_back(lit());
                    s.guards[r].push_back(x);
                }
            }
            return s;
        };
        Shape common = make();
        for (unsigned b = 0; b < blocks; b++) {
            const Shape s = shape == 0 ? make() : common;
            const int base = int(c.n);
            c.n += s.priv;
            auto shift = [&](int l) { return l > 0 ? l + base : l - base; };
            for (auto x : s.local) {
                for (auto &l : x)
                    l = shift(l);
                c.cls.push_back(x);
            }
            for (unsigned r = 0; r < rows; r++) {
                if (s.guards[r].empty())
                    continue;
                const int z = int(++c.n);
                row[r].push_back(z);
                for (auto x : s.guards[r]) {
                    for (auto &l : x)
                        l = shift(l);
                    x.push_back(-z);
                    c.cls.push_back(x);
                }
            }
        }
        for (unsigned i = R(2); i--;) // variables outside every block
            ++c.n;
        bool ok = c.n <= 16;
        for (const auto &x : row) {
            ok &= !x.empty() || !R(8); // an empty row makes the formula unsatisfiable
            c.cls.push_back(x);
        }
        if (!ok)
            continue;
        c.w.assign(c.n + 1, {Q(1), Q(1)});
        const unsigned chance = shape == 2 ? 6 : 2;
        if (weighted)
            for (unsigned v = 1; v <= c.n; v++)
                if (!R(chance))
                    c.w[v] = {random_weight(kind), random_weight(kind)};
        return c;
    }
}
// Rename, negate (swapping the two weights) and shuffle.
static void permute(Case &c) {
    std::vector<int> p(c.n);
    for (unsigned i = 0; i < c.n; i++)
        p[i] = (R(2) ? -1 : 1) * int(i + 1);
    std::shuffle(p.begin(), p.end(), rng);
    Weights w(c.n + 1, {Q(1), Q(1)});
    for (unsigned v = 1; v <= c.n; v++) {
        const int to = p[v - 1];
        w[std::abs(to)] = to > 0 ? c.w[v] : std::array<Q, 2>{c.w[v][1], c.w[v][0]};
    }
    c.w = w;
    std::shuffle(c.cls.begin(), c.cls.end(), rng);
    for (auto &x : c.cls) {
        std::shuffle(x.begin(), x.end(), rng);
        for (auto &l : x)
            l = (l > 0 ? 1 : -1) * p[std::abs(l) - 1];
    }
}
static Q brute(const Case &c, bool &feasible) {
    Q total = 0;
    feasible = false;
    for (unsigned a = 0; a < (1u << c.n); a++) {
        bool ok = true;
        for (const auto &x : c.cls) {
            bool sat = false;
            for (int l : x)
                sat |= bool((a >> (std::abs(l) - 1)) & 1) == (l > 0);
            if (!sat) {
                ok = false;
                break;
            }
        }
        if (!ok)
            continue;
        feasible = true;
        Q w = 1;
        for (unsigned v = 1; v <= c.n; v++)
            w *= c.w[v][(a >> (v - 1)) & 1];
        total += w;
    }
    return total;
}

int main() {
    unsigned counted = 0, declined = 0, separated = 0, grouped = 0;
    std::map<std::string, unsigned> reasons;
    const unsigned cases = 6000;
    for (unsigned i = 0; i < cases; i++) {
        const unsigned kind = i % 3;
        Case c = generate(R(3), kind, i % 7 != 0);
        if (R(2))
            permute(c);
        bool feasible = false;
        const Q expected = brute(c, feasible);
        circuit::Budget budget(1'000'000'000);
        std::string detail;
        const auto got = coverage::weighted::count(c.n, c.cls, c.w, budget, detail);
        {
            // The vector and the plain arithmetic give the same answer or decline together.
            circuit::Budget again(1'000'000'000);
            std::string text;
            const auto plain = coverage::weighted::count(c.n, c.cls, c.w, again, text, true);
            require(bool(plain) == bool(got) && (!got || plain->total == got->total), "portable arithmetic differs");
        }
        if (!got) {
            ++declined;
            ++reasons[detail.substr(0, detail.find(','))];
            continue;
        }
        ++counted;
        if (got->total != expected || (got->feasible && !feasible) || (kind == 0 && got->feasible != feasible)) {
            std::cerr << "case " << i << ": counted " << got->total << ", expected " << expected << " (" << detail
                      << ")\np cnf " << c.n << " " << c.cls.size() << "\n";
            for (unsigned v = 1; v <= c.n; v++)
                std::cerr << "c p weight " << v << " " << c.w[v][1] << " 0\nc p weight -" << v << " " << c.w[v][0]
                          << " 0\n";
            for (const auto &x : c.cls) {
                for (int l : x)
                    std::cerr << l << " ";
                std::cerr << "0\n";
            }
            return 1;
        }
        separated += detail.find("|0 ") == std::string::npos;
        const auto at = detail.find("rows ");
        unsigned rows = 0, groups = 0;
        if (at != std::string::npos && std::sscanf(detail.c_str() + at, "rows %u groups %u", &rows, &groups) == 2)
            grouped += groups < rows;
    }
    std::cout << "weighted covers: " << counted << " counted, " << declined << " declined, " << separated
              << " with a separator, " << grouped << " with grouped rows" << std::endl;
    for (const auto &[why, times] : reasons)
        std::cout << "  declined " << times << ": " << why << std::endl;
    require(counted * 2 > cases, "too few recognised covers");
    require(separated > 50 && grouped > 50, "the split or the row groups were not exercised");

    // A larger system with a closed form: each block has one bit that
    // enables all of its selectors, so a set A of enabled blocks leaves
    // 2^|A| - 1 ways to cover each row.
    for (unsigned rows : {12u, 62u, 63u, 126u}) {
        const unsigned blocks = 5;
        Case c;
        std::vector<std::vector<int>> row(rows);
        for (unsigned b = 0; b < blocks; b++) {
            const int x = int(++c.n);
            for (unsigned r = 0; r < rows; r++) {
                const int z = int(++c.n);
                row[r].push_back(z);
                c.cls.push_back({-z, x});
            }
        }
        for (const auto &x : row)
            c.cls.push_back(x);
        c.w.assign(c.n + 1, {Q(1), Q(1)});
        // sum over the set A of blocks with x = 1: (2^|A| - 1)^rows
        mpz_class expected = 0;
        for (unsigned a = 0; a <= blocks; a++) {
            mpz_class term;
            mpz_ui_pow_ui(term.get_mpz_t(), (1ul << a) - 1, rows);
            mpz_class ways;
            mpz_bin_uiui(ways.get_mpz_t(), blocks, a);
            expected += ways * term;
        }
        circuit::Budget budget(1'000'000'000);
        std::string detail;
        const auto got = coverage::weighted::count(c.n, c.cls, c.w, budget, detail);
        require(got && got->total == Q(expected), "closed form of equal blocks");
    }
    return 0;
}
#else
int main() { return 0; }
#endif
