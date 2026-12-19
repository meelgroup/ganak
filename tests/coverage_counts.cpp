// SPDX-License-Identifier: MIT
#include "src/coverage/count.hpp"
#if defined(__SIZEOF_INT128__)
#include "src/coverage/domains.hpp"
#include "src/coverage/moments.hpp"
#include <iostream>

#include <random>
using namespace GanakInt::coverage;
using namespace GanakInt::coverage::generic;
using Z = mpz_class;
static std::mt19937_64 rng(7459);
unsigned R(unsigned n) { return rng() % n; }
int sign() { return R(2) ? -1 : 1; }
void require(bool ok, const char *why) {
    if (!ok)
        throw std::runtime_error(why);
}
struct TestCNF {
    unsigned n = 0;
    Clauses cls;
};
// Independent oracle: combine every possible local choice by Boolean OR.
Z enumerate_choices(const System &sys, bool fixed = false) {
    auto N = 1u << sys.rows;
    std::vector<Z> dp(N);
    dp[0] = sys.independent;
    for (auto &[h, k] : sys.types) {
        std::vector<Z> choices(N);
        for (auto [s, w] : h) {
            auto t = s;
            while (true) {
                choices[unsigned(t)] += as_mpz(w);
                if (fixed || t == 0)
                    break;
                t = (t - 1) & s;
            }
        }
        for (unsigned copy = 0; copy < k; copy++) {
            std::vector<Z> next(N);
            for (unsigned a = 0; a < N; ++a)
                for (unsigned b = 0; b < N; ++b)
                    next[a | b] += dp[a] * choices[b];
            dp.swap(next);
        }
    }
    return dp.back();
}
uint64_t brute(const TestCNF &cnf) {
    uint64_t total = 0;
    require(cnf.n < 25, "oracle too large");
    for (unsigned a = 0; a < (1u << cnf.n); a++) {
        bool ok = true;
        for (auto &c : cnf.cls) {
            bool sat = false;
            for (int v : c)
                sat |= bool((a >> (std::abs(v) - 1)) & 1) == (v > 0);
            if (!sat) {
                ok = false;
                break;
            }
        }
        total += ok;
    }
    return total;
}
void permute(TestCNF &cnf) {
    std::vector<int> p(cnf.n);
    for (unsigned i = 0; i < cnf.n; i++)
        p[i] = sign() * int(i + 1);
    std::shuffle(p.begin(), p.end(), rng);
    std::shuffle(cnf.cls.begin(), cnf.cls.end(), rng);
    for (auto &c : cnf.cls) {
        std::shuffle(c.begin(), c.end(), rng);
        for (auto &v : c)
            v = (v > 0 ? 1 : -1) * p[std::abs(v) - 1];
    }
}
int main() {
    Budget budget(UINT64_MAX);

    unsigned nh = 0, ns = 0, nmix = 0, ng = 0, nhet = 0, ngperm = 0, decl = 0;
    for (unsigned trial = 0; trial < 800; ++trial) {
        System sys;
        sys.rows = 2 + R(6);
        sys.independent = 1 + R(5);
        unsigned types = 1 + R(3);
        for (unsigned j = 0; j < types; j++) {
            Histogram h;
            for (unsigned t = 0; t < 3 + R(5); ++t)
                h[R(1u << sys.rows)] += 1 + R(9);
            ++sys.types[h];
            if (R(2))
                ++sys.types[h];
        }
        auto expected = enumerate_choices(sys);
        require(mixed::solve(sys, budget) == expected, "mixed local support mismatch");
        require(mixed::solve(sys, budget, true) == enumerate_choices(sys, true), "fixed fragment mismatch");
        ++nh;
        if (sys.types.size() > 1)
            ++nmix;
    }
    for (unsigned trial = 0; trial < 900; ++trial) {
        unsigned r = 3 + R(5), k = 2 + R(6);
        Histogram h;
        h[0] = 1 + R(3);
        for (unsigned j = 0; j < r; j++)
            h[1u << j] = 1 + R(4);
        for (unsigned j = 0; j < 5; ++j) {
            unsigned s = R(1u << r);
            if (s & 1)
                s &= ~2u;
            h[s] += 1 + R(6);
        }
        PivotInput in{k, r, h};
        System sys;
        sys.rows = r;
        sys.types[h] = k;
        auto expected = enumerate_choices(sys);
        split::Counter alg(budget);
        require(alg.run(in) == expected && mixed::solve(sys, budget) == expected, "pivot or moment mismatch");
        require(domains::Cover(budget).run(h, k, r) == expected, "domain cover mismatch");
        ++ns;
    }
    for (unsigned trial = 0; trial < 700; trial++) {
        unsigned k = 2 + R(2), r = 1 + R(3);
        TestCNF cnf{};
        std::vector<Clause> bridges(r);
        for (unsigned block = 0; block < k; block++) {
            int a = ++cnf.n, b = ++cnf.n;
            cnf.cls.push_back({a, b});
            cnf.cls.push_back({-a, -b});
            if (R(2))
                cnf.cls.push_back({sign() * a, sign() * b});
            for (unsigned j = 0; j < r; j++) {
                if (j && block && R(4) == 0)
                    continue;
                int s = ++cnf.n;
                bridges[j].push_back(s);
                cnf.cls.push_back({-s, sign() * a, sign() * b});
                cnf.cls.push_back({-s, sign() * a});
            }
        }
        if (R(2))
            ++cnf.n;
        for (auto &c : bridges)
            cnf.cls.push_back(c);
        // Some generated local clauses also look like bridges. Signed incidence
        // reconstruction must either verify them completely or decline.
        uint64_t expected = brute(cnf);
        for (int pass = 0; pass < 2; pass++) {
            if (pass)
                permute(cnf);
            try {
                auto layout = extract({cnf.n, cnf.cls}, 2, budget);
                auto sys = decode(layout, budget);
                require(mixed::solve(sys, budget) == as_mpz(expected), "CNF brute mismatch");
                if (pass)
                    ++ngperm;
                else
                    ++ng;
                if (!pass && sys.types.size() > 1)
                    ++nhet;
            } catch (const Unsupported &) {
                ++decl;
            }
        }
    }

    require(ng > 400 && ngperm == ng && nhet > 0 && nmix > 0, "guard recognition dropped");
    // A wide private block need not have many different supports. Compare
    // guard intersections with a Boolean table on smaller instances first.
    for (unsigned trial = 0; trial < 250; ++trial) {
        Part part;
        part.local.resize(8);
        part.rows = {0, 1, 2, 3};
        for (int i = 1; i <= 8; i += 2) {
            part.guards.push_back({-1, {i, i + 1}});
            part.guards.push_back({int(R(4)), {sign() * i}});
        }
        part.guards.push_back({-1, {sign(), sign() * 3, sign() * 5, sign() * 7}});
        uint64_t remaining = 100000;
        auto reference = enumerate(part, budget, remaining);
        auto product = domains::compile(part, 4, budget);
        require(domains::Table(product, budget).histogram() == reference, "domain histogram mismatch");
    }
    std::string method;
    // Private equivalences joined only by a binary bridge. No width
    // distinction, no selector, and two independent unused variables.
    TestCNF bridge{6, {{1, -2}, {-1, 2}, {3, -4}, {-3, 4}, {1, 3}}};
    for (unsigned i = 0; i < 50; ++i) {
        permute(bridge);
        require(count(bridge.n, bridge.cls, default_work, method) == 12 && method == "clause separator",
                "binary cut");
    }
    require(!count(bridge.n, bridge.cls, 1, method) && method == "work limit", "budget exhaustion");
    require(!count(3, {{1, 4}}, default_work, method), "invalid literal");
    unsigned accepted = 0;
    for (unsigned trial = 0; trial < 1000; trial++) {
        TestCNF test{4 + R(7), {}};
        for (unsigned j = 0, rows = 3 + R(12); j < rows; j++) {
            auto &row = test.cls.emplace_back();
            for (unsigned k = 0, width = 1 + R(4); k < width; k++)
                row.push_back(sign() * int(1 + R(test.n)));
        }
        if (auto answer = count(test.n, test.cls, default_work, method)) {
            require(*answer == as_mpz(brute(test)), "random CNF mismatch");
            ++accepted;
        }
    }
    require(accepted > 0, "no general formulas covered");
    std::cout << nh << " joint systems, " << ns << " pivot systems, " << ngperm << " signed guards, " << decl
              << " declines, " << accepted << " arbitrary formulas counted\n";
}
#else
int main() { return 0; }
#endif
