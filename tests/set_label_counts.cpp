// Set-valued labelling counter (src/set_cover.hpp) against exhaustive counts on
// small scrambled CNFs: random variable names and signs, shuffled clauses and
// literals, OR-gate encodings of rows, and mutated (non-labelling) CNFs.
// Every returned count must equal the exhaustive count; declining is allowed
// only when the test does not require acceptance.
#include "src/set_cover.hpp"
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

using namespace GanakInt::setcover;
using Cnf = std::vector<std::vector<int>>;

struct Lit {
    int x;
    uint32_t var() const { return uint32_t(std::abs(x) - 1); }
    bool sign() const { return x < 0; }
};

// 64 assignments per word: variables 0..5 vary inside the word.
static uint64_t brute(int nv, const Cnf &cnf) {
    static const uint64_t low[6] = {0xAAAAAAAAAAAAAAAAULL, 0xCCCCCCCCCCCCCCCCULL, 0xF0F0F0F0F0F0F0F0ULL,
                                    0xFF00FF00FF00FF00ULL, 0xFFFF0000FFFF0000ULL, 0xFFFFFFFF00000000ULL};
    if (nv < 6) {
        uint64_t total = 0;
        for (uint64_t a = 0; a < (uint64_t(1) << nv); ++a) {
            bool ok = true;
            for (const auto &c : cnf) {
                bool sat = false;
                for (int x : c)
                    sat |= bool(a >> (std::abs(x) - 1) & 1) == (x > 0);
                ok &= sat;
            }
            total += ok;
        }
        return total;
    }
    uint64_t total = 0;
    for (uint64_t w = 0; w < (uint64_t(1) << (nv - 6)); ++w) {
        uint64_t all = ~uint64_t(0);
        for (const auto &c : cnf) {
            uint64_t sat = 0;
            for (int x : c) {
                int v = std::abs(x) - 1;
                uint64_t val = v < 6 ? low[v] : ((w >> (v - 6)) & 1 ? ~uint64_t(0) : 0);
                sat |= x > 0 ? val : ~val;
            }
            all &= sat;
        }
        total += std::popcount(all);
    }
    return total;
}

static std::optional<mpz_class> run(int nv, const Cnf &cnf, Report &r) {
    std::vector<std::vector<Lit>> clauses;
    for (const auto &c : cnf) {
        auto &row = clauses.emplace_back();
        for (int x : c)
            row.push_back({x});
    }
    return try_count(uint32_t(nv), clauses, r);
}

// Rename and re-sign variables, shuffle clauses and literals.
static Cnf scramble(int nv, Cnf cnf, std::mt19937_64 &rng) {
    std::vector<int> perm(nv);
    std::iota(perm.begin(), perm.end(), 1);
    std::shuffle(perm.begin(), perm.end(), rng);
    for (int &p : perm)
        if (rng() & 1)
            p = -p;
    for (auto &c : cnf) {
        for (int &x : c)
            x = (x < 0 ? -1 : 1) * perm[std::abs(x) - 1];
        std::shuffle(c.begin(), c.end(), rng);
    }
    std::shuffle(cnf.begin(), cnf.end(), rng);
    return cnf;
}

struct Stats {
    int accepted = 0, declined = 0, mutated_accepted = 0, gates = 0;
    int anchor = 0, residual = 0, transfer = 0;
};

// Each engine on its own, on the decoded problem: any result must be exact.
static void engines(int nv, const Cnf &cnf, uint64_t expected, unsigned t, Stats &st) {
    auto d = recognize(uint32_t(nv), cnf);
    if (!d)
        return;
    const mpz_class want(static_cast<unsigned long>(expected));
    auto fail = [&](const char *engine, const mpz_class &z) {
        throw std::runtime_error("trial " + std::to_string(t) + ": " + engine + " gave " + z.get_str() +
                                 " != " + want.get_str());
    };
    try {
        Budget b;
        auto z = solve(d->p, b);
        if (z != want)
            fail("anchor", z);
        st.anchor++;
    } catch (const Decline &) {
    }
#ifdef GANAK_SET_COVER_RESIDUAL
    try {
        Budget b;
        auto z = residual::solve(d->p, b);
        if (z != want)
            fail("residual", z);
        st.residual++;
    } catch (const Decline &) {
    }
#endif
    if (auto z = transfer(d->p)) {
        if (*z != want)
            fail("transfer", *z);
        st.transfer++;
    }
}

static void trial(unsigned t, std::mt19937_64 &rng, Stats &st) {
    auto pick = [&](int lo, int hi) { return int(lo + rng() % unsigned(hi - lo + 1)); };
    const int q = pick(2, 4);
    const int n = pick(q, std::max(q + 1, 18 / q));
    std::vector<std::vector<bool>> g(n, std::vector<bool>(n));
    for (int x = 0; x < n; ++x)
        for (int y = x + 1; y < n; ++y)
            if ((y < q) || rng() % 3 == 0) // rows 0..q-1 form an anchor clique
                g[x][y] = g[y][x] = true;
    const bool nested = t % 2;
    const bool label_major = t % 3 == 0;
    auto cell = [&](int u, int j) { return label_major ? j * n + u + 1 : u * q + j + 1; };
    Cnf cnf;
    for (int u = 0; u < n; ++u) {
        auto &c = cnf.emplace_back();
        int len = pick(1, q);
        for (int j = 0; j < q; ++j)
            if (nested ? j < len : (j == 0 || rng() % 2))
                c.push_back(cell(u, j));
    }
    for (int x = 0; x < n; ++x)
        for (int y = x + 1; y < n; ++y)
            if (g[x][y])
                for (int j = 0; j < q; ++j)
                    cnf.push_back({-cell(x, j), -cell(y, j)});
    int nv = n * q;
    // Encode one row OR through a gate z <-> OR(part), clause (z | rest).
    const bool gate = t % 5 == 1 && cnf[0].size() >= 2 && nv < 20;
    if (gate) {
        int z = ++nv;
        std::vector<int> part(cnf[0].begin(), cnf[0].begin() + 2), rest(cnf[0].begin() + 2, cnf[0].end());
        auto def = std::vector<int>{-z};
        for (int a : part) {
            def.push_back(a);
            cnf.push_back({z, -a});
        }
        cnf.push_back(def);
        rest.push_back(z);
        cnf[0] = rest;
        st.gates++;
    }
    const int mutation = t % 7 == 3 ? 1 : t % 7 == 5 ? 2 : 0;
    if (mutation == 1 && cnf.size() > 1)
        cnf.erase(cnf.begin() + rng() % cnf.size());
    if (mutation == 2) {
        int a = pick(1, nv), b = pick(1, nv);
        cnf.push_back({rng() % 2 ? a : -a, rng() % 2 ? b : -b});
    }
    cnf = scramble(nv, cnf, rng);
    const uint64_t expected = brute(nv, cnf);
    Report r;
    auto got = run(nv, cnf, r);
    if (got && *got != mpz_class(static_cast<unsigned long>(expected)))
        throw std::runtime_error("trial " + std::to_string(t) + ": count " + got->get_str() + " != " +
                                 std::to_string(expected) + " method " + r.method + " layout " + r.layout);
    if (!got && !mutation)
        throw std::runtime_error("trial " + std::to_string(t) + ": declined an anchored labelling");
    if (!gate)
        engines(nv, cnf, expected, t, st);
    if (got)
        st.accepted++, st.mutated_accepted += mutation != 0;
    else
        st.declined++;
}

int main() {
    // Two places in conflict, 2 labels, eligibility {0} and {0,1}, plus an
    // isolated place with eligibility {1}; scrambled by hand.
    //   x(0,0)=3 x(0,1)=-5 x(1,0)=1 x(1,1)=6 x(2,0)=-2 x(2,1)=4
    // Models: block {0,1}: row0 must take label 0, so row1 cannot; row1 takes
    // label 1; row0's label 1 then must be false: 1 model. Isolated row:
    // 2^2 - 2^1 = 2. Total 2.
    {
        Cnf cnf = {{-1, -3}, {4}, {5, -6}, {3}, {6, 1}};
        Report r;
        auto got = run(6, cnf, r);
        if (brute(6, cnf) != 2 || !got || *got != 2)
            throw std::runtime_error("fixed example: expected 2");
    }
    std::mt19937_64 rng(149);
    Stats st;
    for (unsigned t = 0; t < 1500; ++t)
        trial(t, rng, st);
    std::cout << "set_label_counts: accepted " << st.accepted << " declined " << st.declined
              << " mutated-but-exact " << st.mutated_accepted << " gate-encoded " << st.gates
              << "; engines exact: anchor " << st.anchor << " residual " << st.residual << " transfer "
              << st.transfer << std::endl;
    if (!st.anchor || !st.transfer
#ifdef GANAK_SET_COVER_RESIDUAL
        || !st.residual
#endif
    )
        throw std::runtime_error("an engine was never exercised");
    return 0;
}
