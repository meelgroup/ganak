// SPDX-License-Identifier: MIT
// Checks src/circuit/ against brute force: simplification, the parity
// counter and the circuit counter, on random circuits in several CNF
// encodings, random parity systems and random CNFs, each under a random
// signed renaming and clause and literal shuffles. Small BDD limits force
// the cut method. Every count must be exact, and enough inputs must be
// counted by each method.
#include "src/circuit/count.hpp"
#include "src/circuit/methods.hpp"
#include "src/circuit/simplify.hpp"

#include <algorithm>
#include <cstdio>
#include <functional>
#include <random>

namespace gc = GanakInt::circuit;
using gc::Clause;
using gc::Clauses;
// Effectively no budget: the tests check counts, not limits.
constexpr uint64_t unlimited = uint64_t(1) << 50;

namespace {

std::mt19937_64 rng(12345);
int rnd(int n) { return int(rng() % uint64_t(n)); }
int failures = 0;

bool literal_value(const std::vector<bool> &values, int l) { return l > 0 ? values[l] : !values[-l]; }

mpz_class brute(unsigned n, const Clauses &clauses) {
    mpz_class total = 0;
    for (uint64_t a = 0; a < (uint64_t(1) << n); ++a)
        total += std::all_of(clauses.begin(), clauses.end(), [&](const Clause &c) {
            return std::any_of(c.begin(), c.end(), [&](int l) {
                return bool(a >> (std::abs(l) - 1) & 1) == (l > 0);
            });
        });
    return total;
}

void fail(const char *what, unsigned n, const Clauses &clauses, const mpz_class &expected,
          const std::optional<mpz_class> &got) {
    ++failures;
    std::printf("FAIL %s: expected %s, got %s\np cnf %u %zu\n", what, expected.get_str().c_str(),
                got ? got->get_str().c_str() : "decline", n, clauses.size());
    for (const auto &c : clauses) {
        for (int l : c)
            std::printf("%d ", l);
        std::printf("0\n");
    }
}

// A random signed renaming, clause and literal order, and a few duplicates.
Clauses scramble(unsigned n, Clauses clauses) {
    std::vector<int> perm(n + 1);
    for (unsigned v = 0; v <= n; ++v)
        perm[v] = int(v);
    std::shuffle(perm.begin() + 1, perm.end(), rng);
    for (unsigned v = 1; v <= n; ++v)
        if (rnd(2))
            perm[v] = -perm[v];
    for (auto &c : clauses) {
        for (int &l : c)
            l = l > 0 ? perm[l] : -perm[-l];
        std::shuffle(c.begin(), c.end(), rng);
    }
    for (int i = rnd(3); i > 0 && !clauses.empty(); --i)
        clauses.push_back(clauses[rnd(int(clauses.size()))]);
    std::shuffle(clauses.begin(), clauses.end(), rng);
    return clauses;
}

// A circuit under construction: variables 1..n, with an evaluator for each.
struct Generator {
    unsigned n = 0;
    Clauses clauses, constraints;
    std::vector<std::function<bool(const std::vector<bool> &)>> f{nullptr};
    std::vector<int> inputs;

    int input() {
        f.push_back([v = int(++n)](const std::vector<bool> &values) { return bool(values[v]); });
        inputs.push_back(int(n));
        return int(n);
    }
    int any() { return (1 + rnd(int(n))) * (rnd(2) ? 1 : -1); }

    // o <-> table(inputs), with one clause per row or with rows merged
    // into shorter clauses where the table allows.
    int gate(std::vector<int> in, uint64_t table) {
        const int o = int(++n), k = int(in.size());
        f.push_back([in, table](const std::vector<bool> &values) {
            uint64_t row = 0;
            for (int j = 0; j < int(in.size()); ++j)
                row |= uint64_t(literal_value(values, in[j])) << j;
            return bool(table >> row & 1);
        });
        std::vector<std::pair<uint64_t, uint64_t>> cubes; // (care mask, values)
        for (uint64_t r = 0; r < (uint64_t(1) << k); ++r)
            cubes.push_back({(uint64_t(1) << k) - 1, r});
        for (bool merged = rnd(2); merged;) {
            merged = false;
            for (size_t a = 0; a < cubes.size() && !merged; ++a)
                for (size_t b = a + 1; b < cubes.size() && !merged; ++b) {
                    const auto [ma, va] = cubes[a];
                    const auto [mb, vb] = cubes[b];
                    const uint64_t d = va ^ vb;
                    if (ma != mb || std::popcount(d) != 1)
                        continue;
                    bool same = true;
                    for (uint64_t r = 0; r < (uint64_t(1) << k); ++r)
                        if (((r & ma) == va || (r & mb) == vb) && bool(table >> r & 1) != bool(table >> va & 1))
                            same = false;
                    if (!same)
                        continue;
                    cubes[a] = {ma & ~d, va & ~d};
                    cubes.erase(cubes.begin() + long(b));
                    merged = true;
                }
        }
        for (auto [mask, values] : cubes) {
            Clause c;
            for (int j = 0; j < k; ++j)
                if (mask >> j & 1)
                    c.push_back(values >> j & 1 ? -in[j] : in[j]);
            c.push_back(table >> values & 1 ? o : -o);
            clauses.push_back(c);
        }
        return o;
    }
    int random_gate() {
        switch (rnd(5)) {
        case 0:
            return gate({any(), any()}, 0x8); // and
        case 1:
            return gate({any(), any(), any()}, 0xFE); // or
        case 2:
            return gate({any(), any()}, 0x6); // xor
        case 3:
            return gate({any(), any(), any()}, 0xE8); // majority
        default:
            return gate({any(), any(), any()}, 0xCA); // multiplexer
        }
    }
    // Ripple sum of two words, least significant bit first.
    std::vector<int> add(const std::vector<int> &a, const std::vector<int> &b) {
        std::vector<int> sum;
        int carry = 0;
        for (size_t i = 0; i < a.size(); ++i) {
            const int t = gate({a[i], b[i]}, 0x6);
            sum.push_back(carry ? gate({t, carry}, 0x6) : t);
            carry = carry ? gate({a[i], b[i], carry}, 0xE8) : gate({a[i], b[i]}, 0x8);
        }
        sum.push_back(carry);
        return sum;
    }
    // a < b, least significant bit first.
    int less(const std::vector<int> &a, const std::vector<int> &b) {
        int lt = 0;
        for (size_t i = 0; i < a.size(); ++i) {
            const int bit_lt = gate({a[i], b[i]}, 0x4), eq = gate({a[i], b[i]}, 0x9);
            lt = lt ? gate({bit_lt, eq, lt}, 0xEA) : bit_lt;
        }
        return lt;
    }
    mpz_class models() const {
        mpz_class total = 0;
        std::vector<bool> values(n + 1);
        for (uint64_t a = 0; a < (uint64_t(1) << inputs.size()); ++a) {
            for (size_t i = 0; i < inputs.size(); ++i)
                values[inputs[i]] = a >> i & 1;
            for (unsigned v = 1; v <= n; ++v)
                if (std::find(inputs.begin(), inputs.end(), int(v)) == inputs.end())
                    values[v] = f[v](values);
            total += std::all_of(constraints.begin(), constraints.end(), [&](const Clause &c) {
                return std::any_of(c.begin(), c.end(), [&](int l) { return literal_value(values, l); });
            });
        }
        return total;
    }
    Clauses cnf() const {
        Clauses all = clauses;
        all.insert(all.end(), constraints.begin(), constraints.end());
        return all;
    }
};

std::optional<mpz_class> count(unsigned n, const Clauses &clauses) {
    std::string detail;
    return gc::count_cnf(n, clauses, unlimited, detail);
}

// The circuit counter alone on each component, with the given limits.
std::optional<mpz_class> circuit_only(unsigned n, const Clauses &clauses, const gc::CircuitLimits &limits,
                                      unsigned &cuts) {
    gc::Budget budget(unlimited);
    auto simplified = gc::simplify({n, clauses}, budget);
    if (simplified.unsatisfiable)
        return mpz_class(0);
    unsigned unused = 0;
    mpz_class total = mpz_class(1) << simplified.free;
    for (const auto &part : gc::components(simplified.formula, unused)) {
        std::string detail;
        auto r = gc::count_circuit(part, budget, detail, limits);
        if (!r)
            return {};
        cuts += detail.find("by cut 0") == std::string::npos;
        total *= *r;
    }
    return total << unused;
}

unsigned simplification() {
    unsigned checked = 0;
    for (int t = 0; t < 400; ++t) {
        unsigned n = 2 + rnd(12);
        Clauses clauses;
        for (int i = rnd(3 * int(n)); i > 0; --i) {
            Clause c;
            for (int j = 1 + rnd(3); j > 0; --j)
                c.push_back((1 + rnd(int(n))) * (rnd(2) ? 1 : -1));
            clauses.push_back(c);
        }
        // Half get a chain of definitions of new variables, one clause per
        // truth-table row, whose outputs nothing else uses.
        for (int d = rnd(2) * rnd(5); d > 0 && n < 18; --d) {
            std::vector<int> in;
            for (int k = 1 + rnd(3); k > 0; --k)
                in.push_back(1 + rnd(int(n)));
            std::sort(in.begin(), in.end());
            in.erase(std::unique(in.begin(), in.end()), in.end());
            const int out = int(++n);
            for (uint32_t row = 0; row < (1u << in.size()); ++row) {
                Clause c;
                for (size_t j = 0; j < in.size(); ++j)
                    c.push_back(row >> j & 1 ? -in[j] : in[j]);
                c.push_back(rnd(2) ? out : -out);
                clauses.push_back(c);
            }
        }
        gc::Budget budget(unlimited);
        const auto s = gc::simplify({n, clauses}, budget);
        const mpz_class expected = brute(n, clauses);
        const mpz_class got = s.unsatisfiable ? mpz_class(0) : brute(s.formula.n, s.formula.clauses) << s.free;
        if (got != expected)
            fail("simplify", n, clauses, expected, got);
        unsigned unused = 0;
        mpz_class product = 1;
        if (!s.unsatisfiable) {
            for (const auto &part : gc::components(s.formula, unused))
                product *= brute(part.n, part.clauses);
            if ((product << (unused + s.free)) != expected)
                fail("components", n, clauses, expected, product << (unused + s.free));
        }
        ++checked;
    }
    return checked;
}

// Random equations as complete parity families, with a few other clauses.
unsigned parity_systems() {
    unsigned counted = 0;
    for (int t = 0; t < 500; ++t) {
        const unsigned n = 4 + rnd(13);
        Clauses clauses;
        for (int e = 1 + rnd(int(n)); e > 0; --e) {
            std::vector<int> scope;
            for (int k = 2 + rnd(4); k > 0; --k)
                scope.push_back(1 + rnd(int(n)));
            std::sort(scope.begin(), scope.end());
            scope.erase(std::unique(scope.begin(), scope.end()), scope.end());
            const unsigned parity = rnd(2), k = unsigned(scope.size());
            for (uint32_t point = 0; point < (1u << k); ++point)
                if (unsigned(std::popcount(point) & 1) == parity) {
                    Clause c;
                    for (unsigned i = 0; i < k; ++i)
                        c.push_back(point >> i & 1 ? -scope[i] : scope[i]);
                    clauses.push_back(c);
                }
        }
        for (int i = rnd(20); i > 0; --i) {
            Clause c;
            for (int j = 1 + rnd(4); j > 0; --j)
                c.push_back((1 + rnd(int(n))) * (rnd(2) ? 1 : -1));
            clauses.push_back(c);
        }
        clauses = scramble(n, clauses);
        const auto r = count(n, clauses);
        const mpz_class expected = brute(n, clauses);
        if (r && *r != expected)
            fail("parity system", n, clauses, expected, r);
        counted += r.has_value();
    }
    return counted;
}

unsigned random_circuits() {
    unsigned counted = 0;
    for (int t = 0; t < 400; ++t) {
        Generator g;
        const int k = 3 + rnd(8);
        for (int i = 0; i < k; ++i)
            g.input();
        for (int i = 3 * k + rnd(30); i > 0; --i)
            g.random_gate();
        for (int i = rnd(5); i > 0; --i) {
            Clause c;
            for (int j = 1 + rnd(3); j > 0; --j)
                c.push_back(g.any());
            g.constraints.push_back(c);
        }
        if (rnd(3) == 0) { // one signal computed twice, the copies asserted equal
            const int p = g.any(), q = g.any();
            const int a = g.gate({p, q}, 0x8), b = g.gate({q, p}, 0x8);
            g.constraints.push_back({-a, b});
            g.constraints.push_back({a, -b});
        }
        const mpz_class expected = g.models();
        for (int rep = 0; rep < 3; ++rep) {
            const Clauses clauses = scramble(g.n, g.cnf());
            unsigned cuts = 0;
            const auto r = circuit_only(g.n, clauses, {}, cuts);
            if (!r || *r != expected)
                fail("circuit", g.n, clauses, expected, r);
            counted += r.has_value();
            if (const auto whole = count(g.n, clauses); whole && *whole != expected)
                fail("circuit through count_cnf", g.n, clauses, expected, whole);
        }
    }
    return counted;
}

// x + y < z with narrow constraints on each word. With tiny BDDs only a
// cut counts it. With few enumerated models, X is counted in bulk.
unsigned word_comparisons() {
    gc::CircuitLimits tiny;
    tiny.bdd_nodes = 2000;
    gc::CircuitLimits bulk = tiny;
    bulk.enumerated = 128;
    unsigned cuts = 0;
    for (int t = 0; t < 150; ++t) {
        Generator g;
        const int w = 3 + rnd(3);
        std::vector<int> x, y, z;
        for (int i = 0; i < w; ++i)
            x.push_back(g.input());
        for (int i = 0; i < w; ++i)
            y.push_back(g.input());
        for (int i = 0; i <= w; ++i)
            z.push_back(g.input());
        const int lt = g.less(g.add(x, y), z);
        g.constraints.push_back({g.gate({x[0], x[w - 1]}, 0xE)});
        if (rnd(2)) {
            g.constraints.push_back({lt});
            g.constraints.push_back({x[0], -y[0], z[1]});
            g.constraints.push_back({g.gate({z[0], z[w]}, 0x6)});
        } else {
            // The other literal depends on y and z only, so X models that
            // satisfy it need no enumeration.
            g.constraints.push_back({lt, g.gate({y[1], y[2], z[1], z[2]}, 0xFFFE)});
        }
        const mpz_class expected = g.models();
        for (const auto *limits : {&tiny, &bulk}) {
            const Clauses clauses = scramble(g.n, g.cnf());
            const auto r = circuit_only(g.n, clauses, *limits, cuts);
            if (r && *r != expected)
                fail("word comparison", g.n, clauses, expected, r);
            if (const auto whole = count(g.n, clauses); !whole || *whole != expected)
                fail("word comparison through count_cnf", g.n, clauses, expected, whole);
        }
    }
    return cuts;
}

void random_cnfs() {
    for (int t = 0; t < 400; ++t) {
        const unsigned n = 4 + rnd(12);
        Clauses clauses;
        for (int i = rnd(4 * int(n)); i > 0; --i) {
            Clause c;
            for (int j = 1 + rnd(4); j > 0; --j)
                c.push_back((1 + rnd(int(n))) * (rnd(2) ? 1 : -1));
            clauses.push_back(c);
        }
        const auto r = count(n, clauses);
        if (r && *r != brute(n, clauses))
            fail("random CNF", n, clauses, brute(n, clauses), r);
    }
}

// Deeper than the stack: a chain of 100000 alternating AND and OR gates.
void deep_chain() {
    Generator g;
    for (int i = 0; i < 8; ++i)
        g.input();
    int s = 1;
    for (int i = 1; i <= 100000; ++i)
        s = g.gate({s, 1 + i % 8}, i % 2 ? 0xE : 0x8);
    g.constraints.push_back({s, -3});
    const Clauses clauses = scramble(g.n, g.cnf());
    const auto r = count(g.n, clauses);
    if (!r || *r != g.models())
        fail("deep chain", g.n, {}, g.models(), r);
}

} // namespace

int main() {
    const unsigned simplified = simplification();
    const unsigned parity = parity_systems();
    const unsigned circuits = random_circuits();
    const unsigned cuts = word_comparisons();
    random_cnfs();
    deep_chain();
    std::printf("circuit counts: %d failures; %u simplifications checked, %u parity systems, "
                "%u circuits counted, %u components by cut\n",
                failures, simplified, parity, circuits, cuts);
    if (parity < 100 || circuits < 1000 || cuts < 100) {
        std::printf("FAIL: too little coverage\n");
        return 1;
    }
    return failures ? 1 : 0;
}
