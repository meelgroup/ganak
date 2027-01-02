// SPDX-License-Identifier: MIT
// Checks src/direct_count/circuit/ against brute force: simplification, the parity
// counter and the circuit counter (also with weights), on random circuits in several CNF
// encodings, random parity systems and random CNFs, each under a random
// signed renaming and clause and literal shuffles. Small BDD limits force
// the cut method. Every count must be exact, and enough inputs must be
// counted by each method.
#include <iostream>
#include "src/direct_count/circuit/count.hpp"
#include "src/direct_count/circuit/and_tables.hpp"
#include "src/direct_count/circuit/forward.hpp"
#include "src/direct_count/circuit/quadratic.hpp"
#include "src/direct_count/circuit/methods.hpp"
#include "src/direct_count/circuit/simplify.hpp"

#include <algorithm>
#include <cstdio>
#include <functional>
#include <random>

namespace gc = GanakInt::circuit;
using gc::Clause;
using gc::Clauses;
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
// `renamed`, if given, receives the literal that each variable became.
Clauses scramble(unsigned n, Clauses clauses, std::vector<int> *renamed = nullptr) {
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
    if (renamed)
        *renamed = perm;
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
    // The sum over the models of the product of weight[v][value of v].
    mpz_class mass(const std::vector<std::array<mpz_class, 2>> &weight) const {
        mpz_class total = 0;
        std::vector<bool> values(n + 1);
        std::vector<uint8_t> is_input(n + 1, 0);
        for (int v : inputs)
            is_input[v] = 1;
        for (uint64_t a = 0; a < (uint64_t(1) << inputs.size()); ++a) {
            for (size_t i = 0; i < inputs.size(); ++i)
                values[inputs[i]] = a >> i & 1;
            for (unsigned v = 1; v <= n; ++v)
                if (!is_input[v])
                    values[v] = f[v](values);
            if (!std::all_of(constraints.begin(), constraints.end(), [&](const Clause &c) {
                    return std::any_of(c.begin(), c.end(), [&](int l) { return literal_value(values, l); });
                }))
                continue;
            mpz_class product = 1;
            for (unsigned v = 1; v <= n; ++v)
                product *= weight[v][values[v]];
            total += product;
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
    for (const auto &part : gc::components(simplified.formula, unused, budget)) {
        std::string detail;
        auto r = gc::count_circuit(part, budget, detail, limits);
        if (!r)
            return {};
        cuts += detail.find("by cut ") != std::string::npos && detail.find("by cut 0") == std::string::npos;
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
        if (auto compact = gc::compress_and_tables(clauses, budget)) {
            auto got_table = brute(n, *compact);
            if (got_table != expected)
                fail("compress truth tables", n, clauses, expected, got_table);
        }
        unsigned unused = 0;
        mpz_class product = 1;
        if (!s.unsatisfiable) {
            for (const auto &part : gc::components(s.formula, unused, budget))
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

// Repeated intersections need multiplicities. Test signed conjunctions
// sharing affine inputs, including incompatible and overlapping tests.
unsigned affine_intersections() {
    unsigned solved = 0;
    for (int trial = 0; trial < 100; ++trial) {
        Generator g;
        for (int i = 0; i < 8; ++i)
            g.input();
        auto sign = [](int v) { return rnd(2) ? v : -v; };
        auto product = [&](int a, int b) {
            const size_t start = g.clauses.size();
            int v = g.gate({a, b}, 0x8);
            g.clauses.resize(start);
            g.clauses.insert(g.clauses.end(), {{-v, a}, {-v, b}, {v, -a, -b}});
            return v;
        };
        Clause terms;
        for (int j = 0; j < 4; ++j) {
            int a = g.gate({1 + j, 5 + j}, 0x6);
            int b = g.gate({1 + j, 1 + (j + 1) % 4}, 0x6);
            terms.push_back(product(sign(a), sign(b)));
        }
        int a = product(sign(terms[0]), sign(terms[1]));
        int b = product(sign(terms[2]), sign(terms[3]));
        g.constraints.push_back({sign(a), sign(b)});
        g.constraints.push_back({sign(terms[rnd(4)]), sign(1 + rnd(8))});
        auto cs = scramble(g.n, g.cnf());
        gc::Budget budget(unlimited);
        auto s = gc::simplify({g.n, cs}, budget);
        if (s.unsatisfiable)
            continue;
        auto c = gc::recover_gates(s.formula, budget);
        gc::reorient_parities(c, budget);
        std::string detail;
        if (auto got = gc::count_quadratic(c, budget, detail)) {
            solved += detail.find("affine intersections") != std::string::npos;
            *got <<= s.free;
            auto expected = g.models();
            if (*got != expected)
                fail("affine intersections", g.n, cs, expected, got);
        }
    }
    return solved;
}

// Each row equates the parity of products of a private word and a
// common word to a prescribed bit. Add unrelated side clauses and one
// blocking clause. Compare the rank path directly with leaf enumeration.
unsigned bilinear_systems() {
    unsigned solved = 0;
    for (int trial = 0; trial < 120; ++trial) {
        Generator g;
        auto sign = [](int v) { return rnd(2) ? v : -v; };
        for (int j = 0; j < 3; ++j)
            g.input();
        Clause blocked;
        for (int i = 0; i < 2; ++i) {
            Clause products;
            for (int j = 1; j <= 3; ++j) {
                const int x = sign(g.input()), y = sign(j);
                const size_t start = g.clauses.size();
                const int out = g.gate({x, y}, 0x8);
                g.clauses.resize(start);
                g.clauses.insert(g.clauses.end(), {{-out, x}, {-out, y}, {out, -x, -y}});
                products.push_back(out);
                blocked.push_back(sign(x));
            }
            if (rnd(2))
                products.push_back(1 + rnd(3));
            const int rhs = rnd(2);
            for (unsigned row = 0; row < (1u << products.size()); ++row) {
                if ((std::popcount(row) & 1) == rhs)
                    continue;
                Clause clause = products;
                for (unsigned j = 0; j < clause.size(); ++j)
                    if ((row >> j) & 1)
                        clause[j] = -clause[j];
                g.constraints.push_back(std::move(clause));
            }
        }
        g.constraints.push_back({sign(1), sign(2)});
        g.constraints.push_back(std::move(blocked));
        const auto clauses = scramble(g.n, g.cnf());
        gc::Budget budget(unlimited);
        auto s = gc::simplify({g.n, clauses}, budget);
        if (s.unsatisfiable)
            continue;
        auto c = gc::recover_gates(s.formula, budget);
        gc::reorient_parities(c, budget);
        std::string detail;
        if (auto got = gc::count_quadratic(c, budget, detail)) {
            ++solved;
            *got <<= s.free;
            auto expected = g.models();
            if (*got != expected)
                fail("bilinear", g.n, clauses, expected, got);
        }
    }
    return solved;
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

// Several potential definitions share clauses of the exactly-one relation.
// Any proof left unused must still be checked in the residual formula.
void forward_circuits() {
    // Overlapping pairs of words are each restricted to the same five
    // values. Each word appears twice, but only one choice per word counts.
    // The full-width clause rejects exactly the all-zero assignment.
    for (const auto &widths : {std::vector<int>{5,5,5,5,5,5,5}, std::vector<int>{6,6,6,6,6,5},
                               std::vector<int>{7,7,7,7,7,7}}) {
        Clauses rows;
        int inputs = 0;
        for (int w : widths) inputs += w;
        int vars = inputs, start = 1;
        auto conjunction = [&](int x, int y) {
            int v = ++vars;
            rows.insert(rows.end(), {{-x,-y,v}, {x,-v}, {y,-v}});
            return v;
        };
        std::vector<Clause> words;
        mpz_class wanted = 1;
        for (int w : widths) {
            auto &values = words.emplace_back();
            for (int a : {0, 3, 5, 14, 29}) {
                int eq = 0;
                for (int j = 0; j < w; ++j) {
                    int bit = (a >> j & 1) ? start+j : -start-j;
                    eq = eq ? conjunction(eq,bit) : bit;
                }
                values.push_back(eq);
            }
            start += w;
            wanted *= 5;
        }
        for (unsigned i = 0; i < words.size(); ++i) {
            int ok = 0;
            for (int a : words[i]) for (int b : words[(i+1)%words.size()]) {
                int term = conjunction(a,b);
                ok = ok ? -conjunction(-ok,-term) : term;
            }
            rows.push_back({ok});
        }
        for (int late = 0; late <= 1; ++late) {
            if (late) {
                rows.emplace_back();
                for (int x = 1; x <= inputs; ++x) rows.back().push_back(x);
            }
            gc::Budget budget(100000000);
            std::string info;
            auto got = gc::count_forward_join(unsigned(vars+2),rows,budget,info);
            mpz_class expected = (wanted-late)*4;
            if (!got || *got != expected || info.find(inputs > 35 ? "sensitivity BDD" : "support join") == std::string::npos)
                fail("support join",vars+2,rows,expected,got);
        }
    }

    auto check = [](unsigned n, const Clauses &clauses, const mpz_class &expected) {
        for (int i = 0; i < 8; ++i) {
            const auto cnf = scramble(n, clauses);
            gc::Budget budget(unlimited);
            std::string detail;
            auto got = gc::count_forward({n, cnf}, budget, detail);
            if (!got || *got != expected)
                fail("forward", n, cnf, expected, got);
        }
    };
    const Clauses mixed{{1, 2, 3}, {-1, -2}, {-1, -3}, {-2, -3}, {1, 3, -4},
                        {1, -3, 4}, {-1, 3, 4}, {-1, -3, -4}, {4, 5}};
    check(5, mixed, brute(5, mixed));

    // The pinned conjunction excludes just the all-true assignment. Most
    // prefixes make its output constant, freeing every remaining input.
    Clauses chain;
    int n = 27, root = 1;
    for (int j = 0; j < 27; ++j) {
        const int x = 1 + (j + 1) % 27, out = ++n;
        chain.insert(chain.end(), {{-out, root}, {-out, x}, {out, -root, -x}});
        root = out;
    }
    chain.push_back({-root});
    check(n, chain, (mpz_class(1) << 27) - 1);
}

// Pin one input and three outputs. Both crossing clauses share a guard
// over X. Only two of 64 X assignments falsify it and need enumeration.
Generator guarded_circuit() {
    Generator g;
    for (int i = 0; i < 13; ++i)
        g.input();
    auto disjunction = [&](Clause args) {
        const auto start = g.clauses.size();
        const int out = g.gate(args, ~uint64_t(1));
        g.clauses.resize(start);
        for (int x : args)
            g.clauses.push_back({out, -x});
        args.push_back(-out);
        g.clauses.push_back(std::move(args));
        return out;
    };
    int guard = disjunction({1, 2, -13});
    for (int x = 3; x <= 5; ++x)
        guard = disjunction({guard, x});
    const int u = disjunction({1, 6});
    const int v = disjunction({disjunction({7, 8}), 9});
    const int w = disjunction({10, 11, 12});
    const int a = disjunction({guard, u, v});
    const int b = disjunction({guard, 6, w});
    const int y = disjunction({7, 8, 9, 10, 11, 12});
    g.constraints = {{13}, {a}, {b}, {y}};
    return g;
}

void conditioned_cuts() {
    Generator g = guarded_circuit();
    const auto expected = g.models();
    gc::CircuitLimits limits;
    limits.bdd_nodes = 192; // initial BDD limit of 12 forces a cut
    limits.enumerated = 2;
    for (int i = 0; i < 16; ++i) {
        const auto cnf = scramble(g.n, g.cnf());
        gc::Budget budget(unlimited);
        std::string detail;
        auto got = gc::count_conditioned({g.n, cnf}, budget, detail, limits);
        if (!got || *got != expected || detail.find("balanced cuts 1") == std::string::npos)
            fail("conditioned cut", g.n, cnf, expected, got);
    }

    // Pin 6 and 7, leaving independent disjunctions (2 | 4) and (3 | 5).
    // Only the two unused outputs 8 and 9 read 1. Its fanout should not
    // cause the XOR of 1, 2 and 3 to connect the two components.
    const Clauses unused{{1, 2, -3}, {1, -2, 3}, {-1, 2, 3}, {-1, -2, -3},
                         {-6, 2, 4}, {6, -2}, {6, -4}, {6},
                         {-7, 3, 5}, {7, -3}, {7, -5}, {7},
                         {-8, 1, 4}, {8, -1}, {8, -4},
                         {-9, 1, 5}, {9, -1}, {9, -5}};
    gc::Budget budget(unlimited);
    std::string detail;
    auto got = gc::count_conditioned({9, unused}, budget, detail);
    if (!got || *got != 9 || detail.find("BDD 2") == std::string::npos)
        fail("unused parity output", 9, unused, 9, got);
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

// Integer weights {of -v, of v} on about `share` percent of the variables:
// small, some zero, some negative, some with both literals alike.
using IntegerWeights = std::vector<std::array<mpz_class, 2>>;
IntegerWeights random_weights(unsigned n, int share, unsigned first = 1) {
    IntegerWeights w(n + 1, {mpz_class(1), mpz_class(1)});
    for (unsigned v = first; v <= n; ++v) {
        if (rnd(100) >= share)
            continue;
        switch (rnd(8)) {
        case 0:
            w[v] = {mpz_class(0), mpz_class(1 + rnd(4))};
            break;
        case 1:
            w[v] = {mpz_class(2 + rnd(3)), mpz_class(0)};
            break;
        case 2:
            w[v] = {mpz_class(-1 - rnd(2)), mpz_class(1 + rnd(5))};
            break;
        case 3:
            w[v] = {mpz_class(3), mpz_class(3)};
            break;
        default:
            w[v] = {mpz_class(1 + rnd(9)), mpz_class(1 + rnd(9))};
        }
    }
    return w;
}

// The weights after the renaming of scramble(): a complemented variable
// swaps the weights of its two literals.
IntegerWeights rename(const IntegerWeights &w, const std::vector<int> &renamed) {
    IntegerWeights out(w.size());
    for (size_t v = 1; v < w.size(); ++v)
        out[size_t(std::abs(renamed[v]))] = renamed[v] > 0 ? w[v] : std::array<mpz_class, 2>{w[v][1], w[v][0]};
    return out;
}

gc::Weights internal(const IntegerWeights &w) {
    gc::Weights out(unsigned(w.size() - 1));
    for (unsigned v = 1; v < w.size(); ++v)
        out.set(v, w[v][1], w[v][0]);
    return out;
}

// The public entry: each weight divided by a random denominator.
std::optional<mpq_class> count_rational(unsigned n, const Clauses &clauses, const IntegerWeights &w,
                                        mpz_class &scale, std::string &detail, bool &unsatisfiable) {
    gc::LiteralWeights q(n + 1, {mpq_class(1), mpq_class(1)});
    scale = 1;
    for (unsigned v = 1; v <= n; ++v) {
        const int d = 1 + rnd(3) * rnd(4);
        q[v] = {mpq_class(w[v][0], d), mpq_class(w[v][1], d)};
        q[v][0].canonicalize();
        q[v][1].canonicalize();
        scale *= d;
    }
    return gc::count_weighted(n, clauses, q, unlimited, detail, unsatisfiable);
}

void fail_weighted(const char *what, unsigned n, const Clauses &clauses, const IntegerWeights &w,
                   const mpz_class &expected, const std::optional<mpz_class> &got) {
    fail(what, n, clauses, expected, got);
    for (unsigned v = 1; v <= n; ++v)
        if (w[v][0] != 1 || w[v][1] != 1)
            std::printf("c p weight %u %s 0\nc p weight -%u %s 0\n", v, w[v][1].get_str().c_str(), v,
                        w[v][0].get_str().c_str());
}

struct WeightedCoverage {
    unsigned counted = 0, cuts = 0, bulk = 0, joint = 0, conditioned = 0, declined = 0;
};

// One generated circuit with weights on inputs and gate outputs alike,
// through the public entry, through the circuit counter with the given
// limits, and through the conditioned counter.
void check_weighted(Generator &g, const IntegerWeights &plain, const gc::CircuitLimits &limits,
                    WeightedCoverage &seen, bool must_count) {
    const mpz_class expected = g.mass(plain);
    const bool satisfiable = g.models() != 0;
    std::vector<int> renamed;
    const Clauses clauses = scramble(g.n, g.cnf(), &renamed);
    const IntegerWeights w = rename(plain, renamed);

    mpz_class scale;
    std::string detail;
    bool unsatisfiable = false;
    const auto whole = count_rational(g.n, clauses, w, scale, detail, unsatisfiable);
    if (whole ? *whole * scale != expected : must_count)
        fail_weighted("weighted circuit through count_weighted", g.n, clauses, w, expected,
                      whole ? std::optional<mpz_class>(mpz_class(*whole * scale)) : std::nullopt);
    if (unsatisfiable && satisfiable)
        fail_weighted("weighted circuit called unsatisfiable", g.n, clauses, w, expected, {});
    seen.counted += whole.has_value();

    gc::Budget budget(unlimited);
    std::string method;
    bool none = false;
    const gc::Weights integers = internal(w);
    const auto limited = gc::count_weighted_formula({g.n, clauses}, integers, budget, method, none, limits);
    if (limited && *limited != expected)
        fail_weighted("weighted circuit with small limits", g.n, clauses, w, expected, limited);
    seen.declined += !limited;
    seen.cuts += limited && method.find("by cut ") != std::string::npos &&
                 method.find("by cut 0") == std::string::npos;
    seen.bulk += limited && method.find("in bulk ") != std::string::npos &&
                 method.find("in bulk 0") == std::string::npos;
    seen.joint += limited && method.find("joint ") != std::string::npos &&
                  method.find("joint 0") == std::string::npos;

    std::string conditioned;
    const auto pinned = gc::count_conditioned({g.n, clauses}, budget, conditioned, limits, &integers);
    if (pinned && *pinned != expected)
        fail_weighted("weighted conditioned circuit", g.n, clauses, w, expected, pinned);
    seen.conditioned += pinned.has_value();
}

// Weighted counts of random circuits and of word comparisons, where small
// limits force cuts, whose weighted gates then lie on either side of the
// cut or across it.
WeightedCoverage weighted_circuits() {
    WeightedCoverage seen;
    gc::CircuitLimits tiny;
    tiny.bdd_nodes = 2000;
    gc::CircuitLimits bulk = tiny;
    bulk.enumerated = 128;
    gc::CircuitLimits narrow;
    narrow.bdd_nodes = 256;
    for (int t = 0; t < 600; ++t) {
        Generator g;
        const int k = 3 + rnd(8);
        for (int i = 0; i < k; ++i)
            g.input();
        for (int i = 2 * k + rnd(30); i > 0; --i)
            g.random_gate();
        for (int i = rnd(5); i > 0; --i) {
            Clause c;
            for (int j = 1 + rnd(3); j > 0; --j)
                c.push_back(g.any());
            g.constraints.push_back(c);
        }
        if (t % 4 == 0) // pinned signals, for the conditioned counter
            for (int i = 1 + rnd(3); i > 0; --i)
                g.constraints.push_back({g.any()});
        check_weighted(g, random_weights(g.n, 10 + rnd(70)), t % 3 ? gc::CircuitLimits{} : narrow, seen, true);
    }
    for (int t = 0; t < 400; ++t) {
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
            g.constraints.push_back({lt, g.gate({y[1], y[2], z[1], z[2]}, 0xFFFE)});
        }
        // Weights on one word and on signals over that word alone stay
        // on one side of a cut. Weights on the other signals may cross it.
        IntegerWeights weight(g.n + 1, {mpz_class(1), mpz_class(1)});
        const auto weigh = [&](int v) {
            weight.resize(g.n + 1, {mpz_class(1), mpz_class(1)});
            weight[v] = random_weights(1, 100)[1];
        };
        const auto narrow_signal = [&](const std::vector<int> &word) {
            const int a = word[rnd(int(word.size()))], b = word[rnd(int(word.size()))];
            return g.gate({a, b}, rnd(2) ? 0x6 : 0x8);
        };
        switch (t % 5) {
        case 0:
            weight = random_weights(g.n, 5 + rnd(30));
            break;
        case 1:
            weight = random_weights(g.n, 60);
            break;
        case 2: // inputs only
            for (int v : g.inputs)
                if (rnd(2))
                    weigh(v);
            break;
        default: // inputs and narrow signals of a few words
            for (const auto *word : {&x, &y, &z})
                if (rnd(2)) {
                    weigh((*word)[rnd(int(word->size()))]);
                    for (int i = rnd(3); i > 0; --i)
                        weigh(narrow_signal(*word));
                }
        }
        weight.resize(g.n + 1, {mpz_class(1), mpz_class(1)});
        check_weighted(g, weight, t % 2 ? tiny : bulk, seen, false);
    }
    // The circuit of conditioned_cuts(), which the conditioned counter cuts.
    gc::CircuitLimits pinned;
    pinned.bdd_nodes = 192;
    pinned.enumerated = 2;
    for (int t = 0; t < 60; ++t) {
        Generator g = guarded_circuit();
        check_weighted(g, random_weights(g.n, t % 3 ? 10 + rnd(50) : 100), t % 2 ? pinned : gc::CircuitLimits{}, seen,
                       false);
    }
    return seen;
}

void input_guards() {
    std::string detail;
    auto limit = gc::default_work_limit;
    gc::Projection bad_mask{0, 1};
    if (gc::count_cnf(2, {{3}}, limit, detail) ||
        gc::count_cnf(2, {{0}}, limit, detail) ||
        gc::count_cnf(2, {{1}}, limit, detail, &bad_mask) ||
        gc::count_cnf(2, {{1}}, 0, detail))
        ++failures;
    // Check an exact work boundary. The last charged operation must
    // succeed at the measured allowance and fail one unit below it.
    const Clauses parity{{1, 2, 3}, {-1, -2, 3}, {-1, 2, -3}, {1, -2, -3}};
    const gc::Projection visible{0, 1, 0, 1};
    for (const gc::Projection *mask : {static_cast<const gc::Projection *>(nullptr), &visible}) {
        uint64_t used = 0, repeated = 0;
        auto exact = gc::count_cnf(3, parity, limit, detail, mask, &used);
        if (!exact || *exact != 4 || !used ||
            gc::count_cnf(3, parity, used - 1, detail, mask) ||
            gc::count_cnf(3, parity, used, detail, mask, &repeated) != exact || repeated != used)
            ++failures;
    }
    gc::Budget tiny(5);
    tiny.charge(5);
    try {
        tiny.charge(UINT64_MAX);
        ++failures;
    } catch (const gc::OutOfBudget &) {
        if (tiny.used() != 5)
            ++failures;
    }
    // Visiting each variable of one large clause must not repeatedly
    // sort the entire set of its neighbours for gate recognition.
    gc::Budget budget(limit);
    Clause wide;
    for (int v = 1; v <= 50000; ++v)
        wide.push_back(v);
    auto s = gc::simplify({50000, {wide}}, budget);
    if (s.unsatisfiable || s.free || s.formula.n != 50000 || s.formula.clauses.size() != 1)
        ++failures;
}

} // namespace

int main() {
    {
        gc::LiteralWeights weights(3, {1, 1});
        weights[1][0] = mpq_class(1, mpz_class(1) << 4096);
        bool unsat = false;
        std::string reason;
        if (gc::count_weighted(2, {{1, 2}}, weights, 8, reason, unsat) || reason != "work limit") {
            std::cerr << "expected a decline before scaling large rationals: " << reason << std::endl;
            return 1;
        }
    }
    input_guards();
    const unsigned simplified = simplification();
    const unsigned parity = parity_systems();
    const unsigned circuits = random_circuits();
    const unsigned cuts = word_comparisons();
    const unsigned bilinear = bilinear_systems();
    std::printf("bilinear systems counted %u\n", bilinear);
    random_cnfs();
    deep_chain();
    std::printf("circuit counts: %d failures; %u simplifications checked, %u parity systems, "
                "%u circuits counted, %u components by cut\n",
                failures, simplified, parity, circuits, cuts);
    const unsigned intersections = affine_intersections();
    forward_circuits();
    conditioned_cuts();
    std::printf("affine intersections counted %u\n", intersections);
    const WeightedCoverage heavy = weighted_circuits();
    std::printf("weighted circuits: counted %u, with small limits by cut %u (in bulk %u, joint %u) declined %u, "
                "conditioned %u; %d failures\n",
                heavy.counted, heavy.cuts, heavy.bulk, heavy.joint, heavy.declined, heavy.conditioned, failures);
    if (intersections < 20 || bilinear < 20 || parity < 100 || circuits < 1000 || cuts < 100 ||
        heavy.counted < 900 || heavy.cuts < 100 || heavy.bulk - heavy.joint < 20 || heavy.joint < 5 ||
        heavy.conditioned < 30) {
        std::printf("FAIL: too little coverage\n");
        return 1;
    }
    return failures ? 1 : 0;
}
