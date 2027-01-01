// SPDX-License-Identifier: MIT
// Brute-force check of the factor route: random small CNFs with weighted
// private gate outputs, exactly-one groups, units, projection and renamed,
// negated variables, against the sum over all assignments.
#include "src/direct_count/factor/count.hpp"

#include <array>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <stdexcept>

namespace {
using namespace GanakInt::factor;
using GanakInt::circuit::Budget;
using GanakInt::circuit::Clause;
using GanakInt::circuit::Clauses;
using GanakInt::circuit::Projection;

void check(bool ok, const std::string &message) {
    if (!ok) throw std::runtime_error(message);
}

struct Case {
    unsigned n = 0;
    Clauses rows;
    std::vector<std::array<mpq_class, 2>> weight; // by variable: of the false and of the true literal
    Projection visible;
    bool projected = false;
};

std::string text(const Case &c) {
    std::string s = "p cnf " + std::to_string(c.n) + " " + std::to_string(c.rows.size()) + "\n";
    if (c.projected) {
        s += "c p show";
        for (unsigned v = 1; v <= c.n; ++v)
            if (c.visible[v]) s += " " + std::to_string(v);
        s += " 0\n";
    }
    for (unsigned v = 1; v <= c.n; ++v)
        for (int b = 1; b >= 0; --b)
            if (c.weight[v][b] != 1 || c.weight[v][1 - b] != 1)
                s += "c p weight " + std::to_string(b ? int(v) : -int(v)) + " " + c.weight[v][b].get_str() + " 0\n";
    for (const auto &row : c.rows) {
        for (int l : row) s += std::to_string(l) + " ";
        s += "0\n";
    }
    return s;
}

// The sum, over the visible assignments with an extension, of the weights of their literals.
mpq_class oracle(const Case &c) {
    check(c.n <= 18, "oracle bound");
    unsigned mask = 0;
    for (unsigned v = 1; v <= c.n; ++v) mask |= unsigned(c.visible[v]) << (v - 1);
    std::vector<bool> seen(size_t(1) << c.n);
    mpq_class total = 0;
    for (unsigned m = 0; m < seen.size(); ++m) {
        if (seen[m & mask]) continue;
        bool ok = true;
        for (const auto &row : c.rows) {
            bool sat = false;
            for (int l : row) sat = sat || ((m >> (std::abs(l) - 1)) & 1U) == unsigned(l > 0);
            if (!sat) {
                ok = false;
                break;
            }
        }
        if (!ok) continue;
        seen[m & mask] = true;
        mpq_class term = 1;
        for (unsigned v = 1; v <= c.n; ++v)
            if (c.visible[v]) term *= c.weight[v][(m >> (v - 1)) & 1U];
        total += term;
    }
    return total;
}

Source source(const Case &c) {
    Source s;
    s.variables = c.n;
    s.clauses = c.rows.size();
    s.size = [&c](size_t i) { return c.rows[i].size(); };
    s.row = [&c](size_t i, Clause &row) { row = c.rows[i]; };
    s.weight = [&c](int l) { return &c.weight[size_t(std::abs(l))][l > 0]; };
    s.visible = c.projected ? &c.visible : nullptr;
    return s;
}

using Rng = std::mt19937_64;
unsigned pick(Rng &rng, unsigned lo, unsigned hi) { return lo + unsigned(rng() % (hi - lo + 1)); }
bool chance(Rng &rng, unsigned percent) { return rng() % 100 < percent; }

mpq_class random_weight(Rng &rng, bool large) {
    if (large) {
        mpq_class q(mpz_class(long(rng() % 1000000007) + 1), mpz_class(long(rng() % 999983) + 1));
        q.canonicalize();
        return chance(rng, 20) ? mpq_class(-q) : q;
    }
    static const char *const values[] = {"0", "1", "1/2", "1/3", "2/3", "2", "-1", "3/7", "5/4", "-2/5", "1/10", "9/10", "288/1000", "3"};
    mpq_class q(values[rng() % (sizeof(values) / sizeof(*values))]);
    q.canonicalize();
    return q;
}

Case generate(Rng &rng) {
    Case c;
    const unsigned base = pick(rng, 1, 9), gates = pick(rng, 1, 5);
    c.n = base + gates;
    auto literal = [&](unsigned v) { return chance(rng, 50) ? int(v) : -int(v); };
    auto distinct = [&](unsigned k, unsigned top) {
        std::set<unsigned> vars;
        while (vars.size() < std::min(k, top)) vars.insert(pick(rng, 1, top));
        return std::vector<unsigned>(vars.begin(), vars.end());
    };
    // exactly-one groups, some of them incomplete or overlapping
    std::vector<unsigned> order(base);
    for (unsigned i = 0; i < base; ++i) order[i] = i + 1;
    std::shuffle(order.begin(), order.end(), rng);
    for (size_t at = 0; at + 2 <= order.size() && chance(rng, 70);) {
        const unsigned size = std::min<unsigned>(pick(rng, 2, 5), unsigned(order.size() - at));
        Clause group;
        for (unsigned i = 0; i < size; ++i) group.push_back(literal(order[at + i]));
        c.rows.push_back(group);
        const bool incomplete = chance(rng, 10);
        for (unsigned i = 0; i < size; ++i)
            for (unsigned j = i + 1; j < size; ++j)
                if (!incomplete || chance(rng, 70)) c.rows.push_back({-group[i], -group[j]});
        at += chance(rng, 10) ? size - 1 : size;
    }
    for (unsigned i = pick(rng, 0, 3); i--;) {
        Clause row;
        for (unsigned v : distinct(pick(rng, 1, 3), base)) row.push_back(literal(v));
        c.rows.push_back(row);
    }
    // gates: y <-> AND of literals, mostly private
    for (unsigned g = 0; g < gates; ++g) {
        const unsigned y = base + g + 1;
        const int out = literal(y);
        // sometimes an input is an earlier gate output, so neither is private alone
        const auto inputs = distinct(pick(rng, 0, 4), chance(rng, 10) ? y - 1 : base);
        Clause big{out};
        Clauses small;
        for (unsigned v : inputs) {
            const int l = literal(v);
            big.push_back(-l);
            small.push_back({-out, l});
        }
        if (!small.empty() && chance(rng, 7)) small.pop_back(); // not a gate
        c.rows.push_back(big);
        for (auto &row : small) c.rows.push_back(row);
        if (chance(rng, 10)) c.rows.push_back({literal(y), literal(pick(rng, 1, base))}); // not private
        if (chance(rng, 3)) c.rows.push_back(c.rows.back());                           // a duplicate clause
    }
    c.weight.assign(c.n + 1, {mpq_class(1), mpq_class(1)});
    c.visible.assign(c.n + 1, 1);
    c.visible[0] = 0;
    c.projected = chance(rng, 40);
    const bool large = chance(rng, 15);
    for (unsigned v = 1; v <= c.n; ++v) {
        const bool gate = v > base;
        if (c.projected && chance(rng, gate ? 20 : 35)) {
            c.visible[v] = 0;
            continue;
        }
        if (!chance(rng, gate ? 85 : 35)) continue;
        c.weight[v][1] = random_weight(rng, large);
        c.weight[v][0] = chance(rng, 50) ? mpq_class(1) : random_weight(rng, large);
    }
    // rename the variables, negate about half, shuffle clauses and literals
    std::vector<unsigned> name(c.n + 1);
    for (unsigned v = 0; v <= c.n; ++v) name[v] = v;
    std::shuffle(name.begin() + 1, name.end(), rng);
    std::vector<bool> flip(c.n + 1);
    for (unsigned v = 1; v <= c.n; ++v) flip[v] = chance(rng, 50);
    Case r;
    r.n = c.n;
    r.projected = c.projected;
    r.weight.resize(c.n + 1);
    r.visible.assign(c.n + 1, 0);
    for (unsigned v = 1; v <= c.n; ++v) {
        r.weight[name[v]] = {c.weight[v][flip[v]], c.weight[v][!flip[v]]};
        r.visible[name[v]] = c.visible[v];
    }
    for (auto row : c.rows) {
        for (int &l : row) {
            const unsigned v = unsigned(std::abs(l));
            l = ((l > 0) != flip[v] ? 1 : -1) * int(name[v]);
        }
        std::shuffle(row.begin(), row.end(), rng);
        r.rows.push_back(row);
    }
    std::shuffle(r.rows.begin(), r.rows.end(), rng);
    return r;
}

// A network of `nodes` variables with `values` values each, as the weighted
// CNF of a Bayesian network: node i > 0 has a table over itself and
// `parents` earlier nodes, one weighted gate output per row.
Case network(Rng &rng, unsigned nodes, unsigned values, unsigned parents, mpq_class &expected) {
    Case c;
    auto indicator = [&](unsigned node, unsigned value) { return int(node * values + value + 1); };
    c.n = nodes * values;
    for (unsigned i = 0; i < nodes; ++i) {
        Clause all;
        for (unsigned a = 0; a < values; ++a) {
            all.push_back(indicator(i, a));
            for (unsigned b = a + 1; b < values; ++b) c.rows.push_back({-indicator(i, a), -indicator(i, b)});
        }
        c.rows.push_back(all);
    }
    std::vector<mpq_class> weights(1, 1);
    std::vector<std::vector<unsigned>> scopes;
    for (unsigned i = 0; i < nodes; ++i) {
        std::vector<unsigned> scope;
        for (unsigned p = 0; p < std::min(parents, i); ++p) scope.push_back(pick(rng, 0, i - 1));
        std::sort(scope.begin(), scope.end());
        scope.erase(std::unique(scope.begin(), scope.end()), scope.end());
        scope.push_back(i);
        unsigned rows = 1;
        for (size_t j = 0; j < scope.size(); ++j) rows *= values;
        for (unsigned r = 0; r < rows; ++r) {
            const int y = int(++c.n);
            Clause big{y};
            for (unsigned j = 0, rest = r; j < scope.size(); ++j, rest /= values) {
                big.push_back(-indicator(scope[j], rest % values));
                c.rows.push_back({-y, indicator(scope[j], rest % values)});
            }
            c.rows.push_back(big);
            weights.push_back(mpq_class(long(rng() % 999) + 1, 1000));
            weights.back().canonicalize();
        }
        scopes.push_back(scope);
    }
    c.weight.assign(c.n + 1, {mpq_class(1), mpq_class(1)});
    for (unsigned y = nodes * values + 1; y <= c.n; ++y) c.weight[y][1] = weights[y - nodes * values];
    c.visible.assign(c.n + 1, 1);
    c.visible[0] = 0;
    // the sum over the assignments of the nodes of the product of the rows they select
    expected = 0;
    std::vector<unsigned> value(nodes);
    for (;;) {
        mpq_class term = 1;
        unsigned y = nodes * values;
        for (unsigned i = 0; i < nodes; ++i) {
            unsigned row = 0, rows = 1;
            for (size_t j = 0; j < scopes[i].size(); ++j, rows *= values) row += value[scopes[i][j]] * rows;
            term *= c.weight[y + row + 1][1];
            y += rows;
        }
        expected += term;
        unsigned i = 0;
        while (i < nodes && ++value[i] == values) value[i++] = 0;
        if (i == nodes) break;
    }
    return c;
}

std::optional<Answer> run(const Case &c, std::string &detail, uint64_t work = 1'000'000'000, Limits limits = {}) {
    Budget budget(work);
    return count(source(c), limits, budget, detail);
}
} // namespace

int main(int argc, char **argv) try {
    const unsigned cases = argc > 1 ? unsigned(std::stoul(argv[1])) : 30000;
    const uint64_t seed = argc > 2 ? std::stoull(argv[2]) : 1;
    // Many gates write the same cell. Retaining their growing products
    // must lead to a bounded decline even though the tables are tiny.
    Case repeated;
    repeated.n = 3503;
    repeated.visible.assign(repeated.n + 1, 1);
    repeated.weight.assign(repeated.n + 1, {1, 1});
    repeated.rows = {{-1, 3}, {-2, -3}};
    mpz_class power;
    mpz_ui_pow_ui(power.get_mpz_t(), 3, 160);
    for (int y = 4; y <= int(repeated.n); ++y) {
        repeated.weight[y][1] = power;
        repeated.rows.insert(repeated.rows.end(), {{y, -1, -2}, {-y, 1}, {-y, 2}});
    }
    std::string reason;
    const auto result = run(repeated, reason);
    check(!result && reason.find("storage") != std::string::npos, "product storage: " + reason);
    Rng rng(seed);
    unsigned counted = 0, zero = 0, no_gate = 0;
    for (unsigned i = 0; i < cases; ++i) {
        const Case c = generate(rng);
        std::string detail;
        const auto answer = run(c, detail);
        const bool is_zero = detail.rfind("the count is zero", 0) == 0;
        if (!answer && !is_zero) {
            no_gate += detail.rfind("no weighted private gate output", 0) == 0;
            continue;
        }
        const mpq_class expected = oracle(c);
        if (answer ? answer->total != expected || expected == 0 : expected != 0) {
            std::cerr << "case " << i << " of seed " << seed << ": counted " << (answer ? answer->total.get_str() : "0")
                      << ", expected " << expected << " (" << detail << ")\n"
                      << text(c);
            return 1;
        }
        (answer ? counted : zero) += 1;
        // The same within tight limits: an answer, if there is one, is the same.
        std::string tight;
        Limits small;
        small.table_cells = small.live_cells = 1 + rng() % 64;
        if (const auto again = run(c, tight, 200 + rng() % 4000, small)) check(again->total == expected, "tight limits changed the count");
        Limits plan;
        plan.plan_only = true;
        check(!run(c, tight, 1'000'000'000, plan), "a plan is not an answer");
    }
    check(counted * 4 >= cases, "the generator rarely makes the structure: " + std::to_string(counted) + " of " + std::to_string(cases));
    for (unsigned i = 0; i < 60; ++i) {
        mpq_class expected;
        const unsigned parents = pick(rng, 0, 3);
        const Case c = network(rng, pick(rng, 2, 6), pick(rng, 2, 4), parents, expected);
        std::string detail;
        const auto answer = run(c, detail);
        // Without parents every gate has one input, which the route leaves to Arjun.
        if (!parents && !answer) {
            check(detail.rfind("no weighted private gate output of two or more inputs", 0) == 0, "network " + std::to_string(i) + ": " + detail);
            continue;
        }
        check(answer && answer->total == expected, "network " + std::to_string(i) + ": " + detail);
    }
    std::cout << "factor: " << counted << " of " << cases << " counted, " << zero << " zero, " << no_gate << " without a gate\n";
    return 0;
} catch (const std::exception &e) {
    std::cerr << "factor test: " << e.what() << '\n';
    return 1;
}
