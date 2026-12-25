// SPDX-License-Identifier: MIT
// Differential checks for the projected witness and separator counter.
#include "src/direct_count/circuit/projected.hpp"
#include "projected_reference.hpp"

#include <algorithm>
#include <iostream>
#include <random>

namespace {
using namespace GanakInt::circuit;
using projected_test::brute;
using projected_test::scramble;
std::mt19937 rng(173711);
int pick(int n) { return int(rng() % n); }

unsigned checked = 0, declined = 0;
void test(unsigned n, Clauses cs, Projection visible, unsigned expected, bool required) {
    scramble(cs, visible, rng);
    std::string detail;
    Budget budget(default_work_limit);
    auto answer = count_projected(n, cs, visible, budget, detail);
    if (!answer && !required) {
        declined++;
        return;
    }
    if (!answer || *answer != expected) {
        std::cerr << "expected " << expected << " got " << (answer ? answer->get_str() : "declined") << " "
                  << detail << "\n";
        std::exit(1);
    }
    checked++;
}

void random_formula(int rounds) {
    while (rounds--) {
        int n = 1 + pick(10);
        Projection visible(n + 1);
        for (int i = 1; i <= n; i++)
            visible[i] = pick(2);
        Clauses cs;
        int m = pick(16);
        while (m--) {
            Clause c;
            int k = pick(6);
            if (k == 0 && pick(5))
                k = 2;
            while (k--)
                c.push_back((1 + pick(n)) * (pick(2) ? 1 : -1));
            cs.push_back(c);
        }
        test(n, cs, visible, brute(cs, visible), false);
    }
}

// Sequential one-sided unary counter to enforce at most k input bits.
// The reference enumerates just the Boolean inputs and computes their
// Hamming weight directly, independently of the CNF representation.
void at_most(Clauses &cs, int m, int k, int &n) {
    std::vector<int> previous;

    for (int i = 1; i <= m; i++) {
        std::vector<int> current;
        int width = std::min(i, k + 1);
        for (int j = 0; j < width; j++) {
            current.push_back(++n);
            if (j < int(previous.size()))
                cs.push_back({-previous[j], n});
            if (!j)
                cs.push_back({-i, n});
            else
                cs.push_back({-i, -previous[j - 1], n});
        }
        previous = current;
    }
    cs.push_back({-previous[k]});
}

// The two overlapping disjunctions share 18 variables. A suffix may
// occur below prefixes with different remaining weight allowances.
void sparse_cardinality() {
    int n = 24;
    Clauses cs;
    at_most(cs, 24, 2, n);
    for (int first : {1, 4}) {
        int aux = ++n;
        Clause a{aux}, b{-aux};
        for (int i = first; i < first + 21; ++i)
            (i < first + 10 ? a : b).push_back(i);
        cs.push_back(a);
        cs.push_back(b);
    }
    Projection visible(n + 1);
    std::fill(visible.begin() + 1, visible.begin() + 25, 1);
    // 24 singletons and 276 pairs, less six assignments supported
    // entirely inside each of the two disjoint excluded triples.
    for (int i = 0; i < 12; ++i)
        test(n, cs, visible, 288, true);
}

void cardinality(int rounds, bool exact) {
    while (rounds--) {
        int m = 5 + pick(8), k = 1 + pick(m - 1), n = m;
        Clauses cs;
        if (exact) {
            // Insertion network with both directions encoded. Each output
            // of a comparator is the OR or AND of the two inputs.
            std::vector<int> sorted;
            for (int i = 1; i <= m; i++) {
                int carry = i;
                for (int &a : sorted) {
                    int h = ++n, l = ++n;
                    cs.push_back({-a, h});
                    cs.push_back({-carry, h});
                    cs.push_back({a, carry, -h});
                    cs.push_back({a, -l});
                    cs.push_back({carry, -l});
                    cs.push_back({-a, -carry, l});
                    a = h;
                    carry = l;
                }
                sorted.push_back(carry);
            }
            cs.push_back({sorted[k - 1]});
            cs.push_back({-sorted[k]});
        } else {
            at_most(cs, m, k, n);
        }
        Clauses local;
        for (int i = 0, end = 2 + pick(5); i < end; i++) {
            int a = 1 + pick(m - 1), b = 1 + pick(m - 1);
            if (a == b)
                b = b % (m - 1) + 1;
            if (pick(2))
                a = -a;
            if (pick(2))
                b = -b;
            local.push_back({a, b});
            // Two clauses equivalent after quantification to a | b.
            cs.push_back({a, ++n});
            cs.push_back({b, -n});
        }
        // Bridge unrelated groups with a chain of unused definitions.
        // The intermediate fanout can exceed the direct peel bound.
        int link = n;
        for (int i = 0; i < 8; i++) {
            int a = link, b = 1 + pick(link - 1);
            int o = ++n;
            if (i % 2) {
                cs.push_back({-o, a});
                cs.push_back({-o, b});
                cs.push_back({o, -a, -b});
            } else {
                cs.push_back({-o, a, b});
                cs.push_back({-o, -a, -b});
                cs.push_back({o, -a, b});
                cs.push_back({o, a, -b});
            }
            if (i == 0 || i > 4)
                link = o;
        }
        Projection visible(n + 1);
        std::fill(visible.begin() + 1, visible.begin() + m + 1, 1);
        unsigned answer = 0;
        for (int bits = 0; bits < (1 << m); bits++) {
            int ones = 0;
            for (int j = 0; j < m; j++)
                ones += (bits >> j) & 1;
            if (ones > k || (exact && ones != k))
                continue;
            auto val = [&](int t) { return ((bits >> (std::abs(t) - 1)) & 1) == (t > 0); };
            answer += std::all_of(local.begin(), local.end(),
                                  [&](const Clause &c) { return val(c[0]) || val(c[1]); });
        }
        test(n, cs, visible, answer, true);
    }
}
} // namespace
int main(int argc, char **argv) {
    int rounds = argc > 1 ? std::atoi(argv[1]) : 300;
    random_formula(rounds * 3);
    cardinality(rounds, false);
    cardinality(rounds, true);
    sparse_cardinality();
    std::cout << "checked " << checked << " declined " << declined << "\n";
    return checked < unsigned(rounds * 2);
}
