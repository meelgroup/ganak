// SPDX-License-Identifier: MIT

// Unit test of circuit/gate_proof.cpp: removing unused gates must not change the count,
// and must write the right proof line.

#include "src/direct_count/circuit/gate_proof.hpp"
#include <iostream>
#include <random>
#include <stdexcept>
using namespace GanakInt::circuit;
namespace {
void require(bool ok) {
    if (!ok) throw std::logic_error("failed gate proof test");
}
Problem problem(int n, const Clauses &clauses) {
    Problem p;
    for (int v = 1; v <= n; ++v) p.vars.push_back(v);
    for (const auto &c : clauses) {
        auto &row = p.rows.emplace_back();
        for (int l : c) row.push_back({{var_of(l)}, l < 0});
    }
    return p;
}
mpz_class count(unsigned n, const Problem &p) {
    Budget budget(1u << 30);
    auto r = count_affine_forms(n, {}, p.rows, budget);
    require(bool(r));
    return *r;
}
std::string check(int n, const Clauses &clauses, size_t removed) {
    auto p = problem(n, clauses);
    const auto before = count(n, p);
    std::string text;
    Budget budget(1u << 30);
    require(remove_unused(p, budget, text) == removed);
    require(p.vars.size() == n - removed);
    require(count(n, p) == before << removed);
    return text;
}
Clauses random_circuit(std::mt19937 &rng, int inputs, int gates) {
    Clauses out;
    for (int x = inputs + 1; x <= inputs + gates; ++x) {
        int a = 1 + int(rng() % (x - 1)), b = 1 + int(rng() % (x - 2));
        if (b >= a) ++b;
        if (rng() & 1) a = -a;
        if (rng() & 1) b = -b;
        if (rng() % 3 == 0)
            for (int s : {1, -1}) {
                out.push_back({s * x, s * a, b});
                out.push_back({s * x, -s * a, -b});
            }
        else {
            const int y = rng() & 1 ? x : -x;
            out.push_back({-y, a});
            out.push_back({y, -a, -b});
            out.push_back({b, -y});
        }
    }
    std::shuffle(out.begin(), out.end(), rng);
    return out;
}
} // namespace
int main() {
    require(check(3, {{3, -1, -2}, {-3, 1}, {2, -3}}, 1) == "g 3 0\n");
    require(check(3, {{3, -1, -2}, {-3, 1}}, 0).empty());
    require(check(4, {{3, -1, -2}, {-3, 1}, {2, -3}, {3, 4}}, 0).empty());
    require(check(3, {{1, 2, 3}, {1, -2, -3}, {-1, 2, -3}, {-1, -2, 3}}, 1) == "g 1 0\n");
    require(check(2, {{1}, {1, 2}}, 1) == "g 1 0\n");
    require(check(3, {{1, 2}, {1, 3}}, 0).empty());
    // 5 = 1 xor 4 goes before 4 = 1 and 2, whatever their numbers.
    require(check(5, {{4, -1, -2}, {-4, 1}, {2, -4}, {5, -1, 4}, {5, 1, -4}, {-5, 1, 4}, {-5, -1, -4}}, 2) ==
            "g 5 4 0\n");
    Clauses wide{{40}};
    for (int v = 1; v < 40; ++v) {
        wide[0].push_back(v);
        wide.push_back({-v, -40});
    }
    require(check(40, wide, 1) == "g 40 0\n");
    std::mt19937 rng(1);
    size_t removed = 0;
    for (int i = 0; i < 300; ++i) {
        const int inputs = 3 + int(rng() % 4), gates = 1 + int(rng() % 12);
        auto clauses = random_circuit(rng, inputs, gates);
        // Every gate goes, in some order.
        check(inputs + gates, clauses, gates);
        clauses.push_back({inputs + 1, inputs + gates});
        auto p = problem(inputs + gates, clauses);
        std::string text;
        Budget budget(1u << 30);
        const size_t k = remove_unused(p, budget, text);
        removed += k;
        check(inputs + gates, clauses, k);
    }
    require(removed > 0);
    std::cout << "gate proofs: ok\n";
}
