// SPDX-License-Identifier: MIT

// Unit test of elimination/proof.cpp: there has to be a proof for almost all random small problems
// and for a grid, with narrow tables and each variable once.

#include "src/direct_count/elimination/count.hpp"
#include "src/direct_count/elimination/proof.hpp"

#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>

// With a directory as argument, writes there the CNFs, proofs and counts for the Lean checker.
namespace {
using namespace GanakInt;
using circuit::Clause;
using circuit::Clauses;

void check(bool ok, const std::string &message) {
    if (!ok) throw std::runtime_error(message);
}

Clauses random_rows(std::mt19937 &rand, unsigned n, unsigned long_row) {
    Clauses rows(rand() % (2 * n) + 1);
    const unsigned span = 2 + unsigned(rand() % 6);
    for (auto &row : rows) {
        const unsigned start = unsigned(rand() % n);
        for (unsigned k = 1 + rand() % 4; k; --k) {
            const int v = int(1 + (start + rand() % span) % n);
            row.push_back(rand() % 2 ? v : -v);
        }
    }
    if (long_row)
        for (unsigned k = 0; k < long_row; ++k) {
            const int v = int(1 + rand() % n);
            rows.back().push_back(rand() % 2 ? v : -v);
        }
    return rows;
}
} // namespace

int main(int argc, char **argv) try {
    std::mt19937 rand(314159);
    unsigned found = 0;
    for (unsigned trial = 0; trial < 400; ++trial) {
        const unsigned n = 1 + unsigned(rand() % 40);
        const auto rows = random_rows(rand, n, trial % 4 == 0 ? unsigned(rand() % 40) : 0);
        std::vector<unsigned> vars(n);
        std::iota(vars.begin(), vars.end(), 1u);
        circuit::Budget budget(1'000'000'000), other(1'000'000'000);
        std::string detail;
        const auto proof = elimination::prove_tables(vars, rows, budget);
        const auto count = elimination::count(n, rows, other, detail);
        check(count.has_value(), "no count: " + detail);
        if (!proof) continue;
        ++found;
        check(proof->width <= 18, "too wide");
        auto order = proof->order;
        std::sort(order.begin(), order.end());
        check(std::adjacent_find(order.begin(), order.end()) == order.end(), "a variable is there twice");
        if (argc < 2) continue;
        const std::string name = std::string(argv[1]) + "/" + std::to_string(trial);
        std::ofstream cnf(name + ".cnf");
        cnf << "p cnf " << n << ' ' << rows.size() << '\n';
        for (const auto &row : rows) {
            for (int lit : row) cnf << lit << ' ';
            cnf << "0\n";
        }
        std::ofstream(name + ".b") << proof->line();
        std::ofstream(name + ".count") << *count << '\n';
    }
    check(found > 390, "only " + std::to_string(found) + " proofs");

    // A grid of 6 x 40 cells, no two neighbors true.
    Clauses grid;
    for (int i = 0; i < 240; ++i) {
        if (i % 6 != 5) grid.push_back({-(i + 1), -(i + 2)});
        if (i < 234) grid.push_back({-(i + 1), -(i + 7)});
    }
    std::vector<unsigned> vars(240);
    std::iota(vars.begin(), vars.end(), 1u);
    circuit::Budget budget(1'000'000'000);
    const auto proof = elimination::prove_tables(vars, grid, budget);
    check(proof.has_value(), "no proof for the grid");
    check(proof->width <= 8 && proof->order.size() == 240, "grid width " + std::to_string(proof->width));
    circuit::Budget none(10);
    check(!elimination::prove_tables(vars, grid, none), "budget");
    check(!elimination::prove_tables(vars, grid, budget, {.width = 3, .cells = 1000}), "width");
    std::cout << found << " proofs\n";
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
