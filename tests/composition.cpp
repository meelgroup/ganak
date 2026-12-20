// SPDX-License-Identifier: MIT
#include "src/composition/count.hpp"
#include "src/circuit/inline.hpp"

#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <random>

using namespace GanakInt;
using namespace GanakInt::circuit;
namespace {
constexpr composition::Limits limits{1000000, 1000000, 1000000, 1000000};

void require(bool ok, const char *why) {
    if (!ok) {
        std::cerr << why << '\n';
        std::exit(1);
    }
}

unsigned oracle(unsigned n, const Clauses &rows) {
    unsigned result = 0;
    for (unsigned bits = 0; bits < (1u << n); ++bits) {
        bool ok = true;
        for (const auto &row : rows) {
            bool sat = false;
            for (int l : row) sat |= bool(bits & (1u << (var_of(l) - 1))) == (l > 0);
            ok &= sat;
        }
        result += ok;
    }
    return result;
}

void split_or(Clauses &rows, int a, int b, int t) {
    rows.push_back({-t, a, b});
    rows.push_back({t, -a});
    rows.push_back({t, -b});
}
} // namespace

int main() {
    std::string info;
    Budget shared(5000000);
    require(!composition::count(4, {{1, -5}}, limits, shared, info), "invalid index");
    require(!composition::count(4, {{1, 0}}, limits, shared, info), "literal zero");
    require(composition::count(4, {{}}, limits, shared, info) == 0, "empty clause");
    require(composition::count(11, {}, limits, shared, info) == 2048, "free count");
    require(!composition::count(4, {{1}, {2}}, {}, shared, info), "disabled methods");

    Clauses tree;
    split_or(tree, -1, 2, -5);
    split_or(tree, -5, -3, 6);
    tree.push_back({6, 4});
    Projection mask{0, 1, 1, 1, 1, 0, 0};
    auto once = mask;
    Budget small(9);
    try {
        inline_disjunction_tree(6, tree, small, &once);
        require(false, "expected rewrite limit");
    } catch (const OutOfBudget &) {}
    require(mask == once, "mask changed on failure");
    auto reduced = inline_disjunction_tree(6, tree, shared, &mask);
    require(reduced && reduced->n == 4 && oracle(4, reduced->clauses) == oracle(6, tree)
            && mask == Projection({0, 1, 1, 1, 1}), "signed OR tree");
    mask = {0, 1, 1, 1, 1, 1, 1};
    require(!inline_disjunction_tree(6, tree, shared, &mask), "visible gate removed");

    // Exercise exhaustion between factors. Keep the first proof and
    // all constraints of the unsolved factor, including free dimensions.
    const Clauses mixed{{1, 2}, {3, -5, 6}, {4, -6}, {5, 4}, {-3, 5}};
    unsigned partials = 0;
    for (unsigned w = 0; w <= 500; ++w) {
        Budget budget(w);
        composition::Remainder r;
        auto z = composition::count(8, mixed, limits, budget, info, &r);
        require(budget.used() <= w, "budget exceeded");
        if (z) require(*z == oracle(8, mixed), "incorrect full count");
        if (r.completed) {
            ++partials;
            require(!z && r.formula.n < 8 &&
                    r.multiplier * oracle(r.formula.n, r.formula.clauses) == oracle(8, mixed),
                    "incorrect remainder or multiplier");
        }
    }
    require(partials > 0, "partial handoff not reached");

    std::mt19937 rng(348399);
    unsigned bridges = 0, solved = 0;
    for (unsigned i = 0; i < 600; ++i) {
        Clauses rows{{1, 2, 3}, {4, -5, 6}};
        for (unsigned side : {0, 3})
            for (unsigned j = 0; j < i % 7; ++j) {
                auto &row = rows.emplace_back();
                for (unsigned k = 0; k < 2 + j % 2; ++k)
                    row.push_back((rng() & 1 ? 1 : -1) * int(1 + side + rng() % 3));
            }
        if (i % 3) {
            rows.push_back({-1, 4});
            if (i % 5 == 0) rows.back().push_back(1);
            if (i % 7 == 0) rows.back().push_back(4);
            if (i % 11 == 0) rows.back().push_back(-7);
        }
        std::shuffle(rows.begin(), rows.end(), rng);
        unsigned n = (i % 11 == 0 || i % 3 == 0) ? 7 : 6;
        Budget budget(1000000);
        auto z = composition::count(n, rows, limits, budget, info);
        if (!z) continue;
        ++solved;
        bridges += info.find("bridges=1") != std::string::npos;
        require(*z == oracle(n, rows), "bridge mismatch");
    }
    require(bridges >= 100 && solved >= 400, "insufficient bridge coverage");
    std::cout << solved << " exact compositions, " << bridges << " clause cuts and "
              << partials << " checked partial handoffs\n";
}
