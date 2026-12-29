// SPDX-License-Identifier: MIT
#include "src/direct_count/or_normalize.hpp"

#include <cstdlib>
#include <iostream>
#include <numeric>
#include <random>

using namespace GanakInt::or_normalize;

namespace {
unsigned trial = 0;

void require(bool ok) {
    if (!ok) {
        std::cerr << "OR normalization failed at trial " << trial << '\n';
        std::exit(1);
    }
}

bool model(const Clauses &rows, unsigned bits) {
    for (const auto &row : rows) {
        bool sat = false;
        for (int x : row) sat |= ((bits >> (var_of(x)-1)) & 1U) == unsigned(x > 0);
        if (!sat) return false;
    }
    return true;
}

// Check every fiber of the map, not only the total. This also proves
// equality under any projection and literal prices on protected bits.
unsigned check(unsigned n, const Clauses &rows, Projection protect = {}, bool full_count = false) {
    if (protect.empty()) protect.resize(n+1);
    Budget budget(default_work);
    auto r = normalize(n, rows, protect, budget, full_count);
    if (!r) return 0;
    require(r->n < n && r->remap.size() == n+1);
    unsigned next = 0;
    for (unsigned v = 1; v <= n; ++v) {
        if (r->remap[v]) require(r->remap[v] == ++next);
        else require(!protect[v]);
    }
    require(next == r->n);
    for (const auto &c : r->clauses)
        for (int x : c) require(x && unsigned(var_of(x)) <= r->n);
    std::vector<unsigned> extensions(1U << r->n);
    for (unsigned a = 0; a < (1U << n); ++a) {
        if (!model(rows, a)) continue;
        unsigned image = 0;
        for (unsigned v = 1; v <= n; ++v)
            if (r->remap[v] && (a & (1U << (v-1)))) image |= 1U << (r->remap[v]-1);
        ++extensions[image];
    }
    for (unsigned a = 0; a < extensions.size(); ++a)
        require(extensions[a] == unsigned(model(r->clauses, a)));

    Budget short_by_one(budget.used()-1);
    require(!normalize(n, rows, protect, short_by_one, full_count));
    return n-r->n;
}

void define(Clauses &rows, int g, Clause inputs) {
    for (int x : inputs) rows.push_back({g,-x});
    inputs.push_back(-g);
    rows.push_back(std::move(inputs));
}

void examples() {
    require(!check(3, {{1,2,3}, {-1,-2}, {-1,-3}, {-2,-3}})); // no distinguished output
    Clauses rows;
    define(rows, -4, {1,-2,3});
    define(rows, 5, {-4,2});
    define(rows, -6, {-4,-3});
    rows.push_back({5,7});
    rows.push_back({-6,1,-7});
    require(check(8, rows) == 3); // shared prefix, tautology, free bit
    Projection protect(9);
    protect[4] = 1;
    require(check(8, rows, protect) == 2);
    rows.clear();
    define(rows, 3, {1,2});
    require(check(3, rows) == 1); // dangling definition
    for (unsigned i = 0; i < rows.size(); ++i) {
        auto partial = rows;
        partial.erase(partial.begin()+i);
        require(!check(3, partial));
    }
    define(rows, 5, {3,4});
    Projection retained(6);
    retained[5] = 1;
    require(check(5, rows, retained) == 1);
    require(check(5, rows, retained, true) == 1);
    auto mixed = rows;
    define(mixed, 7, {-5,6});
    require(check(7, mixed) == 2);        // can distribute into the retained parent
    require(!check(7, mixed, {}, true));  // preserve a circuit for full counting
    rows.push_back({5});
    require(check(5, rows) == 1); // asserted parent retained, both directions rewritten
    require(check(5, rows, {}, true) == 1);
    Budget b(default_work);
    auto flat = normalize(5, rows, Projection(6), b);
    require(flat && flat->clauses.size() == 5); // unit, reverse and three implications
    rows.clear();
    define(rows, 3, {1,4});
    define(rows, 4, {2,3});
    require(!check(4, rows)); // two possible extensions at 1=2=false
    rows.clear();
    define(rows, 3, {1,-4});
    rows.push_back({-4,2,-3});
    rows.push_back({4,-2}); // the two gates would share (3 | 4)
    require(!check(4, rows));
    rows.push_back({-5,1,2});
    rows.push_back({5,-1});
    rows.push_back({5,-2});
    require(check(5, rows) == 1); // unrelated gate still eligible
}
} // namespace

int main() {
    examples();
    std::mt19937 rng(308198);
    unsigned accepted = 0, full = 0;
    for (trial = 1; trial <= 6000; ++trial) {
        int n = 4 + int(rng()%7);
        auto pick = [&](int max) {
            int v = 1 + int(rng()%max);
            return rng() & 1 ? v : -v;
        };
        Clauses rows;
        for (int g = 3; g <= n; ++g) {
            Clause inputs;
            auto width = 2 + rng()%3;
            while (inputs.size() < width)
                inputs.push_back(pick(trial%4 ? g-1 : n)); // also cycles, duplicates, self dependencies
            define(rows, rng() & 1 ? g : -g, inputs);
        }
        auto extra = rng()%6;
        while (extra--) {
            Clause c(rng()%5);
            for (int &x : c) x = pick(n);
            rows.push_back(c);
        }
        if (trial%2) rows.erase(rows.begin() + (rng()%rows.size()));
        if (trial%3 == 0) rows.push_back(rows[rng()%rows.size()]);
        Projection protect(n+1);
        Clause names(n+1);
        std::iota(names.begin(), names.end(), 0);
        std::shuffle(names.begin()+1, names.end(), rng);
        for (int v = 1; v <= n; ++v) protect[v] = rng()%5 == 0;
        for (auto &row : rows) {
            for (int &x : row) x = x < 0 ? -names[-x] : names[x];
            std::shuffle(row.begin(), row.end(), rng);
        }
        std::shuffle(rows.begin(), rows.end(), rng);
        auto removed = check(n, rows, protect);
        auto guarded = check(n, rows, protect, true);
        require(!guarded || removed == guarded);
        accepted += removed != 0;
        full += guarded != 0;
    }
    require(full > 1000 && full < accepted);

    // Long chains must neither recurse nor materialize all prefixes.
    constexpr int depth = 1 << 15;
    Clauses chain;
    for (int v = 3; v <= depth; ++v) define(chain, v, {v-1,1});
    chain.push_back({depth,depth+1});
    Budget b(default_work);
    auto result = normalize(depth+1, chain, Projection(depth+2), b);
    require(result && result->n == 3 && result->clauses.size() == 1 && result->clauses[0].size() == 3);
    std::cout << "Checked " << accepted << " OR rewrites and " << full << " full-count rewrites in 6000 trials and one deep chain\n";
}
