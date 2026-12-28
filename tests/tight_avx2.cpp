// SPDX-License-Identifier: MIT
#include "src/direct_count/finite_domain/tight_search.hpp"

#include <iostream>
#include <random>
#include <stdexcept>

namespace {
using namespace GanakInt::finite_domain;

struct Trace {
    Result count;
    Word decisions, conflicts, work;
    bool operator==(const Trace &) const = default;
};

Trace run(const Problem &p, Word limit, bool allow_avx2) {
    Budget work(limit);
    TightSearch search(p, work);
    Result count;
    try {
        count = search.run(p, allow_avx2);
    } catch (const GanakInt::circuit::OutOfBudget &) {
    }
    return {count, search.decisions, search.conflicts, work.used()};
}

// A chain forces a shared label. This exercises all lanes, including
// the most significant bits in both the domain and neighbour masks.
Problem chain(int n) {
    Problem p;
    p.init(n);
    for (int u = 0; u < n; ++u) {
        p.domain[u] = UINT32_MAX;
        if (u)
            for (int a = 0; a < 32; ++a)
                p.exclude(u, bit(a), u - 1, UINT32_MAX ^ bit(a));
    }
    return p;
}

// Two equal-degree centers. A short neighbor favors the second one
// until it is propagated, including when that neighbor occupies lane 63.
void narrow_neighbor() {
    Problem p;
    p.init(64);
    TightSearch::State state{};
    for (int u : {0, 1, 2, 3, 4, 63})
        state[u] = p.domain[u] = low(u == 63 ? 6 : 12);
    p.exclude(0, bit(0), 2, bit(0));
    p.exclude(0, bit(0), 3, bit(0));
    p.exclude(1, bit(0), 4, bit(0));
    p.exclude(1, bit(0), 63, bit(0));
    Budget work(100000);
    TightSearch search(p, work);
    Word active = low(5) | bit(63), next;
    if (search.choose(state, active, 0, next) != 0 || next != bit(63))
        throw std::runtime_error("wrong narrow neighborhood");
    if (search.choose(state, active, bit(63), next) != 1)
        throw std::runtime_error("short neighbor did not break the tie");
    if (search.choose(state, low(5), bit(63), next) != 0 || next)
        throw std::runtime_error("inactive neighbor affected the order");
}

// Independent fixed-order enumeration. Inspect each original edge only
// when both endpoints have been assigned. No propagation or scoring.
Word enumerate(const Problem &p, Domains &assignment, int u = 0) {
    if (u == p.n) return 1;
    Word total = 0;
    for (Word labels = p.domain[u]; labels;) {
        const int a = take(labels);
        bool valid = true;
        for (int v : p.adj[u])
            if (v < u && (p.row[u][v][a] & assignment.at(v))) {
                valid = false;
                break;
            }
        if (valid) {
            assignment[u] = bit(a);
            total += enumerate(p, assignment, u + 1);
        }
    }
    return total;
}

void compare(const Problem &p, bool equality) {
    const auto exact = run(p, 10000000, false);
    if (!exact.count || (equality && *exact.count != 32))
        throw std::runtime_error("unexpected scalar result");
    if (p.n <= 7 && !equality) {
        Domains assignment{};
        if (*exact.count != enumerate(p, assignment))
            throw std::runtime_error("tight search differs from enumeration");
    }
    if (exact != run(p, exact.work, true))
        throw std::runtime_error("tight search result, decisions, conflicts or work differs");
    const auto short_run = run(p, exact.work / 2, false);
    if (short_run.count || short_run != run(p, exact.work / 2, true))
        throw std::runtime_error("tight search work exhaustion differs");
}
} // namespace

int main() {
    narrow_neighbor();
    std::mt19937 rng(123457);
    for (int n : {4, 7, 8, 9, 15, 16, 17, 31, 32, 33, 56, 63, 64}) {
        compare(chain(n), true);
        for (int trial = 0; trial < 12; ++trial) {
            Problem p;
            p.init(n);
            for (int u = 0; u < n; ++u) {
                p.domain[u] = low(8 + rng() % 6) | bit(31);
                for (int v = 0; v < u; ++v) {
                    if (u != v + 1 && rng() % 5 == 0) continue;
                    for (Word z = p.domain[u]; z;) {
                        const int a = take(z);
                        Word ban = rng() & p.domain[v];
                        if (a == 31 && trial % 2) ban &= ~bit(31);
                        p.exclude(u, bit(a), v, ban);
                    }
                }
            }
            compare(p, false);
        }
    }
    std::cout << "Tight search scalar vs "
              << (TightSearch::avx2_available() ? "AVX2" : "fallback") << " passed\n";
}
