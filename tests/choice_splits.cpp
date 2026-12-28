// SPDX-License-Identifier: MIT
#include "src/direct_count/control/choices.hpp"
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>

namespace {
using namespace GanakInt;
using namespace GanakInt::circuit;
using namespace GanakInt::priced;
constexpr int n = 14;

mpq_class brute(const Clauses &cs, const Prices *p) {
    mpq_class z = 0;
    for (unsigned m = 0; m < 1u << n; ++m) {
        auto bit = [&](int v) { return (m >> (v - 1)) & 1u; };
        auto sat = [&](int x) { return bit(var_of(x)) == (x > 0); };
        if (std::all_of(cs.begin(), cs.end(),
                        [&](const Clause &c) { return std::any_of(c.begin(), c.end(), sat); })) {
            mpq_class mass = 1;
            if (p)
                for (int v = 1; v <= n; ++v)
                    mass *= (*p)[v][bit(v)].real;
            z += mass;
        }
    }
    return z;
}
// A chain of two switchable copies. Each choice can negate the wire.
// One extra output has both directions of an AND. A unit, if present,
// demands a specific value at the end of the chain.
void layers(std::mt19937 &rng) {
    unsigned hits[2]{};
    for (unsigned t = 0; t < 120; ++t) {
        Clause name(n);
        std::iota(name.begin(), name.end(), 1);
        std::shuffle(name.begin(), name.end(), rng);
        Clauses cs;
        for (int k : {0, 5}) {
            const int a = name[10 + k / 5], b = name[11 + k / 5];
            Clause any;
            for (int j = k; j < k + 5; ++j) {
                int y = rng() % 2 ? b : -b;
                int s = name[j];
                any.push_back(s);
                for (int l = k; l < j; ++l)
                    cs.push_back({-s, -name[l]});
                cs.push_back({-s, -a, y});
                cs.push_back({-s, a, -y});
            }
            cs.push_back(any);
            cs.back().insert(cs.back().end(), {-a, b});
            cs.push_back(any);
            cs.back().insert(cs.back().end(), {a, -b});
        }
        int h = name[13], x = name[10], s = name[0];
        if (t % 5 != 0) cs.insert(cs.end(), {{-s, -x, h}, {-h, x}, {-h, s}});
        if (t % 4 >= 2) cs.push_back({rng() % 2 ? name[12] : -name[12]});
        if (t % 6 == 1) cs.pop_back();
        if (t % 6 == 3) cs.push_back({-name[0], name[10], name[11]});
        if (t % 6 == 5) cs.push_back({-name[11], -name[9]});
        for (auto &row : cs)
            std::shuffle(row.begin(), row.end(), rng);
        std::shuffle(cs.begin(), cs.end(), rng);
        Prices prices(n + 1);
        for (auto &pair : prices)
            for (auto &p : pair) {
                p.real = mpq_class(1 + rng() % 5, 1 + rng() % 5);
                p.real.canonicalize();
            }
        auto p = t % 2 ? &prices : nullptr;
        Budget work(10'000'000);
        std::string info;
        auto z = control::choices(n, cs, p, work, info);
        if (z && *z != brute(cs, p)) throw std::runtime_error("layer count mismatch");
        if (z && info.find("verified layers") != std::string::npos) ++hits[t % 2];
    }
    std::cout << hits[0] << " integer and " << hits[1] << " rational layer checks\n";
    if (std::min(hits[0], hits[1]) < 10) throw std::runtime_error("missing layer checks");
}

// Three layers, two wires and one entirely free variable. All six
// choices in each layer (including no action) are legal. Compute the
// answer independently by simulating each action on every initial word.
void crossed_wires() {
    constexpr int vars = 24;
    Prices prices(vars + 1);
    for (int v = 1; v <= vars; ++v)
        for (int b : {0, 1}) {
            auto &p = prices[v][b].real;
            p = mpq_class(2 * v + b + 1, 3 * v + 5);
            p.canonicalize();
        }
    Clauses cs;
    for (int j = 0; j < 3; ++j) {
        const int base = 5 * j;
        for (int x = 1; x <= 5; ++x)
            for (int y = 1; y < x; ++y)
                cs.push_back({-base - x, -base - y});
        for (int action = 0; action <= 5; ++action) {
            Clause guard;
            if (action) guard.push_back(-base - action);
            else for (int x = 1; x <= 5; ++x)
                guard.push_back(base + x);
            for (int bit : {0, 1}) {
                int a = 16 + 2 * j + (bit ^ (action & 1));
                int b = 18 + 2 * j + bit;
                if (action & (2 << bit)) b = -b;
                for (int sign : {-1, 1}) {
                    cs.push_back(guard);
                    cs.back().insert(cs.back().end(), {-sign * a, sign * b});
                }
            }
        }
    }
    cs.push_back({23});
    mpq_class expected = 0;
    for (int m = 0; m < 216; ++m)
        for (int start = 0; start < 8; ++start) {
            bool value[vars + 1]{};
            value[16] = start & 1;
            value[17] = start & 2;
            value[24] = start & 4;
            int k = m;
            for (int j = 0; j < 3; ++j, k /= 6) {
                int action = k % 6;
                if (action) value[5 * j + action] = true;
                int a = 16 + 2 * j;
                bool x = value[a], y = value[a + 1];
                if (action & 1) std::swap(x, y);
                value[a + 2] = x != bool(action & 2);
                value[a + 3] = y != bool(action & 4);
            }
            if (!value[23]) continue;
            mpq_class w = 1;
            for (int v = 1; v <= vars; ++v)
                w *= prices[v][value[v]].real;
            expected += w;
        }
    std::string info;
    Budget work(10'000'000);
    auto z = control::choices(vars, cs, &prices, work, info);
    if (!z || *z != expected || info.find("verified layers") == std::string::npos)
        throw std::runtime_error("crossed wires or independent price mismatch");
    Budget short_run(work.used() - 1);
    if (control::choices(vars, cs, &prices, short_run, info))
        throw std::runtime_error("accepted a partial layer count");
    cs.push_back({-23});
    Budget contradictory(10'000'000);
    auto empty = control::choices(vars, cs, &prices, contradictory, info);
    if (!empty || *empty != 0) throw std::runtime_error("conflicting output requirements");
}

void price_limit() {
    constexpr int vars = 180;
    Clauses cs;
    for (int base : {0, 21})
        for (int x = 1; x <= 21; ++x)
            for (int y = 1; y < x; ++y)
                cs.push_back({-base - x, -base - y});
    for (int v = 43; v <= vars; ++v)
        cs.push_back({v});
    Prices prices(vars + 1);
    for (auto &pair : prices)
        for (auto &p : pair)
            p.real = mpq_class("4611686018427387903/4611686018427387904");
    std::string info;
    Budget work(10'000'000);
    if (control::choices(vars, cs, &prices, work, info) || info.find("price volume") == std::string::npos)
        throw std::runtime_error("unbounded price volume");
}
} // namespace

int main() {
    std::mt19937 rng(982137);
    layers(rng);
    crossed_wires();
    price_limit();
    unsigned hits[2]{}, limited = 0;
    for (int t = 0; t < 300; ++t) {
        Clauses cs;
        Clause names(n);
        std::iota(names.begin(), names.end(), 1);
        std::shuffle(names.begin(), names.end(), rng);
        for (auto &v : names)
            if (rng() % 2) v = -v;
        // Two groups. Their all-false alternatives remain legal except
        // where required by another clause. Leave one free bit.
        for (int k : {0, 5}) {
            for (int i = k; i < k + 5; ++i)
                for (int j = k; j < i; ++j)
                    cs.push_back({-names[i], -names[j]});
            if (t % 3 == 1) cs.emplace_back(names.begin() + k, names.begin() + k + 5);
        }
        if (t % 7 == 0) cs.erase(cs.begin());
        if (t % 11 == 0) cs.push_back({names[3]});
        if (t % 17 == 0) cs.push_back({-names[0], -names[0], names[0]});
        int extra = rng() % 12;
        for (int i = 0; i < extra; ++i) {
            Clause row(2 + rng() % 3);
            for (auto &x : row)
                x = names[rng() % (n - 1)] * (rng() % 2 ? 1 : -1);
            cs.push_back(std::move(row));
        }
        std::shuffle(cs.begin(), cs.end(), rng);
        for (auto &row : cs)
            std::shuffle(row.begin(), row.end(), rng);
        Prices prices(n + 1);
        for (auto &p : prices)
            for (auto &w : p) {
                w.real = mpq_class(1 + rng() % 8, 1 + rng() % 8);
                w.real.canonicalize();
            }
        auto *p = t % 2 ? &prices : nullptr;
        std::string info;
        Budget work(8'000'000);
        auto z = control::choices(n, cs, p, work, info);
        if (!z) continue;
        ++hits[t % 2];
        if (*z != brute(cs, p)) throw std::runtime_error("choice split count mismatch");
        Budget tiny(rng() % work.used());
        auto small = control::choices(n, cs, p, tiny, info);
        if (small && *small != *z) throw std::runtime_error("partial choice sum");
        limited += !small;
        if (p) {
            prices[1][0].real = 0;
            Budget check(8'000'000);
            if (control::choices(n, cs, p, check, info)) throw std::runtime_error("accepted zero price");
        }
    }
    if (std::min(hits[0], hits[1]) < 90 || limited < 150) throw std::runtime_error("insufficient coverage");
    std::cout << hits[0] << " integer and " << hits[1] << " rational comparisons, " << limited
              << " budget declines\n";
}
