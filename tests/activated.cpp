// SPDX-License-Identifier: MIT
#include "direct_count/finite_domain/activated.hpp"

#include <iostream>
#include <numeric>
#include <random>

namespace {
using namespace GanakInt;
using namespace circuit;
namespace act = finite_domain::activated;

void check(bool ok, const std::string &message) {
    if (!ok) {
        std::cerr << "activated: " << message << '\n';
        std::exit(1);
    }
}

unsigned brute(unsigned n, const Clauses &rows) {
    unsigned models = 0;
    for (unsigned m = 0; m < (1u << n); ++m) {
        bool ok = true;
        for (const auto &row : rows) {
            bool sat = false;
            for (int l : row) sat |= bool(m & (1u << (var_of(l) - 1))) == (l > 0);
            if (!sat) {
                ok = false;
                break;
            }
        }
        models += ok;
    }
    return models;
}

void verify(unsigned n, const Clauses &rows, const mpz_class &expected, bool mandatory = true) {
    for (bool reverse : {false, true}) for (bool compress : {false, true}) {
        std::string info;
        Budget work(100'000'000);
        auto z = act::Transfer(work).count(n, rows, reverse, info, compress);
        check(z ? *z == expected : !mandatory, "count mismatch " + info);
    }
}

void clique(Clauses &rows, const Clause &choices) {
    for (size_t i = 0; i < choices.size(); ++i)
        for (size_t j = 0; j < i; ++j) rows.push_back({-choices[i], -choices[j]});
}

// Distinct terminals must all be reached through different intermediate
// groups. There are exactly as many source groups as terminals. Every
// source must therefore select a different intermediate group, followed
// by an arbitrary bijection to terminals.
void matching(std::vector<std::pair<int, int>> blocks) {
    int m = 0, n = 0;
    for (auto [width, sources] : blocks) m += sources;
    std::vector<Clause> terminal(m);
    Clauses rows;
    mpz_class expected = 1;
    for (auto [width, sources] : blocks) {
        std::vector<Clause> feeds(width);
        for (int i = 0; i < sources; ++i) {
            Clause source;
            for (auto &row : feeds) {
                source.push_back(++n);
                row.push_back(n);
            }
            clique(rows, source);
            expected *= width - i;
        }
        for (const auto &feed : feeds) {
            Clause outputs;
            for (auto &row : terminal) {
                outputs.push_back(++n);
                row.push_back(n);
                rows.push_back(feed);
                rows.back().push_back(-n);
            }
            clique(rows, outputs);
        }
    }
    rows.insert(rows.end(), terminal.begin(), terminal.end());
    for (int i = 1; i <= m; ++i) expected *= i;
    for (bool reverse : {false, true}) {
        std::string info;
        uint64_t used = 0;
        auto attempt = [&](uint64_t quota) {
            return with_budget(quota, info, &used, [&](Budget &work) {
                return act::count(n, rows, work, reverse, info);
            });
        };
        auto z = attempt(3'000'000);
        check(z && *z == expected, "matching " + info);
        check(info.find("interchangeable " + std::to_string(m)) != std::string::npos, "lost symmetry");
        const auto cost = used;
        for (uint64_t cap : {uint64_t(0), cost / 2, cost - 1})
            check(!attempt(cap) && used == cap && info == "work limit", "partial answer on low budget");
        check(attempt(cost) == z, "non-deterministic quota");
    }
    if (m <= 7) verify(n, rows, expected);
}

void declines() {
    auto reject = [](const Clauses &rows, const std::string &reason) {
        Budget work(200000);
        std::string detail = "previous attempt";
        check(!act::count(4, rows, work, false, detail), "expected decline " + reason);
        check(detail == reason, "expected " + reason + ", got " + detail);
    };
    reject({{1, 0, 3}}, "invalid literal");
    reject({{1, 2, 5}}, "invalid literal");
    reject({{2}}, "unit or empty row");
    reject({{1, 2, 3}}, "no binary rows");
    reject({{1, -1}}, "repeated binary variable");
    reject({{-1, -2}, {1, -2}}, "inconsistent binary orientation");
    reject({{-1, -2}, {-1, -3}}, "binary rows not a clique");
    reject({{-1, -2}, {-1, -2}}, "binary rows not a clique");
    reject({{-1, -2}, {-3, -4}, {-1, -3, 2}}, "two triggers in one row");
    reject({{-1, -2}, {-3, -4}, {1, 3, 4}}, "no guards");
    reject({{-1, -2}, {-3, -4}, {-1, 3, 4}, {-3, 1, 2}}, "cycle");
    reject({{-1, -2}, {-3, -4}, {-1, 2, 3}}, "cycle");
}

void pure_demand() {
    // All long-row literals are positive supports. With no existing
    // trigger, choose_guard must flip one singleton to count this input.
    // When 3 is true, (1,2) has three choices and (4,5) has four. When
    // 3 is false, the idle and two active choices give 1 + 2 + 2.
    const Clauses rows{{-1, -2}, {1, 3, 4}, {2, 3, 5}};
    check(brute(5, rows) == 17, "pure-demand fixture");
    verify(5, rows, 17);
}

void singleton_signs() {
    // A negative option can be a trigger, a support shared by two guards,
    // or both in successive layers. Vary signs and numbering independently.
    const Clauses base{{-1, -2}, {-3, -4}, {-5, 1, 2}, {-6, 5, 1}, {-3, 5, 6}, {-4, 6, 1}};
    std::mt19937 rng(1143);
    for (unsigned i = 0; i < 128; ++i) {
        Clause names{0, 1, 2, 3, 4, 5, 6};
        std::shuffle(names.begin() + 1, names.end(), rng);
        for (unsigned v = 1; v <= 6; ++v)
            if (i & (1u << (v-1))) names[v] *= -1;
        auto rows = base;
        for (auto &row : rows) {
            for (int &l : row) l = names[var_of(l)] * (l > 0 ? 1 : -1);
            std::shuffle(row.begin(), row.end(), rng);
        }
        std::shuffle(rows.begin(), rows.end(), rng);
        verify(6, rows, brute(6, rows));
    }
    verify(3, {{-1, -2}, {3, 1, 2}}, 5);
    verify(3, {{-2, -3}, {1, 2, 3}}, 5);
    verify(3, {{-2, -3}, {-1, 2, 3}}, 5);
    const Clauses repeated{{-1, -2}, {-3, -4}, {-3, -5, -5}, {-4, -5, 1}};
    verify(5, repeated, brute(5, repeated));
}

void fuzz() {
    std::mt19937 rng(527003);
    for (unsigned t = 0; t < 1800; ++t) {
        const unsigned groups = 2 + rng() % 3;
        std::vector<Clause> choices(groups);
        int n = 0;
        for (auto &group : choices) {
            const unsigned size = (t < 1200 || !n) ? 2 + rng() % 2 : 1 + rng() % 3;
            for (unsigned i = 0; i < size; ++i) group.push_back(++n);
        }
        Clause names(n);
        std::iota(names.begin(), names.end(), 1);
        std::shuffle(names.begin(), names.end(), rng);
        for (int &v : names) if (rng() % 2) v = -v;
        Clauses rows;
        for (const auto &group : choices) clique(rows, group);
        for (unsigned i = 1; i < groups; ++i) {
            auto pick = [&] { return 1 + int(rng() % (choices[i].front() - 1)); };
            for (int v : choices[i]) {
                unsigned guards = 1 + rng() % 2;
                for (unsigned j = 0; j < guards; ++j) rows.push_back({-v, pick(), pick()});
            }
        }
        unsigned demands = rng() % 6;
        for (unsigned i = 0; i < demands; ++i) {
            Clause row;
            unsigned width = 3 + rng() % 4;
            for (unsigned j = 0; j < width; ++j) row.push_back(1 + rng() % n);
            rows.push_back(row);
        }
        for (auto &row : rows) {
            for (int &l : row) l = names[var_of(l) - 1] * (l > 0 ? 1 : -1);
            std::shuffle(row.begin(), row.end(), rng);
        }
        std::shuffle(rows.begin(), rows.end(), rng);
        verify(n, rows, brute(n, rows));
        auto &row = rows[rng() % rows.size()];
        row[rng() % row.size()] = int(1 + rng() % n) * (rng() % 2 ? 1 : -1);
        verify(n, rows, brute(n, rows), false);
    }
}
} // namespace

int main(int argc, char **argv) {
    if (argc > 1) {
        check(argc == 2 && std::string(argv[1]) == "--pure-demand", "unexpected arguments");
        pure_demand();
        return 0;
    }
    const Clauses simple{{-1, -2}, {-3, 1, 2}};
    verify(104, simple, mpz_class(5) << 101);
    verify(3, {{-1, -2}, {-3, 1, 2}, {1, 1, 1}, {2, 2, 2}}, 0);
    // Duplicate hits, overlapping supports, unequal sink multiplicities.
    Clauses mixed{{-1, -2}, {-3, -4}, {-3, -5}, {-4, -5}, {-3, 1, 2},
                  {-4, 1, 2}, {-5, 1, 2}, {3, 4, 4}, {5, 5, 5}, {2, 3, 4}};
    verify(5, mixed, brute(5, mixed));
    Clauses uneven{{-1, -2}, {-3, -4}, {-5, -6}, {-5, -7}, {-6, -7}, {3, 5, 6}, {4, 7, 7}};
    for (int v = 3; v <= 7; ++v) uneven.push_back({-v, 1, 2});
    verify(7, uneven, brute(7, uneven));
    for (Clause extra : Clauses{{}, {3}, {1, -2}, {-1, -2}, {-1, -3}, {-1, 3, 3}, {1, 0, 3},
                                {2, 3, 4}, {-1, -2, 3}, {-3, 1, 3}}) {
        Clauses bad = simple;
        bad.push_back(extra);
        Budget work(50000);
        std::string info;
        check(!act::count(3, bad, work, false, info), "unsupported input accepted");
    }
    Clauses boundary = simple;
    for (int v = 4; v <= 66; ++v) boundary.push_back({v, v, v});
    verify(66, boundary, 5);
    boundary.push_back({67, 67, 67});
    Budget work(200000);
    std::string info;
    check(!act::count(67, boundary, work, false, info) && info == "over 64 disjunctions",
          "accepted a 65th support or gave the wrong reason");
    declines();
    singleton_signs();
    matching({{4, 3}, {5, 2}});
    matching({{7, 6}, {7, 5}});
    fuzz();
}
