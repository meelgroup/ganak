// SPDX-License-Identifier: MIT
// Build with C++20 and the same CaDiCaL headers, namespace and library
// as ganak-bin. No arguments runs the fuzzer. To emit a certificate:
// ./project-cover-test --proof < input.cnf > cubes.txt
// python3 scripts/check_project_cover.py input.cnf cubes.txt
// ./project_cover --horn-proof < input.cnf > rules.txt
// python3 scripts/check_project_horn.py input.cnf rules.txt
#include "../src/direct_count/project/cover.hpp"
#include "../src/direct_count/project/horn.hpp"
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>

namespace {
using namespace GanakInt::project_cover;

struct Printer : Proof {
    void witness(const Clause &cube, const Clause &vars, Mask pos) override {
        for (int l : cube) std::cout << l << ' ';
        std::cout << "0 ";
        for (unsigned i = 0; i < vars.size(); ++i)
            std::cout << ((pos >> i) & 1 ? vars[i] : -vars[i]) << ' ';
        std::cout << "0\n";
    }
};

int emit(bool horn) {
    Formula f;
    Projection visible;
    std::string line;
    while (std::getline(std::cin, line)) {
        std::istringstream s(line);
        std::string t;
        if (!(s >> t)) continue;
        if (t == "p") {
            if (!(s >> t >> f.n) || t != "cnf" || f.n > 200000) return 1;
            visible.resize(f.n + 1);
        } else if (t == "c") {
            if (!(s >> t) || t != "p" || !(s >> t) || t != "show") continue;
            unsigned n;
            while (s >> n && n) visible.at(n) = 1;
        } else {
            Clause c;
            std::istringstream row(line);
            int l;
            while (row >> l && l) {
                if (l > int(f.n) || l < -int(f.n)) return 1;
                c.push_back(l);
            }
            f.clauses.push_back(c);
        }
    }
    Budget budget(GanakInt::project_sat::attempt_limit(visible));
    if (horn) {
        GanakInt::project_horn::Stats stats;
        Clauses proof;
        auto answer = GanakInt::project_horn::count(f.n, f.clauses, visible, budget, stats, &proof);
        if (!answer) return 1;
        for (const Clause &row : proof) {
            for (int l : row) std::cout << l << ' ';
            std::cout << "0\n";
        }
        std::cerr << *answer << " work " << budget.used() << " witnesses " << stats.witnesses << '\n';
        return 0;
    }
    Printer cert;
    Stats stats;
    auto answer = count(f.n, f.clauses, visible, budget, stats, &cert);
    if (!answer) return 1;
    std::cerr << *answer << " work " << budget.used() << " nodes " << stats.nodes
              << " witnesses " << stats.witnesses << " queries " << stats.queries << '\n';
    return 0;
}

size_t brute(const Formula &f, const Projection &visible) {
    std::set<unsigned> seen;
    unsigned mask = 0;
    for (unsigned v = 1; v <= f.n; ++v)
        if (visible[v]) mask |= 1U << v;
    for (unsigned x = 0; x < (2U << f.n); x += 2) {
        bool ok = true;
        for (const Clause &c : f.clauses) {
            bool sat = false;
            for (int l : c) sat |= bool(x & (1U << var_of(l))) == (l > 0);
            if (!sat) {
                ok = false;
                break;
            }
        }
        if (ok) seen.insert(x & mask);
    }
    return seen.size();
}

int fuzz_horn() {
    std::mt19937 rng(1735);
    unsigned accepted = 0, trials = 0;
    for (unsigned i = 0; i < 1000; ++i) {
        Formula f{8, {{-8}, {-5, -6, -7, 8}}};
        auto sign = [&]() { return rng() % 2 ? 1 : -1; };
        for (int j = 5; j <= 7; ++j) {
            int v = sign() * int(1 + rng() % 2);
            int h = sign() * int(3 + rng() % 2);
            f.clauses.push_back({j, v});
            f.clauses.push_back({j, h, sign() * int(1 + rng() % 2)});
        }
        Clause rename(f.n + 1);
        std::iota(rename.begin(), rename.end(), 0);
        std::shuffle(rename.begin() + 1, rename.end(), rng);
        Projection visible(f.n + 1);
        visible[rename[1]] = visible[rename[2]] = 1;
        for (int &v : rename) v *= sign();
        for (auto &row : f.clauses) {
            for (int &l : row) l = rename[var_of(l)] * (l > 0 ? 1 : -1);
            std::shuffle(row.begin(), row.end(), rng);
        }
        std::shuffle(f.clauses.begin(), f.clauses.end(), rng);
        for (unsigned j = 0; j < 4; ++j) {
            Budget budget(default_work_limit);
            GanakInt::project_horn::Stats stats;
            auto got = GanakInt::project_horn::count(f.n, f.clauses, visible, budget, stats);
            ++trials;
            if (got) {
                if (*got != brute(f, visible)) return 1;
                ++accepted;
            }
            Clause &row = f.clauses[rng() % f.clauses.size()];
            row[rng() % row.size()] = sign() * int(1 + rng() % f.n);
        }
    }
    std::cout << accepted << " exact rule closures in " << trials << " tests\n";
    return accepted ? 0 : 1;
}

// Exercise incremental seed updates even where the small-CNF fuzz test
// below can afford a complete DFS. Check every emitted witness on
// every visible assignment by evaluating the original, unpacked rows.
int fuzz_seeds() {
    std::mt19937_64 rng(197);
    unsigned checked = 0;
    for (unsigned trial = 0; trial < 500; ++trial) {
        auto sign = [&]() { return rng() % 2 ? 1 : -1; };
        Branch branch;
        for (int v = 4; v <= 11; ++v) {
            for (int x : {v, -v}) {
                int g = rng() % 4 ? sign() * int(1 + rng() % 3) : 0;
                branch.push_back({g, {x, sign() * int(4 + rng() % 8)}});
            }
        }
        Budget budget(4096);
        Search search(11, branch, budget);
        bool failed = false;
        auto emit = [&](const Clause &cube, const Clause &vars, Mask pos) {
            for (unsigned visible = 0; visible < 8; ++visible) {
                unsigned values = visible << 1;
                for (unsigned i = 0; i < vars.size(); ++i)
                    if ((pos >> i) & 1) values |= 1U << vars[i];
                auto holds = [&](int l) { return bool(values & (1U << var_of(l))) == (l > 0); };
                if (!std::all_of(cube.begin(), cube.end(), holds)) continue;
                for (const auto &row : branch)
                    if (!(row.guard && holds(row.guard)) &&
                        !std::any_of(row.body.begin(), row.body.end(), holds)) failed = true;
                ++checked;
            }
        };
        search.seed(rng, emit, 1024);
        if (failed || search.nodes) return 1;
    }
    std::cout << checked << " covered points checked in 500 local searches\n";
    return !checked;
}

int fuzz() {
    std::mt19937 rng(2497);
    unsigned accepted = 0, trials = 0;
    for (unsigned i = 0; i < 1000; ++i) {
        Formula f{4, {}};
        auto sign = [&]() { return rng() % 2 ? 1 : -1; };
        auto gate = [&](Clause args) {
            int l = int(++f.n) * sign();
            for (int a : args) f.clauses.push_back({l, -a});
            args.push_back(-l);
            f.clauses.push_back(args);
            return l;
        };
        Clause terms;
        for (unsigned b = 0; b < 2; ++b) {
            Clause neg;
            for (unsigned j = 0; j < 2; ++j) {
                int g = sign() * int(1 + rng() % 2);
                int h = sign() * int(3 + rng() % 2);
                neg.push_back(-gate({g, h}));
            }
            terms.push_back(-gate(neg));
        }
        f.clauses.push_back({gate(terms)});
        Clause rename(f.n + 1);
        std::iota(rename.begin(), rename.end(), 0);
        std::shuffle(rename.begin() + 1, rename.end(), rng);
        Projection visible(f.n + 1);
        visible[rename[1]] = visible[rename[2]] = 1;
        for (int &v : rename) v *= sign();
        for (auto &row : f.clauses) {
            for (int &l : row) l = rename[var_of(l)] * (l > 0 ? 1 : -1);
            std::shuffle(row.begin(), row.end(), rng);
        }
        std::shuffle(f.clauses.begin(), f.clauses.end(), rng);
        for (unsigned j = 0; j < 3; ++j) {
            Budget budget(default_work_limit);
            Stats stats;
            auto got = count(f.n, f.clauses, visible, budget, stats);
            ++trials;
            if (got) {
                if (*got != brute(f, visible)) return 1;
                ++accepted;
            }
            Clause &row = f.clauses[rng() % f.clauses.size()];
            row[rng() % row.size()] = sign() * int(1 + rng() % f.n);
        }
    }
    std::cout << accepted << " exact returns in " << trials << " tests\n";
    return accepted ? 0 : 1;
}
} // namespace

int main(int argc, char **argv) {
    if (argc == 1) {
        CaDiCaL::Solver solver;
        using GanakInt::circuit::Budget;
        using GanakInt::project_sat::limits;
        using GanakInt::project_sat::attempt_limit;
        using GanakInt::project_sat::max_witnesses;
        if (attempt_limit(GanakInt::circuit::Projection{}) || attempt_limit({0, 1, 1})) return 1;
        if (attempt_limit({0, 0, 1, 0}) != 2 * max_witnesses) return 1;
        if (attempt_limit(GanakInt::circuit::Projection(1025)) != (1U << 27)) return 1;
        if (limits(solver, Budget(0), 10, 10)) return 1;
        if (!limits(solver, Budget(UINT64_MAX), 10, 10)) return 1;
        return fuzz_horn() || fuzz_seeds() || fuzz();
    }
    if (argc == 2 && std::string(argv[1]) == "--proof") return emit(false);
    if (argc == 2 && std::string(argv[1]) == "--horn-proof") return emit(true);
    return 1;
}
