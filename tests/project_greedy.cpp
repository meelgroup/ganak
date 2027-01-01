// SPDX-License-Identifier: MIT
// Run with --proof < formula.cnf > preferences.txt and verify via
// python3 scripts/check_project_greedy.py formula.cnf preferences.txt
#include "../src/direct_count/project/greedy.hpp"
#include <iostream>
#include <random>
#include <set>
#include <sstream>

namespace {
using namespace GanakInt::project_greedy;

int emit() {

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
    Stats stats;
    Clauses certificate;
    auto result = count(f.n, f.clauses, visible, budget, stats, &certificate);
    std::cerr << "work " << budget.used() << " witnesses " << stats.witnesses << '\n';
    if (!result) return 1;
    std::cerr << *result << '\n';
    for (const auto &row : certificate) {
        for (int l : row) std::cout << l << ' ';
        std::cout << "0\n";
    }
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

// --unicert: the witnesses that the route leaves. Each way to set the shown variables has one that makes all clauses true
bool covers(const Formula &f, const Projection &visible, const GanakInt::WitnessRecord &record) {
    std::vector<unsigned> shown;
    for (unsigned v = 1; v <= f.n; ++v)
        if (visible[v]) shown.push_back(v);
    size_t top = record.inputs.size();
    for (const auto &[var, inputs] : record.gates) top = std::max<size_t>(top, var + 1);
    for (unsigned x = 0; x < (1U << shown.size()); ++x) {
        std::vector<char> is(f.n + 1), known(top), on(top);
        for (size_t i = 0; i < shown.size(); ++i) is[shown[i]] = x >> i & 1;
        known[1] = on[1] = 1;
        auto at = [&](int l) {
            if (!known.at(var_of(l))) throw 1;
            return bool(on[var_of(l)]) == (l > 0);
        };
        for (size_t v = 2; v < record.inputs.size(); ++v)
            if (int l = record.inputs[v]) {
                if (!visible[var_of(l)]) return false;
                known[v] = 1;
                on[v] = bool(is[var_of(l)]) == (l > 0);
            }
        for (const auto &[var, inputs] : record.gates) {
            if (known.at(var)) return false;
            known[var] = on[var] = 1;
            for (int l : inputs) on[var] = on[var] && at(l);
        }
        bool some = false;
        for (const auto &value : record.values) {
            for (unsigned v = 1; v <= f.n; ++v)
                // A variable that is in no clause has no value
                if (!visible[v]) is[v] = v < value.size() && value[v] ? at(value[v]) : false;
            bool all = true;
            for (const Clause &c : f.clauses) {
                bool sat = false;
                for (int l : c) sat |= bool(is[var_of(l)]) == (l > 0);
                all = all && sat;
            }
            some = some || all;
        }
        if (!some) return false;
    }
    return true;
}

int fuzz() {
    std::mt19937 rng(55433);
    unsigned accepted = 0;
    for (unsigned i = 0; i < 2000; ++i) {
        Formula f{8, {{-1, -2, 4}, {1, -4}, {2, -4}}};
        Projection visible(9);
        visible[1] = visible[2] = visible[3] = 1;
        auto num = rng() % 21;
        while (num--) {
            Clause c;
            auto size = 1 + rng() % 5;
            for (unsigned k = 0; k < size; ++k) {
                int v = 1 + rng() % 8;
                if (std::none_of(c.begin(), c.end(), [&](int l) { return var_of(l) == v; }))
                    c.push_back(rng() % 2 ? v : -v);
            }
            f.clauses.push_back(c);
        }
        Budget b(1U << 20);
        Stats stats;
        GanakInt::WitnessRecord record;
        auto result = count(f.n, f.clauses, visible, b, stats, nullptr, &record);
        if (!result) continue;
        ++accepted;
        if (*result != brute(f, visible)) return 1;
        try {
            if (!covers(f, visible, record)) return 1;
        } catch (...) {
            return 1;
        }
    }
    std::cout << accepted << " exact returns in 2000 tests\n";
    return !accepted;
}
} // namespace

int main(int argc, char **argv) {
    if (argc == 1) return fuzz();
    if (argc == 2 && std::string(argv[1]) == "--proof") return emit();
    return 1;
}
