// SPDX-License-Identifier: MIT

// Unit test of circuit/affine_proof.cpp: count proofs of random parity systems, read back by a simple checker,
// and the count compared with enumeration.

#include "src/direct_count/circuit/affine_proof.hpp"
#include "src/direct_count/circuit/methods.hpp"

#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <set>
#include <sstream>

using namespace GanakInt::circuit;
namespace {
std::mt19937 rng(20261222);
unsigned cases = 0, rules[128], adds = 0, dropped = 0;
size_t most = 0; // variables in one E

void require(bool ok, const char *why) {
    if (ok) return;
    std::fprintf(stderr, "case %u: %s\n", cases, why);
    std::exit(1);
}

using Vars = std::set<int>;
using Form = std::pair<bool, Vars>; // flip, variables
using Con = std::vector<Form>;

struct Checker {
    std::istringstream in;

    int number() {
        int x = -1;
        require(bool(in >> x) && x >= 0, "number expected");
        return x;
    }
    std::vector<int> list() {
        std::vector<int> r;
        while (int x = number()) r.push_back(x);
        return r;
    }
    Form form() {
        const bool flip = number();
        Form f{flip, {}};
        int last = 0;
        for (int v : list()) {
            require(v > last, "variables of a form are not ascending");
            f.second.insert(last = v);
        }
        return f;
    }

    static bool fails(const Con &c, const std::map<int, bool> &at) {
        for (const auto &[flip, vars] : c) {
            bool value = flip;
            for (int v : vars) {
                require(at.count(v), "variable is not set");
                value ^= at.at(v);
            }
            if (value) return false;
        }
        return true;
    }

    static std::optional<Con> normalized(const Con &c) {
        Con r;
        for (const auto &f : c) {
            if (f.second.empty()) {
                if (f.first) return {};
                continue;
            }
            bool have = false;
            for (const auto &g : r) {
                if (g.second != f.second) continue;
                if (g.first != f.first) return {};
                have = true;
            }
            if (!have) r.push_back(f);
        }
        return r;
    }

    mpz_class tree(const Vars &V, const std::vector<Con> &R) {
        std::string rule;
        in >> rule;
        require(rule.size() == 1, "rule expected");
        ++rules[int(rule[0])];
        switch (rule[0]) {
        case 't':
            require(R.empty(), "t with constraints");
            return mpz_class(1) << V.size();
        case 'f':
            require(std::count(R.begin(), R.end(), Con{}), "f without a false constraint");
            return 0;
        case 'E': {
            std::map<int, int> defs; // variable -> its equation
            while (const int x = number()) {
                const int i = number();
                require(i < int(R.size()) && R[i].size() == 1 && R[i][0].second.count(x), "wrong E");
                require(defs.emplace(x, i).second, "a variable twice in E");
            }
            most = std::max(most, defs.size());
            Vars rest = V;
            std::vector<bool> gone(R.size());
            for (const auto &[x, i] : defs) {
                require(rest.erase(x), "variable is not there");
                require(!gone[i], "an equation twice in E");
                gone[i] = true;
                for (int v : R[i][0].second) require(v == x || !defs.count(v), "an equation of E has two of its variables");
            }
            std::vector<Con> next;
            for (size_t j = 0; j < R.size(); ++j) {
                if (gone[j]) continue;
                Con c = R[j];
                for (auto &[flip, vars] : c)
                    for (const auto &[x, i] : defs) {
                        if (!vars.count(x)) continue;
                        const Form &g = R[i][0];
                        for (int v : g.second)
                            if (!vars.erase(v)) vars.insert(v);
                        flip = !(flip ^ g.first);
                    }
                if (auto d = normalized(c)) next.push_back(*d);
            }
            return tree(rest, next);
        }
        case 's': {
            Form f = form();
            auto next = R;
            next.insert(next.begin(), Con{f});
            const mpz_class a = tree(V, next);
            next[0][0].first = !f.first;
            return a + tree(V, next);
        }
        case 'm': {
            const int i = number();
            require(i < int(R.size()), "wrong m");
            auto rest = R;
            rest.erase(rest.begin() + i);
            const mpz_class a = tree(V, rest);
            std::vector<Con> fail;
            for (const auto &[flip, vars] : R[i]) fail.push_back({{!flip, vars}});
            fail.insert(fail.end(), rest.begin(), rest.end());
            return a - tree(V, fail);
        }
        case 'p': {
            const auto vars = list();
            const Vars first(vars.begin(), vars.end());
            Vars V1, V2;
            for (int v : V) (first.count(v) ? V1 : V2).insert(v);
            std::vector<Con> R1, R2;
            for (const auto &c : R) {
                size_t inside = 0, total = 0;
                for (const auto &f : c)
                    for (int v : f.second) ++total, inside += first.count(v);
                require(!inside || inside == total, "parts share a constraint");
                (inside == total ? R1 : R2).push_back(c);
            }
            const mpz_class a = tree(V1, R1);
            return a * tree(V2, R2);
        }
        default: require(false, "unknown rule");
        }
        return 0;
    }

    mpz_class run(const Formula &f) {
        std::string word;
        in >> word;
        require(word == "count" && number() == 1, "header");
        std::vector<Con> cons{{}};
        for (const auto &cl : f.clauses) {
            auto &c = cons.emplace_back();
            for (int l : cl) c.push_back({l < 0, {var_of(l)}});
        }
        while (in >> word && word == "a") {
            Con c(number());
            for (auto &g : c) g = form();
            const auto scope = list(), hints = list();
            require(scope.size() <= 16 && Vars(scope.begin(), scope.end()).size() == scope.size(), "scope");
            size_t used = 0;
            for (unsigned t = 0; t < 1u << scope.size(); ++t) {
                std::map<int, bool> at;
                for (size_t j = 0; j < scope.size(); ++j) at[scope[j]] = !(t >> (scope.size() - 1 - j) & 1);
                if (!fails(c, at)) continue;
                require(used < hints.size() && hints[used] < int(cons.size()), "hints");
                require(fails(cons[hints[used++]], at), "hint is not false");
            }
            require(used == hints.size(), "too many hints");
            cons.push_back(c);
            ++adds;
        }
        require(word == "k", "k expected");
        const auto keep = list();
        std::set<int> seen(keep.begin(), keep.end());
        const auto kept = seen;
        require(seen.size() == keep.size(), "kept twice");
        std::vector<Con> R;
        for (int i : keep) R.push_back(cons.at(i));
        while (in >> std::ws && in.peek() == 'd') {
            in >> word;
            const int n = number(), m = number();
            require(n <= int(f.clauses.size()) && seen.insert(n).second, "wrong d");
            ++dropped;
            std::map<int, bool> at;
            bool tautology = false;
            for (int l : f.clauses[n - 1]) {
                const auto [it, fresh] = at.emplace(var_of(l), l < 0);
                tautology |= !fresh && it->second != (l < 0);
            }
            if (m)
                require(kept.count(m) && fails(cons[m], at), "the kept constraint is weaker");
            else
                require(tautology, "dropped without a reason");
        }
        for (int i = 1; i <= int(f.clauses.size()); ++i) require(seen.count(i), "clause forgotten");
        Vars V;
        for (int v = 1; v <= int(f.n); ++v) V.insert(v);
        const auto r = tree(V, R);
        require(!(in >> word), "text after the tree");
        return r;
    }
};

void check(const Formula &f) {
    ++cases;
    unsigned models = 0;
    for (unsigned w = 0; w < 1u << f.n; ++w) {
        bool all = true;
        for (const auto &cl : f.clauses) {
            bool any = false;
            for (int l : cl) any |= bool(w >> (var_of(l) - 1) & 1) == (l > 0);
            if (!(all = any)) break;
        }
        models += all;
    }
    Budget budget(100000000);
    std::string detail;
    const auto proof = prove_affine(f, budget, detail);
    require(proof.has_value(), "declined");
    require(proof->count == models, "wrong count");
    require(Checker{std::istringstream(proof->text)}.run(f) == models, "the proof has another count");
    Budget small(1 + rng() % 200);
    prove_affine(f, small, detail);
}

// Clauses that together say: `guard` or the relation over `scope`.
void relation(Clauses &out, const Clause &scope, const Clause &guard, unsigned allowed_parity, unsigned omit) {
    for (unsigned x = 0; x < 1u << scope.size(); ++x) {
        if (unsigned(__builtin_popcount(x) & 1) == allowed_parity || (omit && rng() % omit == 0)) continue;
        Clause cl = guard;
        for (size_t j = 0; j < scope.size(); ++j) cl.push_back(x >> j & 1 ? -scope[j] : scope[j]);
        std::shuffle(cl.begin(), cl.end(), rng);
        out.push_back(cl);
    }
}

Formula random_formula() {
    Formula f{2 + unsigned(rng() % 9), {}};
    auto vars = [&](unsigned k) {
        Clause all(f.n);
        for (unsigned v = 0; v < f.n; ++v) all[v] = int(v) + 1;
        std::shuffle(all.begin(), all.end(), rng);
        all.resize(std::min(k, f.n));
        return all;
    };
    auto clause = [&](unsigned k) {
        auto cl = vars(k);
        for (int &l : cl)
            if (rng() & 1) l = -l;
        return cl;
    };
    for (unsigned i = rng() % 6; i--;) relation(f.clauses, vars(1 + rng() % 5), {}, rng() & 1, rng() % 4 ? 0 : 12);
    if (rng() % 3 == 0) { // a guard that can be cut, or a gate
        auto cl = clause(5);
        const Clause guard(cl.begin(), cl.begin() + 1 + (cl.size() > 3 && rng() % 2));
        Clause scope;
        for (size_t j = guard.size(); j < cl.size() && scope.size() < 2; ++j) scope.push_back(var_of(cl[j]));
        relation(f.clauses, scope, guard, 0, 0);
        relation(f.clauses, scope, guard, 1, rng() % 2 ? 0 : 4);
    }
    if (rng() % 3 == 0) {
        const auto cl = clause(3 + rng() % 2);
        Clause wide{-cl[0]};
        for (size_t j = 1; j < cl.size(); ++j) {
            f.clauses.push_back({cl[0], cl[j]});
            wide.push_back(-cl[j]);
        }
        f.clauses.push_back(wide);
    }
    for (unsigned i = rng() % (rng() % 4 ? 6 : 24); i--;) f.clauses.push_back(clause(1 + rng() % 5));
    if (!f.clauses.empty()) {
        auto some = [&]() -> Clause & { return f.clauses[rng() % f.clauses.size()]; };
        if (rng() % 3 == 0) f.clauses.push_back(Clause(some()));
        if (rng() % 3 == 0) {
            auto &cl = some();
            cl.push_back(cl[rng() % cl.size()]);
        }
        if (rng() % 5 == 0) {
            auto &cl = some();
            cl.push_back(-cl[0]);
        }
        if (rng() % 4 == 0) {
            auto &cl = some();
            for (int i = 0; i < 17; ++i) cl.push_back(cl[rng() % cl.size()]);
        }
    }
    if (rng() % 100 == 0) f.clauses.push_back({});
    std::shuffle(f.clauses.begin(), f.clauses.end(), rng);
    return f;
}
} // namespace

int main(int argc, char **argv) {
    if (argc > 1) rng.seed(unsigned(std::atoi(argv[1])));
    for (const Formula &f : {Formula{3, {}}, Formula{2, {{}}}, Formula{1, {{1}, {-1}}}, Formula{2, {{1, 1}, {-1, 2}}}}) check(f);
    const unsigned total = argc > 2 ? unsigned(std::atoi(argv[2])) : 2000;
    for (unsigned i = 0; i < total; ++i) check(random_formula());
    for (char c : {'t', 'f', 'E', 's', 'm', 'p'}) require(rules[int(c)], "a rule was never used");
    require(most > 1, "no E with several variables");
    std::printf("%u proofs, %u constraints added, %u clauses dropped; t %u f %u E %u s %u m %u p %u\n", cases, adds, dropped,
                rules['t'], rules['f'], rules['E'], rules['s'], rules['m'], rules['p']);
}
