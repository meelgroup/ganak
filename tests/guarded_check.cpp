#include "moments.hpp"
#include "cuts.hpp"
#include "greedy.hpp"
#include <random>
#include <iomanip>
#include <numeric>
using namespace GanakInt::guarded;
using namespace GanakInt::guarded::generic;
using Z = mpz_class;
static std::mt19937_64 rng(7459);
unsigned R(unsigned n) { return rng() % n; }
int sign() { return R(2) ? -1 : 1; }
void require(bool ok, const char *why) {
    if (!ok)
        throw std::runtime_error(why);
}
// Independent local truth-vector OR-convolution, not inclusion/exclusion.
Z truth(const System &sys) {
    auto N = 1u << sys.rows;
    std::vector<Z> dp(N);
    dp[0] = sys.independent;
    for (auto &[h, k] : sys.types) {
        std::vector<Z> choices(N);
        for (auto [s, w] : h) {
            auto t = s;
            while (true) {
                choices[unsigned(t)] += as_mpz(w);
                if (t == 0)
                    break;
                t = (t - 1) & s;
            }
        }
        for (unsigned copy = 0; copy < k; copy++) {
            std::vector<Z> next(N);
            for (unsigned a = 0; a < N; ++a)
                for (unsigned b = 0; b < N; ++b)
                    next[a | b] += dp[a] * choices[b];
            dp.swap(next);
        }
    }
    return dp.back();
}
U brute(const CNF &cnf) {
    U total = 0;
    require(cnf.n < 25, "oracle too large");
    for (unsigned a = 0; a < (1u << cnf.n); a++) {
        bool ok = true;
        for (auto &c : cnf.cls) {
            bool sat = false;
            for (int v : c)
                sat |= bool((a >> (std::abs(v) - 1)) & 1) == (v > 0);
            if (!sat) {
                ok = false;
                break;
            }
        }
        total += ok;
    }
    return total;
}
void permute(CNF &cnf) {
    std::vector<int> p(cnf.n);
    for (unsigned i = 0; i < cnf.n; i++)
        p[i] = sign() * int(i + 1);
    std::shuffle(p.begin(), p.end(), rng);
    std::shuffle(cnf.cls.begin(), cnf.cls.end(), rng);
    for (auto &c : cnf.cls) {
        std::shuffle(c.begin(), c.end(), rng);
        for (auto &v : c)
            v = (v > 0 ? 1 : -1) * p[std::abs(v) - 1];
    }
}
int main() {
    Clock timer{.limit = 600};
    std::cerr.setstate(std::ios_base::failbit);
    unsigned n_cut = 0, n_cut_mixed = 0, n_cut_nontrivial = 0, n_cut_components = 0;
    unsigned nh = 0, ns = 0, nmix = 0, ng = 0, nhet = 0, ngperm = 0, na = 0, decl = 0, mode = 0;
    for (unsigned trial = 0; trial < 800; ++trial) {
        System sys;
        sys.rows = 2 + R(6);
        sys.independent = 1 + R(5);
        unsigned types = 1 + R(3);
        for (unsigned j = 0; j < types; j++) {
            Hist h;
            for (unsigned t = 0; t < 3 + R(5); ++t)
                h[R(1u << sys.rows)] += 1 + R(9);
            ++sys.types[h];
            if (R(2))
                ++sys.types[h];
        }
        auto expected = truth(sys);
        require(mixed::solve(sys, timer) == expected, "mixed local support mismatch");
        ++nh;
        if (sys.types.size() > 1)
            ++nmix;
    }
    for (unsigned trial = 0; trial < 900; ++trial) {
        unsigned r = 3 + R(5), k = 2 + R(6);
        Hist h;
        h[0] = 1 + R(3);
        for (unsigned j = 0; j < r; j++)
            h[1u << j] = 1 + R(4);
        for (unsigned j = 0; j < 5; ++j) {
            unsigned s = R(1u << r);
            if (s & 1)
                s &= ~2u;
            h[s] += 1 + R(6);
        }
        Input in{k, r, h};
        System sys;
        sys.rows = r;
        sys.types[h] = k;
        auto expected = truth(sys);
        split::Counter alg(timer, false);
        require(alg.run(in) == expected && mixed::solve(sys, timer) == expected, "pivot or moment mismatch");
        ++ns;
    }
    for (unsigned trial = 0; trial < 700; trial++) {
        unsigned k = 2 + R(2), r = 1 + R(3);
        CNF cnf{};
        std::vector<Clause> bridges(r);
        for (unsigned block = 0; block < k; block++) {
            int a = ++cnf.n, b = ++cnf.n;
            cnf.cls.push_back({a, b});
            cnf.cls.push_back({-a, -b});
            if (R(2))
                cnf.cls.push_back({sign() * a, sign() * b});
            for (unsigned j = 0; j < r; j++) {
                if (j && block && R(4) == 0)
                    continue;
                int s = ++cnf.n;
                bridges[j].push_back(s);
                cnf.cls.push_back({-s, sign() * a, sign() * b});
                cnf.cls.push_back({-s, sign() * a});
            }
        }
        if (R(2))
            ++cnf.n;
        for (auto &c : bridges)
            cnf.cls.push_back(c);
        // Some generated local clauses also look like bridges. Signed incidence
        // reconstruction must either verify them completely or decline.
        U expected = brute(cnf);
        for (int pass = 0; pass < 2; pass++) {
            if (pass)
                permute(cnf);
            try {
                auto layout = extract(cnf);
                auto sys = decode(layout, timer);
                greedy::Counter greedy(timer);
                require(greedy.run(layout) == as_mpz(expected), "greedy brute mismatch");
                require(mixed::solve(sys, timer) == as_mpz(expected), "CNF brute mismatch");
                if (pass)
                    ++ngperm;
                else
                    ++ng;
                if (!pass && sys.types.size() > 1)
                    ++nhet;
            } catch (const Unsupported &) {
                ++decl;
            }
        }
    }
    // Random arbitrary CNFs may be accepted in a different decomposition.
    // Any accepted answer must still match full assignment enumeration.
    for (unsigned trial = 0; trial < 1500; ++trial) {
        CNF c{};
        c.n = 2 + R(8);
        for (unsigned j = 0; j < 4 + R(13); j++) {
            Clause cl;
            for (unsigned l = 0; l < 1 + R(4); l++)
                cl.push_back(sign() * int(1 + R(c.n)));
            c.cls.push_back(cl);
        }
        try {
            auto layout = extract(c, R(3));
            auto sys = decode(layout, timer);
            greedy::Counter greedy(timer);
            require(greedy.run(layout) == as_mpz(brute(c)), "unstructured greedy mismatch");
            auto got = mixed::solve(sys, timer);
            require(got == as_mpz(brute(c)), "unstructured brute mismatch");
            ++na;
        } catch (const Unsupported &) {
            ++decl;
        }
    }
    // Random arbitrary clause partitions. Each admitted mask table uses
    // forced coverage, checked independently by counting all assignments.
    for (unsigned trial = 0; trial < 1200; trial++) {
        CNF c{};
        c.n = 2 + R(10);
        for (unsigned j = 0; j < 4 + R(12); j++) {
            Clause cl;
            for (unsigned l = 0; l < 1 + R(4); l++)
                cl.push_back(sign() * int(1 + R(c.n)));
            c.cls.push_back(cl);
        }
        auto trial_plan = cut::partition(c, 1 + R(5), R(3));
        auto system = cut::build(c, trial_plan, timer);
        Z expected = as_mpz(brute(c));
        require(cut::direct(system, c.n, timer) == expected, "dense cut oracle mismatch");
        require(cut::solve(c, timer) == expected, "auto-cut oracle mismatch");
        ++n_cut;
        if (system.rows && system.independent) {
            ++n_cut_nontrivial;
            if (expected > 0 && system.types.size() > 1)
                ++n_cut_components;
            try {
                auto value = mixed::solve(system, timer, false, true);
                require(value == expected, "forced mixed moment mismatch");
                ++n_cut_mixed;
            } catch (const Unsupported &) {
            }
        }
    }
    std::cout << "{\"forced_cut_checks\":" << n_cut << ",\"active_nonempty_cuts\":" << n_cut_nontrivial
              << ",\"active_mixed_satisfiable_cuts\":" << n_cut_components
              << ",\"forced_moments_checks\":" << n_cut_mixed << ",";
    for (auto text :
         {"c t pmc\np cnf 1 1\n1 0\n", "c p weight 1 0.1 0\np cnf 1 1\n1 0\n", "c ind 1 0\np cnf 1 1\n1 0\n",
          "p cnf 1 1\n1 0\n2 0\n", "p cnf 2 1\n3 0\n", "p cnf 2 1\n1 2\n"}) {
        std::istringstream input(text);
        try {
            auto c = read(input);
            (void)c;
            require(false, "accepted bad mode or malformed DIMACS");
        } catch (const Unsupported &) {
            ++mode;
        }
    }
    require(ng >= 200 && ngperm >= 200 && nhet >= 100 && na >= 20, "too few exercised tests");
    std::cout << "\"seed\":7459,\"mixed_systems\":" << nh << ",\"heterogeneous_systems\":" << nmix
              << ",\"pivot_systems\":" << ns << ",\"brute_guard_cnfs\":" << ng
              << ",\"heterogeneous_guard_cnfs\":" << nhet << ",\"signed_renamed_checks\":" << ngperm
              << ",\"unstructured_accepted_checked\":" << na << ",\"declined_inputs\":" << decl
              << ",\"mode_malformed_rejections\":" << mode << ",\"wall_s\":" << timer.elapsed() << "}\n";
}
