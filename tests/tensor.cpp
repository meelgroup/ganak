// SPDX-License-Identifier: MIT
#include "direct_count/tensors.hpp"
#include <iostream>
#include <sstream>
#if defined(__SIZEOF_INT128__)
using namespace GanakInt;
using namespace GanakInt::tensors;
namespace {
// Prefix each line with a price-mask index and a signed split literal.
// Zero means no extra split. A split needs both polarities in order.
// Postorder binary join certificate. Every variable leaf is positive,
// every clause leaf negative (one-based DIMACS order), a join is zero.
// The checker does not trust the joins or use the solver's leaf values.
struct Emit final : tensors::Proof {
    unsigned cases = 0;
    void print(const Plan &t, int x) {
        if (t[x].a >= 0) {
            print(t, t[x].a);
            print(t, t[x].b);
        }
        std::cout << t[x].label << ' ';
    }
    void tree(const Plan &t, int fixed) override {
        std::cout << cases << ' ' << fixed << ' ';
        if (fixed >= 0) ++cases;
        if (!t.empty()) print(t, int(t.size()) - 1);
        std::cout << '\n';
    }
};
int generate() {
    std::string line, token;
    unsigned n = 0, m = 0;
    std::vector<unsigned> seen;
    Clauses rows;
    std::vector<std::array<std::string, 2>> price;
    while (std::getline(std::cin, line)) {
        std::istringstream parser(line);
        if (!(parser >> token)) continue;
        if (token == "p") {
            if (n || !(parser >> token >> n >> m) || token != "cnf" || n > 1024 || m > 1024) return 1;
            price.resize(n + 1, {"1", "1"});
            seen.resize(n + 1);
        } else if (token == "c") {
            if (!(parser >> token) || token != "p") continue;
            int x;
            if (!(parser >> token >> x) || token != "weight" || !x || x > int(n) || x < -int(n)) return 1;
            auto &state = seen[var_of(x)];
            const unsigned mask = 1u << (x > 0);
            if ((state & mask) || !(parser >> price[var_of(x)][x > 0])) return 1;
            state |= mask;
        } else {
            int x;
            std::istringstream src(line);
            Clause row;
            while (src >> x && x)
                row.push_back(x);
            rows.push_back(row);
        }
    }
    if (!n || rows.size() != m) return 1;
    for (unsigned mask : seen)
        if (mask != 0 && mask != 3) return 1;
    priced::Price one{1, 0};
    priced::Prices p(n + 1, {one, one});
    for (unsigned i = 1; i <= n; ++i)
        if (price[i][0] != price[i][1]) p[i][1].real = 2;
    Budget b(1ULL << 37);
    Emit e;
    std::string detail;
    tensors::count(n, rows, Projection(n + 1, 1), p, b, &e, false, &detail);
    std::cerr << e.cases << " price masks, " << b.used() << " work" << detail << '\n';
    return e.cases ? 0 : 1;
}
int fuzz() {
    std::mt19937 gen(8181);
    unsigned hits = 0;
    for (unsigned trial = 0; trial < 2400; ++trial) {
        unsigned n = 2 + gen() % 8;
        Clauses cs;
        auto lit = [&]() {
            int x = int(gen() % n + 1);
            return gen() & 1 ? x : -x;
        };
        int m = int(gen() % (2 * n));
        for (int i = 0; i < m; ++i) {
            int k = int(1 + gen() % 4);
            Clause c;
            while (k--)
                c.push_back(lit());
            cs.push_back(c);
        }
        if (trial % 3 == 0) {
            int a = lit(), b = lit();
            cs.push_back({a, b});
            cs.push_back({-a, -b});
        }
        // Force an oversized copy leaf. The two cofactors can
        // include an empty clause or several isolated variables.
        if (trial % 11 == 0) {
            for (unsigned j = 0; j < max_rank + 1; ++j)
                cs.push_back({gen() & 1 ? 1 : -1, lit()});
        }
        if (trial % 29 == 0) cs.emplace_back();
        priced::Price one{1, 0};
        priced::Prices p(n + 1, {one, one});
        for (unsigned v = 1; v <= n; ++v)
            if (gen() % 4 == 0 && (trial % 11 || v != 1))
                for (int j = 0; j < 2; ++j) {
                    p[v][j].real = mpq_class(int(gen() % 7) - 3, int(1 + gen() % 3));
                    p[v][j].real.canonicalize();
                }
        Projection visible(n + 1, 1);
        Budget b(10000000);
        auto z = tensors::count(n, cs, visible, p, b, nullptr, trial % 2 == 0);
        if (!z) continue;
        ++hits;
        mpq_class sum = 0;
        bool sat = false;
        for (unsigned a = 0; a < (1U << n); ++a) {
            auto val = [&](unsigned v) { return (a >> (v - 1)) & 1U; };
            bool ok = true;
            for (auto &cl : cs) {
                bool s = false;
                for (int x : cl)
                    s |= bool(val(var_of(x))) == (x > 0);
                if (!s) {
                    ok = false;
                    break;
                }
            }
            if (!ok) continue;
            sat = true;
            mpq_class prod = 1;
            for (unsigned v = 1; v <= n; ++v)
                prod *= p[v][val(v)].real;
            sum += prod;
        }
        if (z->feasible != sat || z->total.real != sum || z->total.imag != 0) {
            std::cerr << "Mismatch on trial " << trial << " got " << z->total.real << ", want " << sum
                      << '\n';
            return 1;
        }
        visible[1] = 0;
        if (tensors::count(n, cs, visible, p, b)) return 1;
    }
    // A small network with wide joins (ten parallel incidences
    // per edge of a four-cycle) makes order search exercise both
    // restart budgets. Check the preflight without allocating tables.
    {
        struct Trace final : tensors::Proof {
            std::vector<int> cuts;
            void tree(const Plan &, int fixed) override { cuts.push_back(fixed); }
        };
        Clause row(10, 1);
        row.insert(row.end(), 10, 2);
        priced::Price one{1, 0};
        uint64_t previous = 0;
        for (auto limit : {13ULL << 19, 1ULL << 28}) {
            Budget b(limit);
            Trace trace;
            tensors::count(2, {row, row}, Projection(3, 1), priced::Prices(3, {one, one}), b, &trace);
            if (trace.cuts.size() != 2 || trace.cuts[0] >= 0 || trace.cuts[0] != -trace.cuts[1] ||
                b.used() <= previous)
                return 1;
            previous = b.used();
        }
    }
    // Nine asymmetric variables fit for small trees. Recheck the
    // budget boundary and the certification of zero by cancellation.
    for (int value : {-1, 2}) {
        Budget b(1ULL << 30);
        priced::Price one{1, 0};
        priced::Prices prices(11, {one, one});
        for (int j = 1; j <= 9; ++j) prices[j][1].real = value;
        auto z = tensors::count(10, {{10}}, Projection(11, 1), prices, b);
        if (!z || !z->feasible || z->total.real != (value == 2 ? 19683 : 0)) return 1;
        Budget shortfall(b.used() - 1);
        std::string detail;
        if (tensors::count(10, {{10}}, Projection(11, 1), prices, shortfall, nullptr, false, &detail) ||
            detail.find("product work") == std::string::npos)
            return 1;
    }
    // With the selector true every other bit is free. With it
    // false, all other bits must be true. One leaf exceeds rank 27.
    {
        Budget b(1ULL << 25);
        priced::Price one{1, 0};
        Clauses star;
        for (int j = 2; j <= 33; ++j) star.push_back({1, j});
        auto z = tensors::count(33, star, Projection(34, 1), priced::Prices(34, {one, one}), b);
        if (!z || !z->feasible || z->total.real != (mpz_class(1) << 32) + 1) return 1;
    }
    // Wide inputs must decline before making any cofactor tables.
    for (unsigned width : {8192u, 16384u}) {
        Budget b(1ULL << 37);
        priced::Price wide{mpz_class(1) << width, 0};
        priced::Prices prices(7, {wide, wide});
        if (tensors::count(6, {{1, -2}}, Projection(7, 1), prices, b)) return 1;
    }
    // More than one machine word, including isolated variables.
    for (unsigned n : {64u, 90u, 127u}) {
        Budget b(100000000);
        priced::Price one{1, 0};
        auto z = tensors::count(n, {{1, -2}}, Projection(n + 1, 1), priced::Prices(n + 1, {one, one}), b);
        if (!z || z->total.real != (mpz_class(3) << (n - 2))) return 1;
    }
    std::cout << hits << " checked returns\n";
    return hits > 1500 ? 0 : 1;
}
} // namespace
int main(int argc, char **argv) {
    if (argc == 2 && std::string(argv[1]) == "--plan") return generate();
    return fuzz();
}
#else
int main() {
    return 0;
}
#endif
