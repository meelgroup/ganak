// SPDX-License-Identifier: MIT
// Standalone check with no Ganak dependency. Compile with
// c++ -O3 -std=c++20 check_tensor.cpp -lgmpxx -lgmp -o independent
// tensor-test --plan < file.cnf > joins.txt
// independent file.cnf joins.txt
//
// Inclusion-exclusion over subsets of violated clauses, evaluated on
// untrusted binary join certificates. For a selected clause, all its
// occurrences are active and its sign is -1. A variable contributes
// the number of values falsifying every active occurrence. This is
// independent of the solver's copy tensors and OR tables. Recompute
// in Z/(2^64) and Z/(2^64-1), then use CRT and the variable bound.
// Input is MCC unprojected DIMACS, one clause per line, decimal prices.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>
#include <gmpxx.h>
namespace {
using U = uint64_t;
using List = std::vector<int>;
using Table = std::vector<U>;
void check(bool b) {
    if (!b) throw std::runtime_error("invalid input or tree");
}
mpq_class number(std::string s) {
    check(!s.empty() && s.size() <= 16384);
    if (s[0] == '+') s.erase(0, 1);
    check(s.find_first_of("0123456789") != std::string::npos);
    check(s.find_first_not_of("0123456789.", s[0] == '-' ? 1 : 0) == std::string::npos);
    check(std::count(s.begin(), s.end(), '.') <= 1);
    auto dot = s.find('.');
    if (dot == std::string::npos) return mpq_class(s, 10);
    mpz_class scale = 1;
    for (size_t j = dot + 1; j < s.size(); ++j)
        scale *= 10;
    s.erase(dot, 1);
    mpq_class q(mpz_class(s, 10), scale);
    q.canonicalize();
    return q;
}
struct CNF {
    int n = 0, m = 0;
    std::vector<std::array<std::string, 2>> w;
    std::vector<List> rows;
    List priced;
    explicit CNF(std::istream &in) {
        std::string line, t;
        std::vector<unsigned> supplied;
        while (getline(in, line)) {
            std::istringstream x(line);
            if (!(x >> t)) continue;
            if (t == "p") {
                check(n == 0 && bool(x >> t >> n >> m) && t == "cnf" && n > 0 && n <= 1024 && m >= 0 &&
                      m <= 1024);
                w.resize(n + 1, {"1", "1"});
                supplied.resize(n + 1);
            } else if (t == "c") {
                if (!(x >> t)) continue;
                if (t == "t") {
                    check(bool(x >> t) && t == "wmc");
                    continue;
                }
                if (t != "p") continue;
                int v;
                std::string q;
                check(bool(x >> t >> v >> q) && t == "weight" && v >= -n && v <= n && v != 0);
                unsigned flag = v > 0 ? 2 : 1;
                check(!(supplied[abs(v)] & flag));
                supplied[abs(v)] |= flag;
                w[abs(v)][v > 0] = q;
            } else {
                std::istringstream r(line);
                int v;
                rows.emplace_back();
                for (;;) {
                    check(bool(r >> v) && v >= -n && v <= n);
                    if (!v) break;
                    rows.back().push_back(v);
                }
                check(!(r >> t));
            }
        }
        check(n > 0 && int(rows.size()) == m);
        for (int v = 1; v <= n; ++v) {
            check(supplied[v] == 0 || supplied[v] == 3);
            if (w[v][0] != w[v][1]) priced.push_back(v);
        }
        // At least 512 metadata bytes per mask in 128 MiB of plans.
        check(priced.size() <= 18 && n - int(priced.size()) < 128);
    }
};
struct Factor {
    List axes;
    Table data;
};
struct Part {
    List free, inner;
    std::vector<unsigned> skip, select;
    explicit Part(const List &a, const List &b) {
        for (int edge : a)
            (std::find(b.begin(), b.end(), edge) == b.end() ? free : inner).push_back(edge);
        std::sort(inner.begin(), inner.end());
        auto expand = [&](List &ls) {
            std::vector<unsigned> addr{0};
            for (int e : ls) {
                auto bit = 1U << (std::find(a.begin(), a.end(), e) - a.begin());
                size_t m = addr.size();
                for (size_t j = 0; j < m; ++j)
                    addr.push_back(addr[j] + bit);
            }
            return addr;
        };
        skip = expand(free);
        select = expand(inner);
    }
};
template <bool end_around> U add_product(U z, U a, U b) {
    if constexpr (!end_around) return z + a * b;
    __uint128_t v = __uint128_t(a) * b + z;
    U lo = U(v), u = lo + U(v >> 64);
    return u + (u < lo);
}
template <bool second> Factor join(Factor &a, Factor &b) {
    if (a.axes.size() < b.axes.size()) std::swap(a, b);
    Part l(a.axes, b.axes), r(b.axes, a.axes);
    check(l.inner == r.inner && l.free.size() + r.free.size() <= 27);
    Factor z{r.free, {}};
    z.axes.insert(z.axes.end(), l.free.begin(), l.free.end());
    z.data.resize(1U << z.axes.size());
    // Direct indexed sum. The two tables stay in their own axis order.
    size_t i = 0;
    for (auto outer : l.skip) {
        U *dest = z.data.data() + i * r.skip.size();
        ++i;
        for (size_t k = 0; k < l.select.size(); ++k) {
            U x = a.data[outer + l.select[k]];
            if (!x) continue;
            auto base = r.select[k];
            for (size_t j = 0; j < r.skip.size(); ++j)
                dest[j] = add_product<second>(dest[j], x, b.data[base + r.skip[j]]);
        }
    }
    return z;
}
struct Reduction {
    std::vector<List> legs;
    std::set<int> leaves;
    bool empty = false;
    mpq_class factor = 1;
    int offset;
    Reduction(const CNF &f, unsigned mask, int extra) : legs(f.n + f.m + 1), offset(f.m) {
        List fixed(f.n + 1, -1);
        for (unsigned j = 0; j < f.priced.size(); ++j)
            fixed[f.priced[j]] = (mask >> j) & 1;
        if (extra) {
            check(extra >= -f.n && extra <= f.n && fixed[abs(extra)] == -1);
            fixed[abs(extra)] = extra > 0;
        }
        for (int v = 1; v <= f.n; v++) {
            factor *= number(f.w[v][std::max(0, fixed[v])]);
            if (fixed[v] < 0) leaves.insert(v);
        }
        int id = 0;
        for (int j = 1; j <= f.m; ++j) {
            auto &c = f.rows[j - 1];
            bool satisfied = false;
            for (int x : c)
                if (fixed[abs(x)] == (x > 0)) satisfied = true;
            if (satisfied) continue;
            leaves.insert(-j);
            for (int x : c)
                if (fixed[abs(x)] < 0) {
                    ++id;
                    int e = x > 0 ? id : -id;
                    legs[offset - j].push_back(e);
                    legs[offset + abs(x)].push_back(e);
                }
            if (legs[offset - j].empty()) empty = true;
        }
    }
    template <bool second> U evaluate(const List &tree) const {
        if (empty) {
            check(tree.empty());
            return 0;
        }
        auto need = leaves;
        std::vector<Factor> stack;
        for (int key : tree) {
            if (key == 0) {
                check(stack.size() >= 2);
                auto b = std::move(stack.back());
                stack.pop_back();
                stack.back() = join<second>(stack.back(), b);
                continue;
            }
            check(need.erase(key) == 1);
            auto &e = legs[key + offset];
            check(e.size() <= 27);
            Factor f{e, Table(1U << e.size())};
            if (key < 0) {
                f.data[0] = 1;
                f.data.back() = UINT64_MAX - U(second);
            } else {
                unsigned neg = 0;
                for (size_t j = 0; j < e.size(); ++j)
                    if (e[j] < 0) neg |= 1U << j;
                for (unsigned set = 0; set < f.data.size(); ++set)
                    f.data[set] = unsigned(!(set & neg)) + unsigned(!(set & ~neg));
            }
            stack.push_back(std::move(f));
        }
        check(need.empty() && stack.size() == 1 && stack[0].axes.empty());
        return stack[0].data[0];
    }
};
mpz_class integer(U x) {
    mpz_class n;
    mpz_import(n.get_mpz_t(), 1, 1, sizeof(x), 0, 0, &x);
    return n;
}
} // namespace
int main(int argc, char **argv) try {
    if (argc != 3) return 2;
    std::ifstream src(argv[1]), cert(argv[2]);
    CNF f(src);
    mpq_class total = 0;
    const mpz_class radix = mpz_class(1) << 64, mod = radix - 1;
    for (unsigned m = 0; m < (1U << f.priced.size()); ++m) {
        int other = 0;
        mpz_class terms = 0;
        do {
            std::string line;
            check(bool(getline(cert, line)));
            std::istringstream in(line);
            unsigned id;
            int extra;
            check(bool(in >> id >> extra) && id == m);
            check(other ? extra == other : extra <= 0);
            List tree;
            int t;
            while (in >> t)
                tree.push_back(t);
            check(in.eof());
            Reduction r(f, m, extra);
            mpz_class lo = integer(r.evaluate<false>(tree)), hi = integer(r.evaluate<true>(tree));
            mpz_class value = lo + radix * ((hi + mod - lo) % mod);
            check(value <= (mpz_class(1) << (f.n - f.priced.size())));
            total += r.factor * value;
            terms += value;
            other = extra < 0 ? -extra : 0;
        } while (other);
        std::cout << m << " " << terms << std::endl;
    }
    std::string rest;
    check(!(cert >> rest));
    std::cout << total << std::endl;
    return 0;
} catch (const std::exception &error) {
    std::cerr << "Certificate rejected: " << error.what() << '\n';
    return 1;
}
