// SPDX-License-Identifier: MIT
// Source-level producer replay only. See replay197.py for build and input.
// No root selection, DIMACS preprocessing, or verification in this program.
#include "../src/direct_count/finite_domain/color_projection.hpp"
#ifdef REPLAY_DIRECT
#include "../src/direct_count/finite_domain/flat_ternary.hpp"
#include "../src/direct_count/finite_domain/count.hpp"
#include "../src/direct_count/finite_domain/domains_proof.hpp"
#include "../src/direct_count/control/choices.hpp"
#include "../src/direct_count/circuit/products.hpp"
#endif
#include <iostream>

using namespace GanakInt;

int main(int argc, char **argv) try {
    unsigned n, m;
    if (argc != 3 || !(std::cin >> n >> m) || n > 200000 || m > 1000000) return 2;
    const std::string route = argv[1];
    circuit::Clauses rows(m);
    for (auto &row : rows)
        for (;;) {
            int x;
            if (!(std::cin >> x) || x < -int(n) || x > int(n)) return 2;
            if (!x) break;
            row.push_back(x);
        }
    circuit::Projection visible(n + 1);
    unsigned shown = 0;
    for (unsigned v; std::cin >> v && v;) {
        if (v > n || visible[v]) return 2;
        visible[v] = 1;
        ++shown;
    }
    namespace color = finite_domain::color_projection;
    color::Prices weights(n + 1, {1, 1});
    for (int x; std::cin >> x && x;) {
        mpq_class q;
        if (x < -int(n) || x > int(n) || !(std::cin >> q) || !q.get_den()) return 2;
        q.canonicalize();
        if (!visible[std::abs(x)] && q != 1) return 2;
        weights[std::abs(x)][x > 0] = q;
    }
    if (!std::cin) return 2;
    circuit::Budget work(std::stoull(argv[2]));
    std::string info, cert;
    std::optional<mpq_class> count;
    if (route == "color") {
        auto z = color::count(n, rows, visible, weights, work, false, info, &cert);
        if (z) count = z->mass;
#ifdef REPLAY_DIRECT
    } else if (route == "flat") {
        count = finite_domain::flat_ternary::count(n, rows, visible, weights, work, false, info);
        if (count) cert = "count 2\nTW\n";
    } else {
        priced::Prices prices(n + 1);
        bool weighted = false;
        for (unsigned v = 1; v <= n; ++v)
            for (int b = 0; b < 2; ++b) {
                weighted |= weights[v][b] != 1;
                prices[v][b].real = weights[v][b];
            }
        if (route == "choices" && shown == n) {
            count = control::choices(n, rows, weighted ? &prices : nullptr, work, info, &cert);
        } else if (route == "products") {
            count = circuit::count_products(n, rows, visible, weighted ? &prices : nullptr, work, info);
            if (count) {
                cert = "count 2\nP ";
                for (unsigned v = 1; v <= n; ++v)
                    if (visible[v]) cert += std::to_string(v) + " ";
                cert += "0\n";
            }
        } else if (route == "onehot" && shown == n && !weighted) {
            auto z = finite_domain::count_cnf(n, rows, work, info);
            if (z) {
                count = *z;
                finite_domain::write_one_hot(n, rows, cert);
            }
        }
#endif
    }
    std::cerr << work.used() << " " << info << '\n';
    if (!count || cert.empty()) return 1;
    std::cout << *count << '\n' << cert;
    return 0;
} catch (const circuit::OutOfBudget &) {
    std::cerr << argv[2] << " work limit\n";
    return 1;
}
