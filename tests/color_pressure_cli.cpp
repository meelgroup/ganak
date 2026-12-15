// Build against patched Ganak src/. This small test harness supplies the
// literal interface consumed by the real templated decoder.
#include "color_count.hpp"
#include <iostream>
#include <sstream>
#include <string>
struct Lit {
    int x;
    unsigned var() const { return unsigned(std::abs(x) - 1); }
    bool sign() const { return x < 0; }
};
int main(int argc, char **argv) {
    using namespace GanakInt::color;
    if (argc > 1 && std::stoul(argv[1]) != GANAK_COLOR_PRESSURE)
        return 3;
    uint64_t budget = argc > 2 ? std::stoull(argv[2]) : 1500000000;
    std::string line;
    unsigned n = 0, m = 0;
    std::vector<std::vector<Lit>> clauses;
    std::vector<Lit> clause;
    while (std::getline(std::cin, line)) {
        if (line.empty() || line.rfind("c file ", 0) == 0 || line == "c t mc")
            continue;
        std::istringstream in(line);
        if (line[0] == 'p') {
            std::string first, second;
            if (n || !(in >> first >> second >> n >> m) || first != "p" || second != "cnf" || n > 2048 ||
                m > 64000)
                return 3;
            continue;
        }
        int x;
        while (in >> x) {
            if (x == 0) {
                clauses.push_back(clause);
                clause.clear();
            } else if (x > int(n) || x < -int(n))
                return 3;
            else
                clause.push_back({x});
        }
        if (!in.eof())
            return 3;
    }
    if (!n || !clause.empty() || clauses.size() != m)
        return 3;
    auto g = decode(n, clauses, true);
    if (!g) {
        std::cerr << "decline=decoder\n";
        return 2;
    }
    std::cerr << "vertices=" << g->edges.size() << " colors=" << g->colors
              << " canonical=" << !g->allowed.empty() << '\n';
    if (argc > 3 && std::string(argv[3]) == "dump") {
        if (g->allowed.empty())
            return 4;
        std::cout << g->edges.size() << " " << g->colors << "\n";
        for (auto mask : g->allowed)
            std::cout << mask << " ";
        std::cout << "\n";
        for (unsigned v = 0; v < g->edges.size(); ++v)
            for (auto u : g->edges[v])
                if (v < u)
                    std::cout << v << " " << u << "\n";
        return 0;
    }
    auto result = count(*g, 250000, budget);
    if (!result) {
        std::cerr << "decline=solver\n";
        return 2;
    }
    std::cout << *result << '\n';
}
