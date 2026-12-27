// SPDX-License-Identifier: MIT
// Stand-in for build/ganak in scripts/fuzz_polarity.py that calls the polarity
// counter directly, to fuzz it with the test macros set:
//   g++ -O2 -std=c++20 -DGANAK_POLARITY_COLLECT=3 -DGANAK_POLARITY_SLICE_STATES=1 -Isrc/direct_count/polarity \
//       -o build/polarity-driver scripts/polarity_driver.cpp src/direct_count/polarity/count.cpp -lgmpxx -lgmp
//   scripts/fuzz_polarity.py --ganak build/polarity-driver
// A decline, and any run with --polaritywork given, goes to build/ganak --polaritywork 0.
#include "count.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
#include <unistd.h>

int main(int argc, char **argv) {
    const char *path = argv[argc - 1];
    bool direct = true;
    for (int i = 1; i < argc; i++)
        if (std::string(argv[i]) == "--polaritywork") direct = false;
    if (direct) {
        std::ifstream in(path);
        std::string line;
        int n = 0;
        std::vector<std::vector<int>> clauses;
        std::vector<char> show;
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            if (line[0] == 'p') {
                std::sscanf(line.c_str(), "p cnf %d", &n);
                show.assign(n + 1, 0);
            } else if (line.rfind("c p show", 0) == 0) {
                std::istringstream s(line.substr(8));
                for (int x; s >> x && x;) show[x] = 1;
            } else if (line[0] != 'c') {
                std::istringstream s(line);
                auto &c = clauses.emplace_back();
                for (int x; s >> x && x;) c.push_back(x);
            }
        }
        GanakInt::polarity::Stats stats;
        std::string detail;
        if (const auto z = GanakInt::polarity::count(n, clauses, show, 1'000'000'000, stats, detail)) {
            std::cout << "c o [polarity] counted slices " << stats.slices << "\nc s exact arb int " << *z << std::endl;
            return 0;
        }
    }
    execl("build/ganak", "build/ganak", "--verb", "1", "--polaritywork", "0", path, static_cast<char *>(nullptr));
    return 1;
}
