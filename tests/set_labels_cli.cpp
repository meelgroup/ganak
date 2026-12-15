#include "set_cover.hpp"
#include <chrono>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
struct Lit {
    int x;
    uint32_t var() const { return uint32_t(std::abs(x) - 1); }
    bool sign() const { return x < 0; }
};
using namespace GanakInt::setcover;
int main(int argc, char **argv) {
    for (int i = 1; i < argc; i++) {
        const auto start = std::chrono::steady_clock::now();
        std::ifstream in(argv[i]);
        std::string line;
        int nv = 0, nc = 0;
        std::vector<std::vector<Lit>> rows;
        std::vector<Lit> row;
        Report b;
        try {
            while (std::getline(in, line)) {
                std::istringstream s(line);
                std::string a, z;
                if (!(s >> a))
                    continue;
                if (a == "c") {
                    std::string kind, type;
                    s >> kind >> type;
                    check(kind != "p" && kind != "show" && kind != "ind" && kind != "weight" &&
                          kind != "project" && (kind != "t" || type == "mc"));
                    continue;
                }
                if (a == "p") {
                    std::string more;
                    check(nv == 0 && bool(s >> z >> nv >> nc) && z == "cnf" && nv > 0 && nv <= 16384 &&
                          nc > 0 && nc <= 1000000 && !(s >> more));
                    continue;
                }
                check(nv > 0);
                do {
                    size_t used = 0;
                    int x = std::stoi(a, &used);
                    check(used == a.size() && x >= -nv && x <= nv);
                    if (!x) {
                        rows.push_back(row);
                        row.clear();
                    } else
                        row.push_back({x});
                } while (s >> a);
            }
            check(in.eof() && row.empty() && nv > 0 && int(rows.size()) == nc);
            auto ans = try_count(uint32_t(nv), rows, b);
            std::cout << (ans ? ans->get_str() : "decline");
        } catch (const Decline &) {
            std::cout << "decline";
        } catch (const std::exception &) {
            std::cout << "input-error";
        }
        // Fields kept for scripts/set_labels/test_labels.py: iso, search and dp are no longer reported.
        std::cout << " 0 0 " << b.terms << " 0 "
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
                  << std::endl;
    }
}
