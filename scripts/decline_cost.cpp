// SPDX-License-Identifier: MIT
// One unweighted projected DIMACS input on stdin, one route per process.
// For the MCC release files only. The driver validates task and header counts.
#include "src/direct_count/circuit/forward.hpp"
#include "src/direct_count/circuit/products.hpp"
#include <chrono>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <sys/resource.h>

using namespace GanakInt::circuit;
static long peak() {
    rusage r{};
    if (getrusage(RUSAGE_SELF,&r)) std::abort();
    return r.ru_maxrss;
}

int main(int argc, char **argv) {
    if (argc != 2) return 1;
    const std::string route=argv[1];
    if (route!="witness" && route!="products") return 2;
    std::string line,part;
    unsigned n=0, m=0, read=0;
    Clauses rows;
    Clause row;
    std::vector<int> marks;
    Projection visible;
    while (std::getline(std::cin,line)) {
        std::istringstream s(line);
        if (!(s>>part)) continue;
        int x;
        if (part=="p") {
            if (!(s>>part>>n>>m) || part!="cnf" || !n) return 3;
            visible.resize(n+1); marks.resize(n+1); rows.reserve(m);
        } else if (part=="c") {
            if (s>>part && part=="p" && s>>part) {
                if (part=="weight") return 4;
                if (part=="show") while (s>>x && x) visible.at(x)=1;
            }
        } else {
            s.clear(); s.seekg(0);
            while (s>>x) {
                if (x>int(n) || x< -int(n)) return 5;
                if (x) { row.push_back(x); continue; }
                ++read;
                if (normalize_clause(row,marks)) rows.push_back(std::move(row));
                row.clear();
            }
        }
    }
    const auto shown=std::count(visible.begin(),visible.end(),1);
    if (!shown || shown>=n || read!=m || !row.empty()) return 6;
    std::string reason;
    uint64_t used=0;
    bool counted=false;
    const auto before=peak();
    const auto cpu=std::clock();
    const auto start=std::chrono::steady_clock::now();
    if (route=="witness") {
        counted=with_budget(6000000000ULL,reason,&used,[&](Budget &work) {
            return count_witness(n,rows,visible,work,reason);
        }).has_value();
    } else {
        Budget work(3000000000ULL);
        counted=count_products(n,rows,visible,nullptr,work,reason).has_value();
        used=work.used();
    }
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    const auto cpu_s=double(std::clock()-cpu)/CLOCKS_PER_SEC;
    const auto after=peak();
    if (reason.empty() && !counted && route=="witness" &&
        (n>100000 || m>500000 || shown>256)) reason="input limits";
    std::cout << n << ',' << read << ',' << shown << ',' << route << ','
              << (counted?"counted":"declined") << ',' << used << ','
              << std::fixed << std::setprecision(6) << elapsed << ',' << cpu_s << ','
              << before << ',' << after << ',' << std::quoted(reason) << '\n';
}
