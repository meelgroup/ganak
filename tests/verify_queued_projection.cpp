// SPDX-License-Identifier: MIT
// Alternate check for the large unweighted projections in MCC format.
// Build with -std=c++17 -Isrc -O3 and link -lgmpxx -lgmp.
// Feed a decompressed formula on stdin (one clause per line).
#include "direct_count/circuit/bdd.hpp"
#include <array>
#include <charconv>
#include <iostream>
#include <sstream>

using namespace GanakInt::circuit;

// The reference processes entire rounds at once. Consume each row as
// soon as at most one variable remains. Accumulate all implications of
// the round before assigning any variables. Explicitly exclude overlaps
// of opposite forces, so the negative force determines the substitution.
static std::optional<mpz_class> check(int n, const Clauses &rows, const Clause &show) {
    if (show.empty() || show.size() > 384 || n <= 0 || n > 200000) return {};
    Budget work(30'000'000'000ULL);
    Bdd bdd(show.size(), 1u << 23, work);
    using Ref = Bdd::Ref;
    constexpr Ref unknown = UINT32_MAX;
    std::vector<Ref> values(n+1, unknown);
    for (size_t j=0; j<show.size(); ++j) {
        size_t k = show.size()%2 ? show.size()-1-j : (1-j%2)*(show.size()/2)+j/2;
        int v = show[k];
        if (v<=0 || v>n || values[v]!=unknown) return {};
        values[v]=bdd.variable(j);
    }
    std::vector<Clause> incident(n+1);
    std::vector<std::array<Ref,2>> force(n+1);
    std::vector<bool> eliminated(rows.size());
    Clause active, touched;
    for (size_t i=0; i<rows.size(); ++i) {
        active.push_back(i);
        for (int x:rows[i]) incident[var_of(x)].push_back(i);
    }
    Ref valid=1;
    while (!active.empty()) {
        work.charge(active.size());
        for (int i:active) {
            if (eliminated[i]) continue;
            const auto &row=rows[i];
            work.charge(row.size());
            int pending=0, lit=0;
            for (int x:row)
                if (values[var_of(x)]==unknown) ++pending,lit=x;
            if (pending>1) continue;
            eliminated[i]=true;
            Ref needed=1;
            for (int x:row) {
                if (x==lit) continue;
                Ref r=values[var_of(x)];
                needed=bdd.land(needed,x>0 ? bdd.lnot(r) : r);
            }
            if (pending) {
                auto &f=force[var_of(lit)][lit>0];
                f=bdd.lor(f,needed);
                touched.push_back(var_of(lit));
            } else valid=bdd.land(valid,bdd.lnot(needed));
            if (bdd.over()) return {};
        }
        active.clear();
        for (int v:touched) {
            if (values[v]!=unknown) continue;
            auto [neg,pos]=force[v];
            if (bdd.lor(neg,pos)!=1) continue;
            valid=bdd.land(valid,bdd.lnot(bdd.land(neg,pos)));
            values[v]=bdd.lnot(neg);
            for (int i:incident[v])
                if (!eliminated[i]) active.push_back(i);
        }
        touched.clear();
        if (bdd.over()) return {};
    }
    for (int v=1; v<=n; ++v)
        if (!incident[v].empty() && values[v]==unknown) return {};
    return bdd.count(valid);
}

int main() try {
    int n = 0;
    Clauses rows;
    Clause show;
    std::string line;
    while (std::getline(std::cin,line)) {
        int x;
        if (line.empty()) continue;
        if (line.front() == 'p') {
            std::istringstream input(line);
            std::string tag;
            int m;
            if (!(input >> tag >> tag >> n >> m) || m < 0 || m > 2000000) return 1;
            rows.reserve(m);
        } else if (line.find("c p show ") == 0) {
            std::istringstream input(line.substr(9));
            while (input >> x && x) show.push_back(x);
        } else if (line.front() != 'c') {
            rows.emplace_back();
            const char *ptr=line.data(), *end=ptr+line.size();
            for (;;) {
                while (ptr < end && (*ptr==' ' || *ptr=='\t')) ++ptr;
                auto next=std::from_chars(ptr,end,x);
                if (next.ec!=std::errc() || x < -n || x > n) return 1;
                if (!x) break;
                rows.back().push_back(x);
                ptr=next.ptr;
            }
        }
    }
    auto result = check(n, rows, show);
    if (!result) return 1;
    std::cout << *result << std::endl;
}
catch (const OutOfBudget &) {
    std::cerr << "work budget exhausted\n";
    return 1;
} catch (const std::bad_alloc &) {
    std::cerr << "allocation failed\n";
    return 1;
}
