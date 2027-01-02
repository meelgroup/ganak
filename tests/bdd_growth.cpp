// SPDX-License-Identifier: MIT
#include "src/direct_count/circuit/bdd.hpp"
#include <cstdlib>

using namespace GanakInt::circuit;

int main() {
    // All minterms on 16 variables grow the unique table and ITE cache
    // repeatedly. At each level exactly one branch of a minterm is live.
    constexpr unsigned bits = 16;
    Budget work(4'000'000);
    Bdd bdd(bits, 1u << 18, work);
    std::vector<Bdd::Ref> terms{Bdd::True};
    for (unsigned i = bits; i-- > 0;) {
        const auto v = bdd.variable(i), neg = bdd.lnot(v);
        std::vector<Bdd::Ref> next;
        for (auto r : terms) {
            next.push_back(bdd.land(neg, r));
            next.push_back(bdd.land(v, r));
        }
        terms.swap(next);
    }
    if (bdd.over() || bdd.size() <= (1u << 16)) std::abort();
    for (unsigned mask = 0; mask < terms.size(); ++mask) {
        auto r = terms[mask];
        for (unsigned i = 0; i < bits; ++i) {
            if (bdd.level(r) != i) std::abort();
            const bool high = (mask >> i) & 1u;
            if ((high ? bdd.low(r) : bdd.high(r)) != Bdd::False) std::abort();
            r = high ? bdd.high(r) : bdd.low(r);
        }
        if (r != Bdd::True) std::abort();
    }
    auto pair = bdd.lor(terms.front(), terms.back());
    if (bdd.over() || bdd.count(pair) != 2) std::abort();
}
