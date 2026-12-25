// SPDX-License-Identifier: MIT
#pragma once
#include "count.hpp"
#include "../circuit/disjoint_sets.hpp"

namespace GanakInt::labels::decoder {
using List = std::vector<unsigned>;
struct Miss {};
inline void check(bool valid) {
    if (!valid) throw Miss{};
}

// An index and its complement are consecutive. Read directly from the
// caller's immutable clauses, including vectors of CMSat::Lit.
inline unsigned index(int x, unsigned n) {
    check(x && x >= -int(n) && x <= int(n));
    return 2u * (circuit::var_of(x) - 1) + (x < 0);
}
template <class Lit> unsigned index(Lit x, unsigned n) {
    check(x.var() < n);
    return 2u * x.var() + x.sign();
}

} // namespace GanakInt::labels::decoder
