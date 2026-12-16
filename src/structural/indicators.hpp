// SPDX-License-Identifier: MIT
#pragma once
#include "api.hpp"
#include <array>
#include <span>

namespace Structural {
// Expand a long clause C into binary exclusions (-t OR -x) for each x in
// C. The fresh t has weights [1,-1]. Its false branch always contributes
// one, and its true branch cancels this precisely when all of C is false.
// Each auxiliary is private, even for repeated and overlapping clauses.
// Input literals are signed and one-based. The callback consumes the row
// synchronously. Both counting kernels must apply the auxiliary weight.
template<class Emit>
void indicators(unsigned n,const Clauses& clauses,unsigned threshold,Emit emit) {
    for (const auto& c:clauses) {
        if (c.size()<=threshold) {
            emit(std::span<const int>(c));
        } else {
            const int t=int(++n);
            for (int x:c) emit(std::span<const int>(std::array<int,2>{-t,-x}));
        }
    }
}
} // namespace Structural
