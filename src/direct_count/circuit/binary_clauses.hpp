// SPDX-License-Identifier: MIT
#pragma once
#include "formula.hpp"
#include <unordered_map>

namespace GanakInt::circuit {

inline uint64_t pair_key(int a, int b) {
    if (a > b)
        std::swap(a, b);
    return (uint64_t(uint32_t(a)) << 32) | uint32_t(b);
}

using BinaryClauses = std::unordered_map<uint64_t, uint32_t>;

// A clause (output | l1 | ... | lk) plus every (-output | -li) proves
// output = AND(-l1, ..., -lk). Record every source row for the caller,
// which decides whether proofs may overlap.
inline bool prove_and(const BinaryClauses &binary, const Clause &reverse, int output,
                      Clause &inputs, std::vector<uint32_t> &proof) {
    for (int l : reverse) {
        if (l == output)
            continue;
        auto it = binary.find(pair_key(-output, -l));
        if (it == binary.end())
            return false;
        proof.push_back(it->second);
        inputs.push_back(-l);
    }
    return inputs.size() + 1 == reverse.size();
}

} // namespace GanakInt::circuit
