// SPDX-License-Identifier: MIT

// Count proofs for projected CNFs: rewrites the CNF, with proof steps, into one over the same variables whose plain
// model count is the projected count. All provers can then be used on it.

#pragma once
#include "../circuit/formula.hpp"

#include <optional>
#include <string>

namespace GanakInt::count_proof {

struct Unprojected {
    circuit::Formula formula;
    std::string steps; // lines R, B, X and V of spec-count-proof.md
};

// define_first: hidden variables get a definition where possible, otherwise most are resolved away. Which one gives the
// easier CNF is not known before.
std::optional<Unprojected> remove_projection(const circuit::Formula &formula, const circuit::Projection &visible,
                                             bool define_first, circuit::Budget &budget, std::string &detail);

} // namespace GanakInt::count_proof
