#pragma once
#include "recognize.hpp"
namespace Petri {
// Rewrite only gates having a unique extension and one external use.
// A weighted output must have identical false and true weights.
struct Reduced {
    std::vector<std::vector<int>> clauses;
    std::vector<int> original; // index 0 unused
    std::vector<int> removed;
};
// Shared definitional reduction. No guessed auxiliary variable is projected.
std::optional<Reduced> reduce_or_gates(uint32_t nv, std::vector<std::vector<int>> clauses,
                                      const std::vector<bool>& neutral, unsigned max_width=65);
struct Folded {
    Encoding encoding;
    std::vector<int> removed; // 1-based original variable IDs
};
std::optional<Folded> fold_or_gates(uint32_t nv, std::vector<std::vector<int>> clauses,
                                     const std::vector<bool>& neutral);
}
