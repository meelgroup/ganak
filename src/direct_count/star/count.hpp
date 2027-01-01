// SPDX-License-Identifier: MIT
// Star decomposition: a small separator S of counted variables whose removal
// leaves several components (leaves). The count is
//     sum over assignments s of S of prod_i c_i(s),
// where c_i(s) is the number of assignments of leaf i's counted variables
// that extend s (hidden variables of the leaf are existential). Each c_i is
// compiled from the leaf's clauses into a layered automaton over one common
// order of S and turned into a linear representation (one matrix per
// separator variable and value). The leaves are multiplied one at a time and
// the product is kept minimal by linear algebra, so equal and unequal leaves
// are handled alike, and the sum over all 2^|S| assignments costs one matrix
// product per separator variable. Arithmetic is modulo several primes.
#pragma once

#include "../circuit/count.hpp"

namespace GanakInt::star {

// Finding the separator and compiling the leaves: this bounds the cost of a decline.
inline constexpr uint64_t default_work = 300'000'000;
// Multiplying the compiled leaves, spent only after every leaf compiled.
// About 0.4 to 0.6 ns a unit, so a decline here costs a few seconds.
inline constexpr uint64_t default_product_work = 10'000'000'000;
// The largest dense matrix, or set of vectors, the product may hold: 1 GiB of numbers.
inline constexpr uint64_t max_cells = uint64_t(1) << 27;

struct Stats {
    unsigned separator = 0, leaves = 0;
    unsigned peak_states = 0;  // widest automaton layer of a leaf
    uint64_t states = 0;       // all automaton states of all leaves
    unsigned leaf_rank = 0;    // largest dimension of a reduced leaf
    unsigned product_rank = 0; // largest dimension of a reduced product
    unsigned primes = 0;
    uint64_t work = 0, product_work = 0;
};

// The exact number of assignments of the visible variables (all variables if
// `visible` is null) of 1..variables that extend to a model, or nothing if
// there is no balanced separator, a leaf does not compile, or a limit is
// reached. `detail` says what was found or why it declined.
std::optional<mpz_class> count(unsigned variables, const circuit::Clauses &clauses,
                               const circuit::Projection *visible, uint64_t work, uint64_t product_work,
                               std::string &detail, Stats *stats = nullptr);

// The same with the separator given instead of searched: any set of visible
// variables is valid. For tests of the compilation and the product.
std::optional<mpz_class> count_with_separator(unsigned variables, const circuit::Clauses &clauses,
                                              const circuit::Projection *visible,
                                              const std::vector<unsigned> &separator, uint64_t work,
                                              uint64_t product_work, std::string &detail, Stats *stats = nullptr);

} // namespace GanakInt::star
