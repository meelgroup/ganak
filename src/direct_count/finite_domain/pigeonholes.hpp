// SPDX-License-Identifier: MIT

// The pigeonhole rules `x` and `j` for label systems, a step that prove_labels() starts with.

#pragma once
#include "../count_proof/problem.hpp"
#include "naming.hpp"

#include <map>
#include <string>
#include <unordered_map>
#include <vector>

namespace GanakInt::finite_domain {

using circuit::Clauses;

// Rows (vertices) of literals (labels), where a label of one row can exclude the same label of
// another. If as many rows as there are labels exclude each other, then each of them has exactly
// one label, and each label is used: line `x`. Two such sets that differ by one row show that these
// two rows have the same labels: line `j`, and one of them goes away.
class Pigeonholes {
  public:
    explicit Pigeonholes(const circuit::Formula &f, Budget &work);

    // Merges rows until there is nothing to merge.
    void merge(Problem &p, std::string &out);

    size_t apply(Problem &p, std::string &out);

  private:
    struct Set {
        IDs rows; // indices of `rows`
        size_t width;
        size_t from = 0; // the set, counted from 1, that has `other` in place of the last row
        int other = 0;
    };
    Budget &budget;
    IDs label, cell; // cell: the sign of the literal of v that others exclude
    IDs rows; // indices of rows of the problem
    std::vector<std::map<int, int>> by_label; // of each of them: label -> literal
    std::vector<Set> sets;
    std::unordered_map<Hash, size_t> pairs;

    bool exactly_one(const Clause &row);

    bool is_cell(int l) const { return l > 0 ? cell[var_of(l)] > 0 : cell[var_of(l)] < 0; }

    size_t width(const IDs &of) const;

    void read(const Problem &p);

    static void finish(size_t count, const std::string &text, std::string &out);

    // The new rows go in front of those of earlier sets.
    void write(const Problem &p, const Set &s, size_t last, bool full, std::string &out, Clauses &front);

    Clause in_column(const Set &s, int name) const;

    // `front` has the columns of the sets, those of set i from at[i] on.
    bool join(Problem &p, const Clauses &front, const std::vector<size_t> &at, size_t total, std::string &out);
};

} // namespace GanakInt::finite_domain
