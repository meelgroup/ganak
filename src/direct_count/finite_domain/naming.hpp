// SPDX-License-Identifier: MIT

// Names for the variables of a problem that do not depend on its own names or order, so that problems that are the same
// up to renaming become one lemma, and symmetries are found.

#pragma once
#include "../count_proof/problem.hpp"

#include <algorithm>
#include <cstdint>
#include <vector>

namespace GanakInt::finite_domain {

using circuit::Budget;
using circuit::Clause;
using circuit::var_of;
using count_proof::Problem;
using Hash = uint64_t;
using IDs = std::vector<int>;

inline Hash mix(Hash x) {
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// The clauses by position of their variables: literal 2i or 2i+1 is variable i or its negation.
struct Grid {
    const Problem &p;
    Budget &budget;
    size_t n;
    std::vector<int> lits, in_rows;
    std::vector<size_t> ends{0}, first; // of the rows in `lits`, and of the literals in `in_rows`

    Grid(const Problem &problem, Budget &work) : p(problem), budget(work), n(p.vars.size()), first(2 * n + 2) {
        std::vector<int> index(size_t(p.vars.back()) + 1);
        for (size_t i = 0; i < n; ++i) index[p.vars[i]] = int(i);
        for (const auto &row : p.rows) {
            for (int lit : row) {
                lits.push_back(2 * index[var_of(lit)] + (lit < 0));
                ++first[lits.back() + 2];
            }
            ends.push_back(lits.size());
        }
        for (size_t l = 2; l < first.size(); ++l) first[l] += first[l - 1];
        in_rows.resize(lits.size());
        for (size_t r = 0; r < p.rows.size(); ++r)
            for (size_t i = ends[r]; i < ends[r + 1]; ++i) in_rows[first[lits[i] + 1]++] = int(r);
        budget.charge(4 * lits.size() + n);
    }

    size_t place(int lit) const {
        const auto at = std::lower_bound(p.vars.begin(), p.vars.end(), var_of(lit)) - p.vars.begin();
        return 2 * size_t(at) + (lit < 0);
    }
};

// Colors of literals that do not depend on names or order, made finer until each literal has
// its own. Choices between literals of the same color are not all tried: if they are not
// symmetric, equal problems can look different. That costs lemmas, never correctness.
class Naming {
  public:
    explicit Naming(const Grid &grid);

    Hash color_of(int lit) const { return classes[of[g->place(lit)]].color; }
    void single_out(int lit) { mark(int(g->place(lit))); }

    // images[i - 1] is the literal that gets the name i.
    void finish(IDs &images);

    // The renamed problem, after finish().
    Problem problem() const;

    // Of the renamed rows, whatever their order.
    Hash fingerprint() const;

  private:
    struct Class {
        Hash color;
        size_t size;
    };
    const Grid *g;
    std::vector<int> of; // class of a literal
    std::vector<Class> classes;
    IDs name;
    Hash marks = 0;

    void refine(std::vector<int> changed);

    void mark(int l);

    // The first literal of a smallest class.
    int pick() const;
};

} // namespace GanakInt::finite_domain
