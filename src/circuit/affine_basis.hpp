// SPDX-License-Identifier: MIT
#pragma once
#include "affine_forms.hpp"

#include <algorithm>
#include <iterator>

namespace GanakInt::circuit::affine {

struct Limit {};
struct Inconsistent {};

// Sparse echelon basis for equations f = 0. The largest variable in
// each nonempty row is its pivot. Insertion never modifies older rows,
// so a branch can undo exactly the pivots it added.
class Basis {
    std::vector<Form> rows;
    std::vector<int> trail;
    Clause scratch;
    size_t entries = 0;
    Budget &budget;

    void eliminate(Form &f, const Form &pivot) {
        budget.charge(f.vars.size() + pivot.vars.size());
        scratch.clear();
        std::set_symmetric_difference(f.vars.begin(), f.vars.end(), pivot.vars.begin(),
                                      pivot.vars.end(), std::back_inserter(scratch));
        f.vars.swap(scratch);
        f.constant ^= pivot.constant;
    }

public:
    Basis(unsigned n, Budget &b) : rows(n + 1), budget(b) {}

    size_t rank() const { return trail.size(); }
    const Form &row(unsigned pivot) const { return rows[pivot]; }

    // Only eliminate variables above stop. On failure return the reduced
    // form in f. A constant is a contradiction for an equation if it is
    // one, but a constant observation adds no projected dimension.
    bool insert(Form &f, int stop = 0) {
        while (!f.vars.empty() && f.vars.back() > stop) {
            Form &pivot = rows[f.vars.back()];
            if (pivot.vars.empty()) {
                entries += f.vars.size();
                if (entries > 4000000)
                    throw Limit{};
                trail.push_back(f.vars.back());
                pivot = std::move(f);
                return true;
            }
            eliminate(f, pivot);
        }
        return false;
    }

    bool add(Form f) {
        if (insert(f))
            return true;
        if (f.constant)
            throw Inconsistent{};
        return false;
    }

    // Express f in the free coordinates, including when a nonpivot
    // variable precedes a pivot in descending order.
    Form reduce(Form f) {
        Clause free;
        while (!f.vars.empty()) {
            const auto &pivot = rows[f.vars.back()];
            if (pivot.vars.empty()) {
                free.push_back(f.vars.back());
                f.vars.pop_back();
            } else
                eliminate(f, pivot);
        }
        f.vars.assign(free.rbegin(), free.rend());
        return f;
    }

    void undo(size_t rank) {
        for (; trail.size() > rank; trail.pop_back()) {
            auto &pivot = rows[trail.back()];
            entries -= pivot.vars.size();
            pivot = {};
        }
    }
};

} // namespace GanakInt::circuit::affine
