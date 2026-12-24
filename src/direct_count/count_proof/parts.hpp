// SPDX-License-Identifier: MIT

// Parts of a problem that share no variable, whatever its rows are, and the lines `p` that count them one after the
// other. Shared by the provers.

#pragma once
#include "../circuit/disjoint_sets.hpp"
#include "problem.hpp"

#include <algorithm>
#include <cassert>
#include <span>

namespace GanakInt::count_proof {

// Its tables are indexed by variable and all 0 between calls: clearing them for every small problem costs too much.
class Splitter {
    std::vector<int> parent, number;

    // Also when the budget runs out.
    struct Reset {
        Splitter &s;
        const std::vector<int> &used;
        ~Reset() { for (int v : used) s.parent[v] = s.number[v] = 0; }
    };

public:
    struct Groups {
        std::vector<size_t> of; // by row. Groups are numbered in the order of their first rows
        std::vector<std::vector<int>> vars; // by group, ascending
    };
    // each(i, f) calls f(v) for every variable of row i. There has to be one.
    template <class Each> Groups split(size_t rows, const Each &each) {
        std::vector<int> used, first(rows);
        const Reset reset{*this, used};
        auto root = [&](int v) { return circuit::find_root(parent, v); };
        for (size_t i = 0; i < rows; ++i) {
            each(i, [&](int v) {
                if (size_t(v) >= parent.size()) {
                    parent.resize(std::max(size_t(v) + 1, 2 * parent.size()));
                    number.resize(parent.size());
                }
                if (!parent[v]) {
                    used.push_back(v);
                    parent[v] = v;
                }
                if (!first[i]) first[i] = v;
                const int a = root(v), b = root(first[i]);
                parent[std::max(a, b)] = std::min(a, b);
            });
            assert(first[i]);
        }
        Groups r;
        for (int v : first) {
            int &id = number[root(v)];
            if (!id) {
                r.vars.emplace_back();
                id = int(r.vars.size());
            }
            r.of.push_back(size_t(id) - 1);
        }
        std::sort(used.begin(), used.end());
        for (int v : used) r.vars[size_t(number[root(v)]) - 1].push_back(v);
        return r;
    }
};

template <class Row> std::vector<ProblemOf<Row>> parts_of(const ProblemOf<Row> &p, Splitter::Groups groups) {
    std::vector<ProblemOf<Row>> parts(groups.vars.size());
    for (size_t k = 0; k < parts.size(); ++k) parts[k].vars = std::move(groups.vars[k]);
    for (size_t i = 0; i < p.rows.size(); ++i) parts[groups.of[i]].rows.push_back(p.rows[i]);
    return parts;
}

// Line `p` with the variables of these parts.
template <class Part> void write_part(std::string &out, std::span<Part> parts) {
    out += "p ";
    for (const auto &p : parts)
        for (int v : p.vars) word(out, uint64_t(v));
    out += "0\n";
}

// The product of the counts, in halves, so that the checker goes over every constraint only a few times.
// line(parts) writes line `p`, count(part, last) the tree of a part. Variables without constraints belong to the last.
template <class Part, class Line, class Count>
mpz_class product(std::span<Part> parts, const Line &line, const Count &count, bool last = true) {
    if (parts.size() == 1) return count(parts[0], last);
    const auto first = parts.first(parts.size() / 2);
    line(first);
    const mpz_class r = product(first, line, count, false);
    return r * product(parts.subspan(first.size()), line, count, last);
}

} // namespace GanakInt::count_proof
