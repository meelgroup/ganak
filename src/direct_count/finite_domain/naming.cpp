// SPDX-License-Identifier: MIT

// Refines colors of the literals until each has its own, and names the variables in the order of the colors.

#include "naming.hpp"

#include <numeric>
#include <tuple>

namespace GanakInt::finite_domain {

Naming::Naming(const Grid &grid) : g(&grid), of(2 * g->n), classes{{1, 2 * g->n}} {
    std::vector<int> all(2 * g->n);
    std::iota(all.begin(), all.end(), 0);
    refine(std::move(all));
}

void Naming::finish(IDs &images) {
    while (classes.size() < 2 * g->n) mark(pick());
    std::vector<std::pair<Hash, int>> order(g->n);
    for (int i = 0; i < int(g->n); ++i) {
        const Hash yes = classes[of[2 * i]].color, no = classes[of[2 * i + 1]].color;
        order[i] = {std::max(yes, no), 2 * i + (no > yes)};
    }
    std::sort(order.begin(), order.end());
    name.resize(2 * g->n);
    images.resize(g->n);
    for (size_t i = 0; i < g->n; ++i) {
        const int l = order[i].second;
        name[l] = int(i) + 1;
        name[l ^ 1] = -int(i) - 1;
        images[i] = (l & 1) ? -g->p.vars[l / 2] : g->p.vars[l / 2];
    }
    g->budget.charge(8 * g->n);
}

Problem Naming::problem() const {
    Problem r;
    r.vars.resize(g->n);
    std::iota(r.vars.begin(), r.vars.end(), 1);
    for (size_t row = 0; row + 1 < g->ends.size(); ++row) {
        Clause c;
        for (size_t i = g->ends[row]; i < g->ends[row + 1]; ++i) c.push_back(name[g->lits[i]]);
        std::sort(c.begin(), c.end());
        c.erase(std::unique(c.begin(), c.end()), c.end());
        r.rows.push_back(std::move(c));
    }
    std::sort(r.rows.begin(), r.rows.end());
    r.rows.erase(std::unique(r.rows.begin(), r.rows.end()), r.rows.end());
    g->budget.charge(10 * g->lits.size());
    return r;
}

Hash Naming::fingerprint() const {
    Hash all = 0;
    for (size_t row = 0; row + 1 < g->ends.size(); ++row) {
        Hash h = 0;
        for (size_t i = g->ends[row]; i < g->ends[row + 1]; ++i) h += mix(Hash(int64_t(name[g->lits[i]])));
        all += mix(h);
    }
    g->budget.charge(g->lits.size());
    return all;
}

void Naming::refine(std::vector<int> changed) {
    std::vector<char> row_seen(g->ends.size()), lit_seen(2 * g->n);
    std::vector<Hash> sum(2 * g->n);
    std::vector<int> rows, touched;
    while (!changed.empty() && classes.size() < 2 * g->n) {
        uint64_t work = 0;
        rows.clear();
        touched.clear();
        const auto touch = [&](int l) {
            if (!lit_seen[l]) {
                lit_seen[l] = 1;
                touched.push_back(l);
            }
        };
        for (int l : changed) {
            touch(l ^ 1);
            sum[l ^ 1] += mix(classes[of[l]].color + 7);
            work += g->first[l + 1] - g->first[l];
            for (size_t i = g->first[l]; i < g->first[l + 1]; ++i) {
                const int r = g->in_rows[i];
                if (!row_seen[r]) {
                    row_seen[r] = 1;
                    rows.push_back(r);
                }
            }
        }
        for (int r : rows) {
            row_seen[r] = 0;
            Hash h = 0;
            const size_t from = g->ends[r], to = g->ends[r + 1];
            for (size_t i = from; i < to; ++i) h += mix(classes[of[g->lits[i]]].color);
            h = mix(h + (to - from));
            for (size_t i = from; i < to; ++i) {
                touch(g->lits[i]);
                sum[g->lits[i]] += h;
            }
            work += 2 * (to - from);
        }
        std::vector<std::tuple<Hash, Hash, int>> order;
        for (int l : touched) {
            order.emplace_back(classes[of[l]].color, sum[l], l);
            lit_seen[l] = 0;
            sum[l] = 0;
        }
        std::sort(order.begin(), order.end());
        g->budget.charge(work + 8 * order.size() + g->n / 8);
        changed.clear();
        for (size_t i = 0, j; i < order.size(); i = j) {
            const int old = of[std::get<2>(order[i])];
            // Runs of the same new color, the longest keeps the old one if nothing else does.
            std::vector<std::pair<size_t, size_t>> runs;
            for (j = i; j < order.size() && std::get<0>(order[j]) == std::get<0>(order[i]); ++j)
                if (j == i || std::get<1>(order[j]) != std::get<1>(order[j - 1]))
                    runs.emplace_back(j, 1);
                else
                    ++runs.back().second;
            size_t keeps = runs.size();
            if (j - i == classes[old].size) {
                keeps = 0;
                for (size_t k = 1; k < runs.size(); ++k)
                    if (runs[k].second > runs[keeps].second) keeps = k;
            }
            for (size_t k = 0; k < runs.size(); ++k) {
                if (k == keeps) continue;
                const auto [at, size] = runs[k];
                classes[old].size -= size;
                classes.push_back({mix(std::get<0>(order[at]) + 3 * mix(std::get<1>(order[at]))), size});
                for (size_t x = at; x < at + size; ++x) {
                    const int l = std::get<2>(order[x]);
                    of[l] = int(classes.size()) - 1;
                    changed.push_back(l);
                }
            }
        }
    }
}

void Naming::mark(int l) {
    const Hash color = mix(classes[of[l]].color + ++marks);
    if (classes[of[l]].size == 1) {
        classes[of[l]].color = color;
        return refine({l});
    }
    --classes[of[l]].size;
    of[l] = int(classes.size());
    classes.push_back({color, 1});
    refine({l});
}

int Naming::pick() const {
    int best = -1;
    for (int i = 0; i < int(classes.size()); ++i) {
        const auto &c = classes[i];
        if (c.size > 1 && (best < 0 || std::pair(c.size, c.color) < std::pair(classes[best].size, classes[best].color)))
            best = i;
    }
    g->budget.charge(classes.size());
    return int(std::find(of.begin(), of.end(), best) - of.begin());
}

} // namespace GanakInt::finite_domain
