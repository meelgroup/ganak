// SPDX-License-Identifier: MIT

// Groups variables that exclude each other, then tries greedy orders of the groups from several starts.

#include "arrange.hpp"
#include "../circuit/binary_clauses.hpp"

#include <algorithm>
#include <numeric>
#include <unordered_set>

namespace GanakInt::finite_domain {

using circuit::Budget;
using circuit::pair_key;
using circuit::var_of;
using IDs = std::vector<int>;

IDs arrange(const circuit::Formula &f, Budget &budget) {
    std::unordered_set<uint64_t> pairs;
    for (const auto &row : f.clauses)
        if (row.size() == 2) pairs.insert(pair_key(-row[0], -row[1]));
    IDs group(f.n + 1, -1);
    std::vector<IDs> members;
    std::vector<size_t> longest(f.clauses.size());
    std::iota(longest.begin(), longest.end(), 0);
    std::stable_sort(longest.begin(), longest.end(),
                     [&](size_t a, size_t b) { return f.clauses[a].size() > f.clauses[b].size(); });
    for (bool exclusive : {true, false})
        for (size_t i : longest) {
            const auto &row = f.clauses[i];
            if (row.size() < (exclusive ? 2 : 3) || row.size() > 256) continue;
            budget.charge(row.size() * row.size());
            bool ok = std::all_of(row.begin(), row.end(), [&](int l) { return group[var_of(l)] < 0; });
            for (size_t a = 0; a < row.size() && ok && exclusive; ++a)
                for (size_t b = 0; b < a && ok; ++b) ok = pairs.count(pair_key(row[a], row[b]));
            if (!ok) continue;
            members.emplace_back();
            for (int l : row)
                if (group[var_of(l)] < 0) {
                    group[var_of(l)] = int(members.size()) - 1;
                    members.back().push_back(var_of(l));
                }
        }
    for (unsigned v = 1; v <= f.n; ++v)
        if (group[v] < 0) {
            group[v] = int(members.size());
            members.push_back({int(v)});
        }
    const size_t m = members.size();
    if (m > 4000) {
        IDs rank(f.n + 1);
        std::iota(rank.begin(), rank.end(), 0);
        return rank;
    }
    std::vector<IDs> near(m);
    for (const auto &row : f.clauses) {
        if (row.size() > 64) continue;
        budget.charge(row.size() * row.size());
        for (int a : row)
            for (int b : row)
                if (group[var_of(a)] != group[var_of(b)]) near[group[var_of(a)]].push_back(group[var_of(b)]);
    }
    for (auto &a : near) {
        std::sort(a.begin(), a.end());
        a.erase(std::unique(a.begin(), a.end()), a.end());
    }

    IDs best;
    double best_cost = 0;
    const size_t starts = std::min<size_t>(m, 1 + 2000000 / (m * m + 1));
    for (size_t s = 0; s < starts; ++s) {
        std::vector<char> placed(m), open(m);
        std::vector<unsigned> fresh(m); // neighbors neither placed nor open
        for (size_t i = 0; i < m; ++i) fresh[i] = unsigned(near[i].size());
        IDs order;
        size_t width = 0;
        double cost = 0;
        auto touch = [&](size_t x) {
            for (int y : near[x]) --fresh[y];
        };
        for (size_t step = 0; step < m; ++step) {
            budget.charge(m);
            size_t next = m;
            if (!step)
                next = s * m / starts;
            else {
                auto rate = [&](size_t i) { return std::pair(fresh[i] + !open[i], !open[i]); };
                for (size_t i = 0; i < m; ++i)
                    if (!placed[i] && (next == m || rate(i) < rate(next))) next = i;
            }
            placed[next] = 1;
            order.push_back(int(next));
            if (open[next])
                --width;
            else
                touch(next);
            open[next] = 0;
            for (int y : near[next])
                if (!placed[y] && !open[y]) {
                    open[y] = 1;
                    ++width;
                    touch(size_t(y));
                }
            cost += double(uint64_t(1) << std::min<size_t>(width, 60));
        }
        if (best.empty() || cost < best_cost) {
            best = order;
            best_cost = cost;
        }
    }
    IDs rank(f.n + 1);
    int at = 0;
    for (int g : best)
        for (int v : members[g]) rank[v] = ++at;
    return rank;
}

} // namespace GanakInt::finite_domain
