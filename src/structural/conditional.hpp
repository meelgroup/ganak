// SPDX-License-Identifier: MIT
#pragma once
#include "bit_sets.hpp"
#include <array>
#include <algorithm>
#include <cstdlib>
// Exact-one rows with arbitrary overlap. The signed active literal for each
// variable is inferred from the clauses. Binary conflicts certify every row.
// When an antecedent becomes true, add the remaining implication to a
// reversible trail. A choice for each row forces every unchosen entry off.
namespace Structural::conditional {
using bits::Budget;
using bits::Stop;
using bits::Word;
using Set = bits::Set<16>;
struct Counter {
    struct Side {
        int b, c;
    };
    int n;
    Budget time;
    std::vector<Set> conflict;
    std::vector<Set> rows;
    std::vector<std::vector<Side>> condition;
    std::vector<std::vector<int>> forward, back;
    std::vector<Side> trail;
    Word nodes = 0;
    size_t entries = 0;
    // One propagated literal can touch many more clauses than one branch.
    void scan(size_t work) {
        entries += work;
        if (entries >= 4096) {
            entries = 0;
            time.check();
        }
    }
    Counter(int n_, const Clauses& clauses, Budget t)
        : n(n_), time(t), conflict(n), condition(n), forward(n), back(n) {
        std::vector<int> sign(n);
        size_t visited = 0;
        for (const auto& row : clauses) {
            if (!(++visited & 4095)) time.check();
            for (int x : row)
                if (!x || x > n || x < -n) throw Stop{};
            if (row.size() < 4) continue;
            if (rows.size() >= 256 || row.size() > 128) throw Stop{};
            auto& mask = rows.emplace_back();
            for (int x : row) {
                int v = std::abs(x) - 1;
                if (sign[v] && sign[v] != x) throw Stop{};
                sign[v] = x;
                mask.add(v);
            }
        }
        // A clause of length three may be an obligation or an implication.
        // Infer extra obligations only with all three pair exclusions present.
        // A conflicting orientation is harmless. Leave the clause to the
        // implication compiler, which will decline if no exact reading exists.
        if (std::find(sign.begin(), sign.end(), 0) != sign.end()) {
            using PairSet = bits::Set<32>;
            std::vector<PairSet> exclusions(2 * n);
            auto slot = [](int x) { return 2 * (std::abs(x) - 1) + (x < 0); };
            for (const auto& row : clauses)
                if (row.size() == 2) {
                    int a = slot(-row[0]), b = slot(-row[1]);
                    exclusions[a].add(b);
                    exclusions[b].add(a);
                }
            for (const auto& row : clauses)
                if (row.size() == 3) {
                    int a = slot(row[0]), b = slot(row[1]), c = slot(row[2]);
                    if (!exclusions[a].has(b) || !exclusions[a].has(c) || !exclusions[b].has(c))
                        continue;
                    if (std::any_of(row.begin(), row.end(), [&](int x) {
                            int s = sign[std::abs(x) - 1];
                            return s && s != x;
                        }))
                        continue;
                    for (int x : row) sign[std::abs(x) - 1] = x;
                }
        }
        if (std::find(sign.begin(), sign.end(), 0) != sign.end()) throw Stop{};
        for (const auto& row : clauses)
            if (row.size() < 4) {
                if (row.size() == 3 && std::all_of(row.begin(), row.end(),
                                                   [&](int x) { return sign[std::abs(x) - 1] == x; })) {
                    if (rows.size() >= 256) throw Stop{};
                    auto& mask = rows.emplace_back();
                    for (int x : row) mask.add(std::abs(x) - 1);
                    continue; // pairwise conflicts verified below for every row
                }
                if (!(++visited & 4095)) time.check();
                int a = -1, b = -1, z = -1;
                for (int x : row) {
                    int v = std::abs(x) - 1;
                    if (x == sign[v]) {
                        if (z != -1) throw Stop{};
                        z = v;
                    } else if (a < 0)
                        a = v;
                    else if (b < 0)
                        b = v;
                    else
                        throw Stop{};
                }
                if (a < 0) throw Stop{};
                if (b < 0) {
                    if (z < 0) throw Stop{};
                    forward[a].push_back(z);
                    back[z].push_back(a);
                } else if (z < 0) {
                    conflict[a].add(b);
                    conflict[b].add(a);
                } else {
                    condition[a].push_back({b, z});
                    condition[b].push_back({a, z});
                }
            }
        for (const Set& row : rows)
            for (Set s = row; s.any();) {
                int a = s.take();
                if ((s - conflict[a]).any()) throw Stop{};
            }
        bool again = true;
        while (again) {
            time.check();
            again = false;
            for (int v = 0; v < n; ++v)
                for (auto [b, c] : condition[v]) {
                    if (!(++visited & 16383)) time.check();
                    if (!conflict[v].has(b) && (conflict[v].has(c) || conflict[b].has(c))) {
                        conflict[v].add(b);
                        conflict[b].add(v);
                        again = true;
                    }
                }
        }
        for (int v = 0; v < n; ++v) {
            auto& cs = condition[v];
            cs.erase(std::remove_if(cs.begin(), cs.end(), [&](Side e) { return conflict[v].has(e.b); }),
                     cs.end());
        }
    }
    bool propagate(Set& yes, Set& avail, Set on) {
        Set off;
        while (on.any() || off.any()) {
            if (off.any()) {
                if ((yes & off).any() || (on & off).any()) return false;
                Set kill = off & avail;
                avail = avail - kill;
                off = {};
                for (int i = 0; i < 16; ++i)
                    for (Word w = kill.data[i]; w; w &= w - 1) {
                        int v = 64 * i + std::countr_zero(w);
                        scan(back[v].size());
                        for (int u : back[v])
                            if (avail.has(u)) off.add(u);
                    }
                continue;
            }
            int v = on.take();
            if (!avail.has(v)) return false;
            if (yes.has(v)) continue;
            yes.add(v);
            scan(forward[v].size());
            for (int u : forward[v])
                if (!yes.has(u)) on.add(u);
            off |= conflict[v] & avail;
            scan(condition[v].size());
            for (auto [b, c] : condition[v]) {
                if (!avail.has(b) || off.has(b) || yes.has(c)) continue;
                if (yes.has(b))
                    on.add(c);
                else if (!avail.has(c) || off.has(c))
                    off.add(b);
                else {
                    forward[b].push_back(c);
                    back[c].push_back(b);
                    trail.push_back({b, c});
                }
            }
        }
        return true;
    }
    void undo(size_t top) {
        scan(trail.size() - top);
        while (trail.size() > top) {
            auto [b, c] = trail.back();
            trail.pop_back();
            forward[b].pop_back();
            back[c].pop_back();
        }
    }
    Word count(Set yes, Set avail, Set on) {
        if ((++nodes & 1023) == 0) time.check();
        Set best;
        for (;;) {
            if (!propagate(yes, avail, on)) return 0;
            on = {};
            int width = 129;
            for (const auto& row : rows) {
                if ((row & yes).any()) continue;
                Set live = row & avail;
                int k = live.size();
                if (!k) return 0;
                if (k == 1) on |= live;
                if (k < width) {
                    best = live;
                    width = k;
                }
            }
            if (width == 129) return 1;
            if (width > 1) break;
        }
        size_t top = trail.size();
        Word total = 0;
        while (best.any()) {
            Set pick;
            pick.add(best.take());
            bits::checked_add(total, count(yes, avail, pick));
            undo(top);
        }
        return total;
    }
    Result run(std::string& detail) {
        trail.reserve(4096);
        for (auto& row : forward) row.reserve(8);
        for (auto& row : back) row.reserve(8);
        Set avail;
        for (int i = 0; i < n; ++i) avail.add(i);
        try {
            Word z = count({}, avail, {});
            mpz_class answer = bits::as_integer(z);
            detail = "rows " + std::to_string(rows.size()) + " nodes " + std::to_string(nodes);
            return answer;
        } catch (Stop&) {
            detail = "stopped after " + std::to_string(nodes) + " nodes";
            throw;
        }
    }
};
inline Result solve(unsigned n, const Clauses& cs, Deadline end, std::string& detail) try {
    if (n < 3 || n > 1024 || cs.empty() || cs.size() > 200000 || std::chrono::steady_clock::now() >= end)
        return {};
    return bits::on_support(n, cs, {end}, [&](unsigned vars, const Clauses& clauses) -> Result {
        if (vars < 3) return {};
        return Counter(int(vars), clauses, {end}).run(detail);
    });
} catch (const Stop&) {
    return {};
} catch (const std::bad_alloc&) {
    return {};
}
} // namespace Structural::conditional
