// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/formula.hpp"
#include <bit>
#include <set>
#include <utility>

namespace GanakInt::layer_bound {
using circuit::Budget;
using Demand = std::pair<int, int>;
using State = std::vector<Demand>;
struct Decline {};

// Lower requirements (a,b) on the fewest input ones that can make a
// particular wire true, and the fewest zeros that can make it false.
// Necessary conditions on any monotone wire at depth d:
//   a+b <= n+1 (the forbidden Hamming slices cannot overlap),
//   ceil(log2 a) + ceil(log2 b) <= d.
// For the latter, an AND requires both inputs to have false cost >= b.
// By induction each has true cost <= 2^(d-1-ceil(log2 b)), and the union
// of their true certificates forces the AND. OR is dual.
inline bool possible(int n, int d, int a, int b) {
    return a + b <= n + 1 &&
           int(std::bit_width(unsigned(a - 1)) + std::bit_width(unsigned(b - 1))) <= d;
}

class Backward {
    int width;
    Budget &budget;
    std::set<State> next;
    State chosen;

    void predecessors(State &todo, int d) {
        budget.charge(1 + todo.size());
        if (todo.empty()) {
            State row = chosen;
            std::sort(row.begin(), row.end());
            next.insert(std::move(row));
            if (next.size() * (width + 8) > (1U << 20)) throw Decline{};
            return;
        }
        auto first = todo.back();
        todo.pop_back();
        if (possible(width, d, first.first, first.second)) {
            chosen.push_back(first);
            predecessors(todo, d);
            chosen.pop_back();
        }
        for (size_t i = 0; i < todo.size(); ++i) {
            if (i && todo[i] == todo[i-1]) continue;
            auto other = todo[i];
            todo.erase(todo.begin() + i);
            compare(todo, d, first, other);
            if (first != other) compare(todo, d, other, first);
            todo.insert(todo.begin() + i, other);
        }
        todo.push_back(first);
    }

    void compare(State &todo, int d, Demand high, Demand low) {
        auto [x,y] = high; // OR
        auto [z,w] = low;  // AND
        budget.charge();
        // Both predecessors already meet (x,w). If these dominate all
        // demands the pass-through case covers this matching.
        if (x >= z && y <= w) return;
        // On slices n+1-y through z-1 the two incoming bits differ.
        // If this includes two consecutive slices, their union (and the
        // entire interval) is connected by single-bit changes. Monotonicity
        // prevents switching from 01 to 10 along any such edge. The wire
        // that is true remains true at higher weights, the other remains
        // false at lower weights. Thus one predecessor meets (x,y) and
        // the other meets (z,w) without comparing, up to permutation.
        if (z + y > width + 2) return;
        // The two true costs sum to at least z, the false costs to at
        // least y. Distribute every necessary increment in all ways.
        int da = std::max(0, z - 2*x), db = std::max(0, y - 2*w);
        for (int i = 0; i <= da; ++i) {
            for (int j = 0; j <= db; ++j) {
                budget.charge();
                Demand a{x+i, w+j}, b{x+da-i, w+db-j};
                if (b < a || !possible(width,d,a.first,a.second) ||
                    !possible(width,d,b.first,b.second)) continue;
                chosen.push_back(a);
                chosen.push_back(b);
                predecessors(todo, d);
                chosen.pop_back();
                chosen.pop_back();
            }
        }
    }

public:
    Backward(int n, Budget &b) : width(n), budget(b) {}

    bool impossible(int depth, circuit::Clause &sizes) {
        // Bound recursion by one machine word of wire positions.
        if (width < 2 || width > 64 || depth < 0) return false;
        int k = std::bit_width(unsigned(width-1));
        // A bitonic sorting network on the next power of two suffices
        // (dummy constants just induce bypasses and a wire permutation).
        if (depth >= k * (k+1) / 2) return false;
        State sorted;
        for (int a = 1; a <= width; ++a) sorted.emplace_back(a, width+1-a);
        std::set<State> current{sorted};
        for (int d = depth-1; d >= 0; --d) {
            next.clear();
            for (State row : current) predecessors(row, d);
            sizes.push_back(int(next.size()));
            if (next.empty()) return true;
            current.swap(next);
        }
        return false;
    }
};
} // namespace GanakInt::layer_bound
