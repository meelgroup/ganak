// SPDX-License-Identifier: MIT
// c++ -std=c++20 -O3 check_path.cpp -o check_path
// Input is the output of check_path_order.py. This independent transfer
// matrix fixes an entire vertex order before counting, retaining all
// partial paths crossing the boundary. All arithmetic checks overflow.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace {
using U = uint64_t;
U edges[64], all;
int size, start, finish;
U point(int v) { return U(1) << v; }
using Path = std::array<unsigned char,64>;

struct Plan {
    U done = 0, border = 0;
    double score = 0;
    Path order{};
};

// Beam search over prefixes. The two terminal positions initially
// form the endpoints of a virtual path outside the graph.
Path order() {
    std::vector<Plan> plans(1);
    plans[0].border = point(start) | point(finish);
    for (int step = 0; step < size; ++step) {
        std::unordered_map<U,Plan> candidates;
        for (auto &p : plans) for (U t = all ^ p.done; t; t &= t-1) {
            unsigned i = std::countr_zero(t);
            U next = p.done | point(i), cut = (p.border | edges[i]) & ~next;
            double cost = p.score + double(U(1) << std::min(62,2*std::popcount(cut)));
            auto &q = candidates[next];
            if (q.done && q.score <= cost) continue;
            q = {next,cut,cost,p.order};
            q.order[step] = i;
        }
        plans.clear();
        for (auto &[k,p] : candidates) plans.push_back(p);
        auto less = [](auto &a, auto &b) { return a.score == b.score ? a.done < b.done : a.score < b.score; };
        if (plans.size() > 256) {
            std::nth_element(plans.begin(),plans.begin()+256,plans.end(),less);
            plans.resize(256);
        }
    }
    return plans.front().order;
}

struct State {
    Path other;
    U full = 0;
    bool operator==(const State &) const = default;
};
struct Hash {
    size_t operator()(const State &s) const {
        U key = s.full;
        for (unsigned i = 0; i < 64; i += 8) {
            U word;
            std::memcpy(&word,s.other.data()+i,8);
            key = (key ^ word) * 0x9e3779b97f4a7c15ULL;
            key ^= key >> 27;
        }
        return key;
    }
};
void add(U &a, U b) {
    if (a+b < a) throw std::overflow_error("count");
    a += b;
}

bool feasible(const State &s) {
    U remaining = all ^ s.full;
    if (std::popcount(remaining) <= 2) return true;
    for (U t = remaining; t; t &= t-1) {
        int i = std::countr_zero(t);
        U choices = edges[i] & remaining & ~point(s.other[i]);
        if (!choices || (s.other[i] == i && std::has_single_bit(choices))) return false;
    }
    return true;
}

U solve() {
    State initial;
    std::iota(initial.other.begin(),initial.other.end(),0);
    initial.other[start] = finish;
    initial.other[finish] = start;
    std::unordered_map<State,U,Hash> table, next;
    table.emplace(initial,1);
    U total = 0, entries = 0;
    for (int vertex : order()) {
        entries += table.size();
        next.clear();
        for (const auto &[state,ways] : table) {
            auto extend = [&](auto &self, const State &s, U candidates) -> void {
                if (s.full & point(vertex)) {
                    if (feasible(s)) add(next[s],ways);
                    return;
                }
                while (candidates) {
                    int j = std::countr_zero(candidates);
                    candidates &= candidates-1;
                    int a = s.other[vertex], b = s.other[j];
                    if (a == j) {
                        if ((s.full | point(vertex) | point(j)) == all) add(total,ways);
                        continue;
                    }
                    State r = s;
                    if (a != vertex) r.full |= point(vertex);
                    if (b != j) r.full |= point(j);
                    r.other[vertex] = vertex;
                    r.other[j] = j;
                    r.other[a] = b;
                    r.other[b] = a;
                    self(self,r,candidates);
                }
            };
            extend(extend,state,edges[vertex] & ~state.full);
        }
        table.swap(next);
    }
    std::cerr << entries << " frontier entries\n";
    return total;
}
} // namespace

int main() {
    int m;
    if (!(std::cin >> size >> m >> start >> finish) || size < 2 || size > 63 ||
        start < 0 || finish < 0 || start >= size || finish >= size || start == finish) return 1;
    all = point(size)-1;
    for (int k = 0; k < m; ++k) {
        int i,j;
        if (!(std::cin >> i >> j) || i < 0 || j < 0 || i >= size || j >= size || i == j) return 1;
        edges[i] |= point(j);
        edges[j] |= point(i);
    }
    std::cout << solve() << '\n';
}
