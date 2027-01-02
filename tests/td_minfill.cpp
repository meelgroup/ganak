// SPDX-License-Identifier: MIT
#include "src/td_minfill.hpp"
#include <cstdlib>
#include <limits>
#include <random>
#include <set>

using namespace GanakInt;
namespace {
void require(bool ok) {
    if (!ok) std::abort();
}

using Graph = std::vector<std::vector<int>>;
void edge(Graph &g, int a, int b) {
    if (a == b) return;
    for (int x : g[a])
        if (x == b) return;
    g[a].push_back(b);
    g[b].push_back(a);
}

const int no_bound = std::numeric_limits<int>::max();
const int64_t no_limit = std::numeric_limits<int64_t>::max();

// A tree decomposition: a tree over the bags, every node and edge inside a bag,
// and the bags holding a node connected in the tree.
void valid(const Graph &g, const minfill::TD &td) {
    const int n = g.size(), bags = td.bags.size();
    require(bags >= 1 && (int)td.edges.size() == bags - 1);
    std::vector<std::vector<int>> tree(bags);
    for (auto [a, b] : td.edges) {
        require(a != b && a >= 0 && b >= 0 && a < bags && b < bags);
        tree[a].push_back(b);
        tree[b].push_back(a);
    }
    int max_bag = 0;
    std::vector<std::vector<int>> bags_of(n);
    for (int i = 0; i < bags; i++) {
        require(std::is_sorted(td.bags[i].begin(), td.bags[i].end()));
        require(std::adjacent_find(td.bags[i].begin(), td.bags[i].end()) == td.bags[i].end());
        max_bag = std::max<int>(max_bag, td.bags[i].size());
        for (int v : td.bags[i]) {
            require(v >= 0 && v < n);
            bags_of[v].push_back(i);
        }
        // merged: no bag is inside a neighbour
        for (int j : tree[i])
            require(!std::includes(td.bags[j].begin(), td.bags[j].end(), td.bags[i].begin(), td.bags[i].end()));
    }
    require(max_bag == td.max_bag);
    for (int v = 0; v < n; v++) {
        require(!bags_of[v].empty());
        for (int x : g[v]) {
            bool together = false;
            for (int i : bags_of[v]) together |= std::binary_search(td.bags[i].begin(), td.bags[i].end(), x);
            require(together);
        }
        // the bags of v, walked inside themselves from the first, are all reached
        std::set<int> mine(bags_of[v].begin(), bags_of[v].end()), seen{bags_of[v][0]};
        std::vector<int> todo{bags_of[v][0]};
        while (!todo.empty()) {
            int b = todo.back();
            todo.pop_back();
            for (int c : tree[b])
                if (mine.count(c) && seen.insert(c).second) todo.push_back(c);
        }
        require(seen.size() == mine.size());
    }
    // n-1 edges and connected: a tree
    std::vector<char> seen(bags, 0);
    std::vector<int> todo{0};
    seen[0] = 1;
    int reached = 0;
    while (!todo.empty()) {
        int b = todo.back();
        todo.pop_back();
        reached++;
        for (int c : tree[b])
            if (!seen[c]) seen[c] = 1, todo.push_back(c);
    }
    require(reached == bags);
}

// Min-fill with every fill-in recounted from scratch at every step, and the
// same tie-breaks: its largest bag.
int reference(const Graph &g, uint64_t seed) {
    const int n = g.size();
    std::vector<std::set<int>> adj(n);
    for (int v = 0; v < n; v++) adj[v].insert(g[v].begin(), g[v].end());
    std::mt19937 rng(seed);
    std::vector<uint32_t> prio(n);
    for (auto &p : prio) p = rng();
    std::vector<char> gone(n, 0);
    int max_bag = 0;
    for (int step = 0; step < n; step++) {
        int best = -1;
        long best_fill = 0;
        for (int v = 0; v < n; v++) {
            if (gone[v]) continue;
            long fill = 0;
            for (int a : adj[v])
                for (int b : adj[v])
                    if (a < b && !adj[a].count(b)) fill++;
            if (best == -1 || fill < best_fill ||
                (fill == best_fill && (adj[v].size() < adj[best].size() ||
                                       (adj[v].size() == adj[best].size() && prio[v] < prio[best]))))
                best = v, best_fill = fill;
        }
        max_bag = std::max<int>(max_bag, adj[best].size() + 1);
        for (int a : adj[best]) {
            adj[a].erase(best);
            for (int b : adj[best])
                if (a != b) adj[a].insert(b);
        }
        adj[best].clear();
        gone[best] = 1;
    }
    return max_bag;
}

minfill::TD decompose(const Graph &g, uint64_t seed = 1) {
    minfill::TD td;
    int64_t work = 0;
    require(minfill::run(g, seed, no_bound, no_limit, work, td));
    require(work > 0);
    valid(g, td);
    return td;
}
} // namespace

int main() {
    // Chordal graphs: min-fill is exact on them.
    {
        Graph path(50), clique(9), tree(64);
        for (int i = 0; i + 1 < 50; i++) edge(path, i, i + 1);
        for (int i = 0; i < 9; i++)
            for (int j = i + 1; j < 9; j++) edge(clique, i, j);
        for (int i = 1; i < 64; i++) edge(tree, i, (i - 1) / 2);
        require(decompose(path).max_bag == 2);
        require(decompose(tree).max_bag == 2);
        auto td = decompose(clique);
        require(td.max_bag == 9 && td.bags.size() == 1);
        // k-trees: every new node joins a k-clique
        std::mt19937 rng(7);
        for (int k = 1; k <= 6; k++) {
            Graph g(70 + k);
            std::vector<std::vector<int>> cliques;
            std::vector<int> first;
            for (int i = 0; i < k; i++) {
                for (int j = 0; j < i; j++) edge(g, i, j);
                first.push_back(i);
            }
            cliques.push_back(first);
            for (int v = k; v < (int)g.size(); v++) {
                auto c = cliques[rng() % cliques.size()];
                for (int x : c) edge(g, v, x);
                for (int drop = 0; drop < k; drop++) {
                    auto d = c;
                    d[drop] = v;
                    cliques.push_back(d);
                }
            }
            for (int seed = 1; seed <= 3; seed++) require(decompose(g, seed).max_bag == k + 1);
        }
    }
    // Cycle: width 2. Grid: at least the side, and min-fill stays near it.
    {
        Graph cycle(40);
        for (int i = 0; i < 40; i++) edge(cycle, i, (i + 1) % 40);
        require(decompose(cycle).max_bag == 3);
        const int side = 7;
        Graph grid(side * side);
        for (int r = 0; r < side; r++)
            for (int c = 0; c < side; c++) {
                if (c + 1 < side) edge(grid, r * side + c, r * side + c + 1);
                if (r + 1 < side) edge(grid, r * side + c, (r + 1) * side + c);
            }
        int best = no_bound;
        for (int seed = 1; seed <= 8; seed++) best = std::min(best, decompose(grid, seed).max_bag);
        require(best >= side + 1 && best <= side + 3);
    }
    // Several components, isolated nodes, a single node.
    {
        Graph g(30);
        for (int i = 0; i < 9; i++) edge(g, i, (i + 1) % 10);
        for (int i = 12; i < 20; i++)
            for (int j = i + 1; j < 20; j++) edge(g, i, j);
        edge(g, 25, 26);
        auto td = decompose(g);
        require(td.max_bag == 8);
        require(decompose(Graph(1)).bags.size() == 1);
        require(decompose(Graph(5)).max_bag == 1);
    }
    // Random graphs: valid, the same for the same seed, and the two limits hold.
    std::mt19937 rng(1);
    for (int round = 0; round < 400; round++) {
        const int n = 2 + rng() % 90;
        Graph g(n);
        const int edges = rng() % (3 * n);
        for (int i = 0; i < edges; i++) edge(g, rng() % n, rng() % n);
        if (round % 3 == 0) // a few dense spots
            for (int i = 0; i < 12; i++) edge(g, rng() % std::min(n, 8), rng() % std::min(n, 8));
        const auto td = decompose(g, round);
        const auto again = decompose(g, round);
        require(td.bags == again.bags && td.edges == again.edges);
        require(td.max_bag == reference(g, round));

        minfill::TD out;
        int64_t work = 0;
        // a bag as large as the bound is refused, one below it is not
        require(!minfill::run(g, round, td.max_bag, no_limit, work, out));
        require(out.bags.empty());
        require(minfill::run(g, round, td.max_bag + 1, no_limit, work, out));
        require(out.max_bag == td.max_bag);
        work = 0;
        require(!minfill::run(g, round, no_bound, 0, work, out) || n == 0);
    }
    return 0;
}
