// Simulated annealing over static elimination orders for arbitrary binary CNF.
// Only the schedule changes. The cost estimates below never enter a count.
#define RESIDUAL_LIBRARY
#include "residual.cpp"
#include <random>
#include <cmath>
#include <numeric>
using namespace std;
template <int W> struct Search {
    using B = Bits<W>;
    mt19937 rng;
    int n = 0, mode;
    B universe;
    array<B, W * 64> neigh{}, dep{}, polar[2]{};
    array<int, W * 64> root{};
    array<B, W * 64> members{}, edges{};
    vector<vector<int>> adj;
    int get(int i) {
        while (i != root[i]) {
            root[i] = root[root[i]];
            i = root[i];
        }
        return i;
    }
    Search(const Binary &a, int seed, int m) : rng(seed), n(a.live.size()), mode(m), adj(n) {
        vector<int> mp(a.n, -1);
        for (int i = 0; i < n; i++) {
            mp[a.live[i]] = i;
            universe.set(i);
        }
        for (int i = 0; i < n; i++) {
            int v = a.live[i];
            for (int y : a.graph[v])
                if (mp[y] >= 0)
                    neigh[i].set(mp[y]);
            B copy = neigh[i];
            while (copy.any()) {
                adj[i].push_back(copy.first());
                copy.clear(copy.first());
            }
            for (int j : {0, 1}) {
                for (int x : a.closure[2 * v + j])
                    if (mp[x / 2] >= 0)
                        dep[i].set(mp[x / 2]);
                for (int x : a.edges[2 * v + j])
                    if (mp[x / 2] >= 0)
                        polar[x % 2][i].set(mp[x / 2]);
            }
            dep[i].clear(i);
        }
    }
    vector<int> greedy(double noise) {
        auto g = neigh;
        B live = universe;
        vector<int> order;
        while (live.any()) {
            int best = -1;
            double key = 1e40;
            for (int i = 0; i < n; i++)
                if ((live.z[i / 64] >> (i % 64)) & 1) {
                    int d = g[i].pop(), fill = 0;
                    B N = g[i];
                    while (N.any()) {
                        int j = N.first();
                        N.clear(j);
                        fill += (g[i] - g[j]).pop() - 1;
                    }
                    double score = (fill + 1.5 * d + 1) * (1 + noise * generate_canonical<double, 32>(rng));
                    if (score < key) {
                        key = score;
                        best = i;
                    }
                }
            live.clear(best);
            order.push_back(best);
            B N = g[best];
            while (N.any()) {
                int j = N.first();
                N.clear(j);
                g[j] |= g[best];
                g[j].clear(best);
                g[j].clear(j);
            }
        }
        return order;
    }
    double value(const vector<int> &ord) {
        B processed;
        double costs[W * 64], peak = 0;
        for (int t = 0; t < n; t++) {
            int i = ord[t];
            root[i] = i;
            B component;
            component.set(i);
            B nbr = neigh[i];
            for (int j : adj[i]) {
                if ((processed.z[j >> 6] >> (j & 63)) & 1) {
                    int y = get(j);
                    if (y == i)
                        continue;
                    root[y] = i;
                    component |= members[y];
                    nbr |= edges[y];
                }
            }
            processed.set(i);
            members[i] = component;
            edges[i] = nbr - processed;
            B boundary = edges[i];
            double estimate = boundary.pop();
            if (mode && estimate >= 10) {
                // Distinct exterior assignments often have identical effects
                // on a component. Collapse isolated same-polarity crossings
                // in the scoring heuristic, then discount comparable pairs.
                B solo[2], seen[2], remain = boundary;
                while (boundary.any()) {
                    int z = boundary.first();
                    boundary.clear(z);
                    B q = neigh[z] & component;
                    if (q.pop() != 1)
                        continue;
                    int side = (polar[0][z] & component).any();
                    if ((q & seen[side]).any()) {
                        estimate -= 1;
                        remain.clear(z);
                    } else
                        seen[side] |= q;
                }
                if (mode >= 2)
                    while (remain.any()) {
                        int z = remain.first();
                        remain.clear(z);
                        B q = remain & dep[z];
                        if (q.any()) {
                            remain.clear(q.first());
                            estimate -= 0.415;
                        }
                    }
            }
            double max_states = component.pop();
            estimate = min(estimate, max_states);
            costs[t] = estimate;
            peak = max(peak, estimate);
        }
        double objective = 0;
        for (int i = 0; i < n; i++)
            objective += exp2(costs[i] - peak);
        return peak + log2(objective);
    }
    void run(const Binary &a, const string &dest, int attempts, int sweeps) {
        auto global = greedy(0);
        double score = value(global);
        auto save = [&]() {
            ofstream f(dest);
            for (auto it = global.rbegin(); it != global.rend(); it++)
                f << a.live[*it] + 1 << " ";
            f << "\n";
        };
        save();
        cerr << "initial " << score << "\n";
        for (int rep = 0; rep < attempts; rep++) {
            auto cur = rep % 3 == 2 ? global : greedy(0.7 * generate_canonical<double, 32>(rng));
            double base = value(cur);
            for (int t = 0; t < sweeps; t++) {
                double temp = exp2(-0.2 - 6 * double(t) / sweeps);
                int i = rng() % n, j = rng() % n;
                if (rng() % 5 < 3)
                    j = max(0, min(n - 1, i + int(rng() % 51) - 25));
                if (i == j)
                    continue;
                auto next = cur;
                if (rng() % 4 == 0)
                    swap(next[i], next[j]);
                else if (i < j)
                    rotate(next.begin() + i, next.begin() + i + 1, next.begin() + j + 1);
                else
                    rotate(next.begin() + j, next.begin() + i, next.begin() + i + 1);
                double result = value(next);
                if (result <= base || generate_canonical<double, 32>(rng) < exp((base - result) / temp)) {
                    cur.swap(next);
                    base = result;
                    if (base < score) {
                        score = base;
                        global = cur;
                    }
                }
            }
            save();
            cerr << "iteration " << rep + 1 << " best " << score << " cpu "
                 << double(clock()) / CLOCKS_PER_SEC << endl;
        }
    }
};
int main(int argc, char **argv) {
    if (argc < 7)
        return 2;
    Binary a(argv[1]);
    if (a.live.empty() || a.live.size() > 320)
        return 2;
    Search<5> opt(a, stoi(argv[3]), stoi(argv[4]));
    opt.run(a, argv[2], stoi(argv[5]), stoi(argv[6]));
}
