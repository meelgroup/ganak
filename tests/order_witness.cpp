// SPDX-License-Identifier: MIT
// No arguments runs exhaustive small tests. To check a certificate:
// ./order-witness-test --proof < instance.cnf > strategy.txt
// python3 scripts/check_order_witness.py instance.cnf strategy.txt
#include "../src/direct_count/project/order_witness.hpp"
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>

namespace {
using namespace GanakInt::order_witness;

int proof() {
    Formula f;
    Projection shown;
    std::string line;
    while (std::getline(std::cin, line)) {
        std::istringstream input(line);
        std::string t;
        if (!(input >> t)) continue;
        if (t == "p") {
            if (!(input >> t >> f.n) || t != "cnf" || f.n > 200000) return 1;
            shown.resize(f.n+1);
        } else if (t == "c") {
            if (!(input >> t) || t != "p" || !(input >> t) || t != "show") continue;
            unsigned n;
            while (input >> n && n) shown.at(n) = 1;
        } else {
            Clause c;
            std::istringstream row(line);
            int l;
            while (row >> l && l) {
                if (l > int(f.n) || l < -int(f.n)) return 1;
                c.push_back(l);
            }
            f.clauses.push_back(std::move(c));
        }
    }
    Budget budget(1U << 25);
    Strategy strategy;
    if (!covers(f.n, f.clauses, shown, budget, strategy)) return 1;
    auto print = [](const char *name, const Clause &xs) {
        std::cout << name;
        for (int x : xs) std::cout << ' ' << x;
        std::cout << '\n';
    };
    print("off", strategy.off);
    print("fixed", strategy.fixed);
    print("inv", strategy.inversions);
    for (const auto &row : strategy.invalid) print("bad", row);
    for (const auto &row : strategy.wires) print("wire", row);
    for (const auto &e : strategy.edges) {
        Clause row{e.layer, e.from, e.to, e.guard};
        row.insert(row.end(), e.copies.begin(), e.copies.end());
        print("edge", row);
    }
    std::cerr << "work " << budget.used() << " states";
    for (int j : strategy.sizes) std::cerr << ' ' << j;
    std::cerr << '\n';
    return 0;
}

// Exhaust every binary input and every sequence of disjoint ordered pairs.
using Layer = std::vector<std::pair<int,int>>;
void matchings(int available, Layer &edges, std::vector<Layer> &all) {
    if (!available) {
        all.push_back(edges);
        return;
    }
    int i = std::countr_zero(unsigned(available));
    available ^= 1 << i;
    matchings(available, edges, all);
    for (int rest = available; rest; rest &= rest-1) {
        int j = std::countr_zero(unsigned(rest));
        for (auto pair : {std::pair{i,j}, std::pair{j,i}}) {
            edges.push_back(pair);
            matchings(available ^ (1 << j), edges, all);
            edges.pop_back();
        }
    }
}

bool sorts(int n, int d, const Clause &inputs, const std::vector<Layer> &layers) {
    if (!d) {
        for (int x : inputs)
            if (x & (x+1)) return false;
        return true;
    }
    for (const auto &layer : layers) {
        Clause values = inputs;
        for (int &x : values)
            for (auto [i,j] : layer)
                if ((x & (1 << i)) && !(x & (1 << j))) x ^= (1 << i) | (1 << j);
        if (sorts(n,d-1,values,layers)) return true;
    }
    return false;
}

// Exhaust projection assignments and branch over all hidden values,
// pruning a partial assignment as soon as it falsifies a clause.
bool extend(const Clauses &rows, Clause &values) {
    int pivot = 0, shortest = INT32_MAX;
    for (const auto &row : rows) {
        bool ok = false;
        int left = 0, last = 0;
        for (int l : row) {
            int t = values[var_of(l)];
            if (t == l) { ok = true; break; }
            if (!t) { ++left; last = l; }
        }
        if (ok) continue;
        if (!left) return false;
        if (left < shortest) {
            shortest = left;
            pivot = last;
        }
    }
    if (!pivot) return true;
    int &v = values[var_of(pivot)];
    for (int x : {pivot,-pivot}) {
        v = x;
        if (extend(rows, values)) { v = 0; return true; }
        if (shortest == 1) break;
    }
    v = 0;
    return false;
}

Formula sample() {
    Formula f{10, {}};
    // Three controls, two frames of three bits and one enable literal.
    Clause root;
    for (int i = 1; i <= 3; ++i) {
        int v = int(++f.n);
        root.push_back(v);
        f.clauses.push_back({-v, i});
        f.clauses.push_back({-v, i%3+1});
    }
    root.push_back(int(++f.n));
    f.clauses.push_back({-root.back(), 10});
    f.clauses.push_back(root);
    Clauses up(3), down(3);
    auto active = [&](Clause row) {
        row.push_back(-10);
        f.clauses.push_back(std::move(row));
    };
    int g = 0;
    for (int i = 0; i < 3; ++i)
        for (int j = i+1; j < 3; ++j) {
            ++g;
            for (int k = 0; k < 3; ++k) {
                int v = int(++f.n);
                active({-g, -4-i, 4+j, v});
                if (k < 2) {
                    active({-v, g});
                    active({-v, 4+i});
                    active({-v, -4-j});
                    (k ? up[j] : down[i]).push_back(v);
                } else {
                    active({-v,-7-i});
                    active({-v,7+j});
                }
            }
        }
    for (int i = 0; i < 3; ++i) {
        up[i].insert(up[i].end(), {4+i, -7-i});
        down[i].insert(down[i].end(), {-4-i, 7+i});
        active(up[i]);
        active(down[i]);
    }
    Clause inv;
    for (int i = 0; i < 2; ++i) {
        int v = int(++f.n);
        inv.push_back(v);
        active({-v,7+i});
        active({-v,-8-i});
    }
    active(inv);
    return f;
}

int fuzz() {
    for (int n = 2; n <= 4; ++n) {
        std::vector<Layer> layers;
        Layer tmp;
        matchings((1 << n)-1,tmp,layers);
        Clause inputs(1 << n);
        std::iota(inputs.begin(),inputs.end(),0);
        for (int d = 1; d <= 3; ++d) {
            Budget b(1U << 20);
            Clause sizes;
            if (GanakInt::layer_bound::Backward(n,b).impossible(d,sizes) == sorts(n,d,inputs,layers)) return 1;
        }
    }
    std::mt19937 rng(674);
    unsigned answers = 0;
    for (int test = 0; test < 300; ++test) {
        Formula f = sample();
        Clause labels(f.n+1);
        std::iota(labels.begin(),labels.end(),0);
        std::shuffle(labels.begin()+1,labels.end(),rng);
        Projection visible(f.n+1);
        for (int i = 1; i <= 3; ++i) visible[labels[i]] = 1;
        for (int &v : labels) if (rng() & 1) v = -v;
        for (auto &row : f.clauses) {
            for (int &l : row) l = l > 0 ? labels[l] : -labels[-l];
            std::shuffle(row.begin(),row.end(),rng);
        }
        std::shuffle(f.clauses.begin(),f.clauses.end(),rng);
        for (int mutation = 0; mutation < 4; ++mutation) {
            Budget budget(1U << 25);
            Strategy strategy;
            bool full = covers(f.n, f.clauses, visible, budget, strategy);
            if (!full && !mutation) return 1;
            if (full) {
                ++answers;
                for (int mask = 0; mask < 8; ++mask) {
                    Clause values(f.n+1);
                    for (int k = 0; k < 3; ++k) {
                        int v = var_of(labels[k+1]);
                        values[v] = mask & (1 << k) ? v : -v;
                    }
                    if (!extend(f.clauses, values)) return 1;
                }
            }
            auto &row = f.clauses[rng() % f.clauses.size()];
            row[rng() % row.size()] = int(1 + rng() % f.n) * (rng() & 1 ? 1 : -1);
        }
    }
    std::cout << answers << " exact returns in 1200 tests\n";
    return 0;
}
} // namespace

int main(int argc, char **argv) {
    if (argc == 1) return fuzz();
    if (argc == 2 && std::string(argv[1]) == "--proof") return proof();
    return 1;
}
