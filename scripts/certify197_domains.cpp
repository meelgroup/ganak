// SPDX-License-Identifier: MIT
// Private kernel of certify197_domains.py. Input is reconstructed by that
// checker, never copied from the certificate. No Ganak headers or linkage.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <gmpxx.h>

namespace {
using Mask = uint32_t;
using Word = uint64_t;
using std::vector;
int first(Word x) { return __builtin_ctzll(x); }
int size(Word x) { return __builtin_popcountll(x); }
bool single(Mask x) { return x && !(x & (x - 1)); }
Mask low(int k) { return Mask((Word(1) << k) - 1); }
void check(bool valid) {
    if (!valid) throw std::runtime_error("invalid domain kernel input");
}
template<typename T> T read() {
    T x;
    check(bool(std::cin >> x));
    return x;
}
int bounded(int lo, int hi) {
    int x = read<int>();
    check(lo <= x && x <= hi);
    return x;
}

struct Vertex {
    int k = 0;
    vector<int> image;
    vector<mpz_class> price;
};

// Full enumeration is injective, so each leaf contributes multiplicity.
// Otherwise record the exact vector of *visible* local values in a set.
// All weights of the same visible value agree by construction.
struct Total {
    bool colour = bounded(0, 1);
    bool full = bounded(0, 1);
    int n = bounded(1, colour ? 1024 : 64);
    int m = bounded(0, n * (n - 1) / 2);
    Word limit = read<Word>(), work = 0;
    vector<Vertex> vertices;
    vector<Mask> initial;
    vector<int> keys;
    mpz_class scale = 1;
    std::unordered_map<std::string, mpz_class> counts;
    int palette = 0;
    Mask fixed = 0;
    bool unsat = false;
    mpz_class image_bound = 1;

    void charge() {
        if (work == limit) throw std::runtime_error("domain work limit");
        ++work;
    }
    Total() : vertices(n), initial(n) {
        for (int i = 0; i < n; ++i) {
            Vertex &v = vertices[i];
            v.k = bounded(1, colour ? 8 : 32);
            initial[i] = read<Mask>();
            check(!(initial[i] & ~low(v.k)));
            unsat |= !initial[i];
            if (colour) {
                if (!i) palette = v.k;
                check(v.k == palette);
                // Only permute colours that no initial list distinguishes.
                fixed |= low(palette) & ~initial[i];
            }
            bool constant = true;
            for (int j = 0; j < v.k; ++j) {
                v.image.push_back(bounded(0, j));
                v.price.push_back(read<mpz_class>());
                check(v.price.back() == v.price[v.image.back()]);
                constant &= full ? v.price[j] == v.price[0] : v.image[j] == 0;
            }
            if (!full) {
                Mask images = 0;
                for (Mask allowed = initial[i]; allowed; allowed &= allowed - 1)
                    images |= Mask(1) << v.image[first(allowed)];
                image_bound *= size(images);
            }
            if (constant) scale *= v.price[0];
            else keys.push_back(i);
        }
    }

    struct Saturated {};
    void credit(const Mask *assignment, const int *rename, const mpz_class &ways) {
        charge();
        std::string key(keys.size(), 0);
        for (size_t j = 0; j < keys.size(); ++j) {
            int v = keys[j];
            check(single(assignment[v]));
            int c = first(assignment[v]);
            key[j] = char(vertices[v].image[rename ? rename[c] : c]);
        }
        auto &count = counts[key];
        if (full) count += ways;
        else {
            count = 1;
            // Each distinct visible tuple is a witness. Once the whole
            // Cartesian product is present no unseen tuple can remain.
            if (counts.size() == image_bound) throw Saturated{};
        }
    }

    void print() {
        mpz_class sum = 0;
        for (const auto &item : counts) {
            mpz_class term = item.second;
            for (size_t j = 0; j < keys.size(); ++j)
                term *= vertices[keys[j]].price[int(item.first[j])];
            sum += term;
        }
        std::cout << !counts.empty() << ' ' << sum * scale << ' ' << work << '\n';
    }
};

// The residual state is the set of allowable values at each vertex.
// Choose a colour, remove it from each neighbour, and close under forced
// colours. A trail restores exactly the domains changed in this branch.
struct Graph {
    Total &out;
    vector<vector<int>> neighbours;
    vector<Mask> domain;
    vector<std::pair<int, Mask>> trail;
    vector<int> queue;
    std::array<int, 8> rename{};
    int n;
    // Bucket k lists precisely the vertices with k available colours.
    // 16 words suffice for 1024 vertices; each update toggles two bits.
    Word buckets[9][16]{};
    unsigned char impact[256][256]{};

    void set(int v, Mask next) {
        Word bit = Word(1) << (v % 64);
        buckets[size(domain[v])][v / 64] ^= bit;
        buckets[size(next)][v / 64] ^= bit;
        domain[v] = next;
    }

    explicit Graph(Total &t)
        : out(t), neighbours(t.n), domain(t.initial), n(t.n) {
        for (int i = 0; i < t.m; ++i) {
            int u = bounded(0, n - 1), v = bounded(0, n - 1);
            check(u != v);
            neighbours[u].push_back(v);
            neighbours[v].push_back(u);
        }
        for (int i = 0; i < out.palette; ++i) rename[i] = i;
        for (int v = 0; v < n; ++v)
            buckets[size(domain[v])][v / 64] |= Word(1) << (v % 64);
        for (Mask a = 1; a <= low(out.palette); ++a)
            for (Mask b = 1; b <= low(out.palette); ++b)
                impact[a][b] = size(a & b) * (128 >> (size(b) - 1));
        trail.reserve(8 * n);
        queue.reserve(n);
    }

    bool propagate(Mask &used) {
        while (!queue.empty()) {
            int u = queue.back();
            queue.pop_back();
            Mask bit = domain[u];
            used |= bit;
            for (int v : neighbours[u]) {
                Mask old = domain[v];
                if (!(old & bit)) continue;
                if (old == bit) return false;
                trail.emplace_back(v, old);
                set(v, old ^ bit);
                if (single(domain[v])) queue.push_back(v);
            }
        }
        return true;
    }

    // Each permutation of the used nonfixed names yields a distinct
    // complete assignment. For a projection we need only their images
    // on keys. In a full count, multiply by all injections that extend
    // those images to the remaining used names.
    void images(Mask names, Mask free, const mpz_class &ways) {
        if (!names) return out.credit(domain.data(), rename.data(), ways);
        for (Mask opts = free; opts; opts &= opts - 1) {
            rename[first(names)] = first(opts);
            images(names & (names - 1), free ^ (opts & -opts), ways);
        }
    }
    void leaf(Mask used, mpz_class ways = 1) {
        Mask names = 0;
        for (int i : out.keys) names |= domain[i];
        names &= ~out.fixed;
        Mask free = low(out.palette) & ~out.fixed;
        if (out.full)
            for (int i = size(names); i < size(used & free); ++i)
                ways *= size(free) - i;
        images(names, free, ways);
    }

    // Minimum remaining values, breaking ties by the number of neighbour
    // options a decision could remove, prioritising almost forced neighbours.
    int choose(int &highest) const {
        int best = -1;
        highest = -1;
        for (int k = 2; k <= out.palette && best < 0; ++k)
            for (int w = 0; w * 64 < n; ++w)
                for (Word candidates = buckets[k][w]; candidates; candidates &= candidates - 1) {
                    int v = first(candidates) + 64 * w;
                    const auto *scores = impact[domain[v]];
                    int score = 0;
                    for (int u : neighbours[v]) score += scores[domain[u]];
                    if (score > highest) {
                        best = v;
                        highest = score;
                    }
                }
        return best;
    }

    // With no remaining observations, independent vertices and disjoint
    // edges can be summed in one step. A pair with lists A,B contributes
    // |A||B|-|A intersection B|. Ignore edges with disjoint lists.
    bool finish_matching(Mask used) {
        for (int i : out.keys) if (!single(domain[i])) return false;
        mpz_class ways = 1;
        for (int v = 0; v < n; ++v) {
            if (single(domain[v])) continue;
            int mate = -1;
            for (int u : neighbours[v]) {
                if (!(domain[u] & domain[v])) continue;
                if (mate >= 0) return false;
                mate = u;
            }
            if (mate < 0) ways *= size(domain[v]);
            else if (mate > v)
                ways *= size(domain[v]) * size(domain[mate]) - size(domain[v] & domain[mate]);
        }
        leaf(used, ways);
        return true;
    }

    bool search(Mask used) {
        out.charge();
        int highest, v = choose(highest);
        if (v < 0) {
            leaf(used);
            return true;
        }
        if (highest <= 128 && finish_matching(used)) return true;
        bool done = !out.full;
        if (done) for (int u : out.keys)
            if (!single(domain[u])) { done = false; break; }
        Mask original = domain[v], fresh = original & ~used;
        // All unused colours are interchangeable. Search one representative
        // now and restore the names at the leaf, before pricing or projection.
        Mask options = (original & used) | (fresh & -fresh);
        auto mark = trail.size();
        bool found = false;
        while (options) {
            set(v, options & -options);
            options &= options - 1;
            queue.clear();
            queue.push_back(v);
            Mask next = used;
            if (propagate(next)) found |= search(next);
            while (trail.size() > mark) {
                auto p = trail.back();
                trail.pop_back();
                set(p.first, p.second);
            }
            if (found && done) break; // all future images already witnessed
        }
        set(v, original);
        return found;
    }

    void run() {
        Mask used = out.fixed;
        for (int i = 0; i < n; ++i) if (single(domain[i])) queue.push_back(i);
        if (!out.unsat && propagate(used)) search(used);
    }
};

// DW: for each choice store its forbidden values in every other domain.
// Forward-check singletons and intersections of two alternatives. Ignoring
// unsupported values in larger domains merely postpones pruning.
struct Tables {
    using State = std::array<Mask, 64>;
    Total &out;
    vector<vector<State>> bad;
    Word adj[64]{};
    int n;

    explicit Tables(Total &t) : out(t), bad(t.n), n(t.n) {
        for (int u = 0; u < n; ++u) bad[u].resize(t.vertices[u].k, State{});
        for (int i = 0; i < t.m; ++i) {
            int u = bounded(0, n - 1), v = bounded(0, n - 1);
            check(u != v);
            adj[u] |= Word(1) << v;
            adj[v] |= Word(1) << u;
            for (int j = bounded(0, 1024); j; --j) {
                int x = bounded(0, int(bad[u].size()) - 1);
                int y = bounded(0, int(bad[v].size()) - 1);
                bad[u][x][v] |= Mask(1) << y;
                bad[v][y][u] |= Mask(1) << x;
            }
        }
    }

    bool search(State &d, Word open, Word pending) {
        out.charge();
        while (pending) {
            int u = first(pending);
            pending &= pending - 1;
            Mask a = d[u], b = a & (a - 1);
            if (!b) open &= ~(Word(1) << u);
            const State &p = bad[u][first(a)], &q = bad[u][first(b ? b : a)];
            for (Word nb = adj[u] & open; nb; nb &= nb - 1) {
                int v = first(nb);
                Mask next = d[v] & ~(p[v] & q[v]);
                if (!next) return false;
                if (d[v] == next) continue;
                d[v] = next;
                if (size(next) <= 2) pending |= Word(1) << v;
            }
        }
        if (!open) {
            out.credit(d.data(), nullptr, 1);
            return true;
        }
        int best = -1, score = 0;
        for (Word choices = open; choices; choices &= choices - 1) {
            int u = first(choices);
            int degree = size(open & adj[u]) + 1;
            int rank = degree * degree * 64 / size(d[u]);
            if (rank > score) {
                best = u;
                score = rank;
            }
        }
        bool found = false;
        for (Mask opts = d[best]; opts; opts &= opts - 1) {
            State child = d;
            child[best] = opts & -opts;
            found |= search(child, open, Word(1) << best);
            if (found && !out.full && out.keys.empty()) break;
        }
        return found;
    }

    void run() {
        State d{};
        Word pending = 0;
        for (int i = 0; i < n; ++i) {
            d[i] = out.initial[i];
            if (size(d[i]) <= 2) pending |= Word(1) << i;
        }
        if (!out.unsat) search(d, ~Word(0) >> (64 - n), pending);
    }
};
}

int main() {
    try {
        Total total;
        try {
            if (total.colour) Graph(total).run();
            else Tables(total).run();
        } catch (const Total::Saturated &) {
            // Complete image set independently proves the projected total.
        }
        std::cin >> std::ws;
        check(std::cin.eof());
        total.print();
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
