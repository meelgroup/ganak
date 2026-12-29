// SPDX-License-Identifier: MIT
// Independent verifier for ordinary or projected CNFs of the following form, with
// increasing DIMACS rows. Read uncompressed input from stdin.
//   vertices 1..n, two private fixed bits, then incidence indicators y.
//   positive edges E, y iff every other vertex of E is false,
//   and x_i implies the disjunction of its incident witnesses.
// Compile with c++ -std=c++20 -O2 check_transversals.cpp -o check -lgmpxx -lgmp.
#include <algorithm>
#include <bit>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <gmpxx.h>
#include <set>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Mask = uint64_t;
void check(bool ok) {
    if (!ok) throw std::runtime_error("unsupported or inconsistent CNF");
}
Mask bit(int v) {
    check(v >= 1 && v <= 63);
    return Mask(1) << (v - 1);
}

struct Proof {
    Mask base = 0;
    int owner = 0;
    bool reverse = false;
};

struct Input {
    std::vector<Proof> aux;
    std::vector<Mask> edges;
    unsigned n = 0;
    bool projected = false;
    std::set<int> shown;
    std::map<int, mpq_class> prices;

    void annotation(std::string line) {
        std::istringstream parser(line.substr(4));
        std::string kind, value, end, extra;
        parser >> kind;
        int v = 0;
        if (kind == "show") {
            projected = true;
            while (parser >> v) {
                if (v == 0) {
                    check(!(parser >> extra));
                    return;
                }
                check(v > 0 && unsigned(v) < aux.size());
                shown.insert(v);
            }
            check(false);
        }
        check(kind == "weight" && (parser >> v >> value >> end) && end == "0" && !(parser >> extra));
        check(v && v > -int(aux.size()) && v < int(aux.size()) && value.size() <= 100);
        auto point = value.find('.');
        mpz_class divisor = 1;
        if (point != std::string::npos) {
            for (size_t j = point + 1; j < value.size(); ++j) divisor *= 10;
            value.erase(point, 1);
        }
        check(!value.empty() && value.find_first_not_of("0123456789") == std::string::npos);
        mpq_class number(mpz_class(value, 10), divisor);
        number.canonicalize();
        check(prices.emplace(v, number).second);
    }

    void read() {
        std::string line, s;
        size_t rows = 0, expected = 0;
        Mask owners = 0;
        bool fixed = false;
        while (std::getline(std::cin, line)) {
            if (line.empty() || line == "c t mc") continue;
            if (line == "c t pwmc" || line == "c t pmc") continue;
            if (line.starts_with("c p ")) {
                annotation(line);
                continue;
            }
            if (line.starts_with("p cnf ")) {
                unsigned size = 0;
                std::istringstream h(line.substr(6));
                check(aux.empty() && (h >> size >> expected) && size > 2 && size < 10000000 && !(h >> s));
                aux.resize(size + 1);
                continue;
            }
            std::vector<int> c;
            const char *p = line.data(), *end = p + line.size();
            while (p < end) {
                if (*p == ' ' || *p == '\r' || *p == '\t') {
                    ++p;
                    continue;
                }
                int x = 0;
                auto result = std::from_chars(p, end, x);
                check(result.ec == std::errc{} && x > -int(aux.size()) && x < int(aux.size()));
                c.push_back(x);
                p = result.ptr;
            }
            check(c.size() >= 2 && c.back() == 0);
            c.pop_back();
            check(std::find(c.begin(), c.end(), 0) == c.end() && std::is_sorted(c.begin(), c.end()));
            ++rows;
            if (c.size() == 1) {
                if (c[0] < 0) {
                    check(!n && c[0] < -1 && c[0] >= -64);
                    n = unsigned(-c[0] - 1);
                } else {
                    check(n && !fixed && unsigned(c[0]) == n + 2);
                    fixed = true;
                }
            } else if (c[1] < 0) {
                check(c.size() == 2);
                auto &record = aux[-c[0]];
                check(!record.reverse);
                record.base |= bit(-c[1]);
            } else if (c[0] < 0) {
                int i = -c[0];
                check(unsigned(i) <= n && !(owners & bit(i)));
                owners |= bit(i);
                for (size_t j = 1; j < c.size(); ++j) {
                    check(unsigned(c[j]) > n + 2 && !aux[c[j]].owner);
                    aux[c[j]].owner = i;
                }
            } else {
                check(n > 0);
                Mask scope = 0;
                bool definition = unsigned(c.back()) > n;
                for (size_t i = 0; i < c.size() - definition; ++i) {
                    check(unsigned(c[i]) <= n && !(scope & bit(c[i])));
                    scope |= bit(c[i]);
                }
                if (!definition) edges.push_back(scope);
                else {
                    auto &record = aux[c.back()];
                    check(unsigned(c.back()) > n + 2 && !record.reverse && scope == record.base);
                    record.reverse = true;
                }
            }
        }
        check(fixed && owners == (Mask(1) << n) - 1 && rows == expected && !edges.empty());
        for (const auto &[lit, cost] : prices) {
            check(shown.count(std::abs(lit)) && prices.count(-lit));
        }
        for (size_t i = 1; i <= n + 2; ++i) check(aux[i].base == 0);
        std::sort(edges.begin(), edges.end());
        std::vector<Mask> incidence(edges.size());
        for (size_t y = n + 3; y < aux.size(); ++y) {
            auto [missing, owner, reverse] = aux[y];
            check(reverse && !(missing & bit(owner)));
            Mask edge = missing | bit(owner);
            auto it = std::lower_bound(edges.begin(), edges.end(), edge);
            check(it != edges.end() && *it == edge);
            incidence[it - edges.begin()] |= bit(owner);
        }
        // Every edge must supply each of its private witnesses.
        check(incidence == edges);
    }
};

// For a complete product of disjoint pairs, a minimal transversal
// is exactly one pair. Reconstruct the pairs from non-cooccurrence.
bool product(const Input &f) {
    if (f.n % 2 || f.edges.size() != (size_t(1) << (f.n / 2)) ||
        std::adjacent_find(f.edges.begin(), f.edges.end()) != f.edges.end()) return false;
    Mask left = (Mask(1) << f.n) - 1;
    while (left) {
        Mask i = left & -left, mate = left ^ i;
        for (Mask e : f.edges) if (e & i) mate &= ~e;
        if (!std::has_single_bit(mate)) return false;
        for (Mask e : f.edges) if (std::popcount(e & (i | mate)) != 1) return false;
        left ^= i | mate;
    }
    return true;
}

// Enumerate increasing sequences of vertices. Once all edges are hit,
// no strict extension can be minimal. A selected vertex is indispensable
// iff some edge is hit by that vertex alone.
uint64_t nodes = 0, visits = 0;
uint64_t enumerate(const Input &f, Mask chosen, int first) {
    check(++nodes <= 100000000);
    Mask witnesses = 0;
    bool hit = true;
    for (Mask e : f.edges) {
        ++visits;
        Mask overlap = e & chosen;
        if (!overlap) {
            hit = false;
            break;
        }
        if (std::has_single_bit(overlap)) witnesses |= overlap;
    }
    if (hit) return witnesses == chosen;
    uint64_t count = 0;
    for (int i = first; i <= int(f.n); ++i)
        count += enumerate(f, chosen | bit(i), i + 1);
    return count;
}

// An extension must hit an uncovered edge and preserve a private
// witness for every old vertex. These conditions are necessary at each
// step and sufficient for minimality when no edge remains uncovered.
struct Projection {
    struct Prefix {
        std::vector<Mask> missed;
        std::vector<Mask> private_edges[64];
    };
    Prefix path[64];
    std::vector<int> by_owner[64];
    const Input &f;
    std::set<std::vector<int>> images;
    uint64_t covers = 0;

    explicit Projection(const Input &input) : f(input) {
        path[0].missed = f.edges;
        for (int v : f.shown)
            if (unsigned(v) > f.n + 2) by_owner[f.aux[v].owner].push_back(v);
    }

    void record(Mask chosen) {
        ++covers;
        std::vector<int> key;
        if (f.shown.count(f.n + 2)) key.push_back(f.n + 2);
        for (Mask t = chosen; t; t &= t - 1) {
            int v = std::countr_zero(t) + 1;
            if (f.shown.count(v)) key.push_back(v);
            for (int y : by_owner[v])
                if (!(f.aux[y].base & chosen)) key.push_back(y);
        }
        // Canonical order by owner, then by variable within an owner.
        images.insert(std::move(key));
    }

    void extend(int depth, Mask chosen, Mask allowed) {
        check(++nodes <= 100000000);
        auto &old = path[depth];
        Mask completes = allowed;
        for (Mask e : old.missed) completes &= e;
        visits += old.missed.size();
        for (int i = 0; i < depth && allowed; ++i) {
            Mask destroys = allowed;
            for (Mask e : old.private_edges[i]) {
                ++visits;
                destroys &= e;
                if (!destroys) break;
            }
            allowed &= ~destroys;
        }
        for (Mask t = allowed & completes; t; t &= t - 1) record(chosen | (t & -t));
        for (Mask t = allowed & ~completes; t; t &= t - 1) {
            Mask next = t & -t;
            auto &child = path[depth + 1];
            child.missed.clear();
            child.private_edges[depth].clear();
            for (Mask e : old.missed)
                (e & next ? child.private_edges[depth] : child.missed).push_back(e);
            visits += old.missed.size();
            for (int i = 0; i < depth; ++i) {
                auto &remaining = child.private_edges[i];
                remaining.clear();
                for (Mask e : old.private_edges[i]) if (!(e & next)) remaining.push_back(e);
                visits += old.private_edges[i].size();
            }
            extend(depth + 1, chosen | next, t ^ next);
        }
    }

    mpq_class run() {
        extend(0, 0, (Mask(1) << f.n) - 1);
        std::map<std::vector<int>, unsigned long> histogram;
        for (const auto &image : images) {
            std::vector<int> active;
            for (int v : image)
                if (f.prices.count(v) && f.prices.at(v) != f.prices.at(-v)) active.push_back(v);
            ++histogram[active];
        }
        mpq_class total = 0;
        for (const auto &[active, multiplicity] : histogram) {
            mpq_class mass = multiplicity;
            for (const auto &[lit, weight] : f.prices) if (lit > 0)
                mass *= std::find(active.begin(), active.end(), lit) != active.end() ? weight : f.prices.at(-lit);
            total += mass;
        }
        return total;
    }
};

int main() try {
    std::ios::sync_with_stdio(false);
    Input f;
    f.read();
    if (f.projected) {
        Projection search(f);
        auto total = search.run();
        std::cout << "vertices " << f.n << " edges " << f.edges.size() << " nodes " << nodes
                  << " edge tests " << visits << " covers " << search.covers << " images " << search.images.size()
                  << " count " << total << '\n';
        return 0;
    }
    const auto answer = product(f) ? f.n / 2 : enumerate(f, 0, 1);
    std::cout << "vertices " << f.n << " edges " << f.edges.size() << " nodes " << nodes
              << " edge tests " << visits << " count " << answer << '\n';
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
