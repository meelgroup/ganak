// SPDX-License-Identifier: MIT
#pragma once
#include "orient.hpp"
#include "disjoint_sets.hpp"
#include <bitset>
#include <array>
#include <algorithm>
#include <numeric>
// Recover classes of ordered comparisons from complete complementary
// clause pairs. A proposed flip or adjacent transposition must preserve
// every comparison. Count representatives and restore orbit sizes at leaves.
namespace Structural::paired {
using bits::Budget;
using bits::Stop;
using bits::Word;
using P = std::pair<int, int>;
struct Relation {
    int n;
    Budget time;
    std::vector<int> id, rev, flips, chain;
    std::vector<std::vector<P>> match;
    std::vector<std::vector<int>> perm, diff;
    int at(int x, int y) const { return id[x * n + y]; }
    int image(int g, int j) const {
        auto [a, b] = match[j].front();
        return at(perm[g][a], perm[g][b]);
    }
    // A complementary balanced clause pair connects two ordered
    // comparisons. Verify each component is complete, so its only rule
    // is that strict comparisons cannot point in opposite directions.
    Relation(int vars, const Clauses& clauses, Budget t) : n(vars), time(t), id(n * n, -1) {
        time.check();
        const auto reversed = bits::orient(n, clauses, 4, 2, time);
        size_t inspected = 0;
        std::vector<Word> terms;
        terms.reserve(clauses.size());
        for (const auto& c : clauses) {
            if (!(++inspected & 4095)) time.check();
            int a[2], b[2], i = 0, j = 0;
            for (int x : c) {
                if (reversed[std::abs(x) - 1]) x = -x;
                if (x < 0) {
                    if (i == 2) throw Stop{};
                    a[i++] = -x - 1;
                } else {
                    if (j == 2) throw Stop{};
                    b[j++] = x - 1;
                }
            }
            if (a[0] > a[1]) std::swap(a[0], a[1]);
            if (b[0] > b[1]) std::swap(b[0], b[1]);
            if (a[0] == a[1] || b[0] == b[1]) throw Stop{};
            for (int u : a)
                for (int v : b)
                    if (u == v) throw Stop{};
            Word x = a[0] * n + a[1], y = b[0] * n + b[1];
            terms.push_back((std::min(x, y) * n * n + std::max(x, y)) * 2 + (x > y));
        }
        time.check();
        std::sort(terms.begin(), terms.end(), [&](Word a, Word b) {
            if (!(++inspected & 65535)) time.check();
            return a < b;
        });
        terms.erase(std::unique(terms.begin(), terms.end()), terms.end());
        if (terms.size() % 2) throw Stop{};
        DisjointSets ds(n * n);
        std::vector<int> degree(n * n);
        auto link = [&](int a, int b, int c, int d) {
            ds.join(a * n + b, c * n + d);
            ++degree[a * n + b];
            ++degree[c * n + d];
        };
        for (size_t i = 0; i < terms.size(); i += 2) {
            if (!(i & 65535)) time.check();
            if ((terms[i] ^ 1) != terms[i + 1]) throw Stop{};
            Word w = terms[i] >> 1;
            int d = w % n;
            w /= n;
            int c = w % n;
            w /= n;
            int b = w % n;
            int a = w / n;
            link(a, c, d, b);
            link(c, a, b, d);
            link(a, d, c, b);
            link(d, a, b, c);
        }
        std::vector<int> index(n * n, -1);
        for (int p = 0; p < n * n; ++p)
            if (degree[p]) {
                int k = ds.root(p);
                if (degree[p] + 1 != ds.size(k)) throw Stop{};
                if (index[k] < 0) {
                    index[k] = int(match.size());
                    match.emplace_back();
                }
                id[p] = index[k];
                match[id[p]].emplace_back(p / n, p % n);
            }
        rev.resize(match.size());
        perm.resize(match.size());
        diff.resize(match.size());
        for (int j = 0; j < int(match.size()); ++j) {
            auto [u, v] = match[j].front();
            rev[j] = at(v, u);
            if (rev[j] < 0 || rev[j] == j) throw Stop{};
        }
    }
    // The induced variable permutation must preserve the complete
    // partition of directed comparisons, not only the proposed direction.
    bool automorphism(int g) {
        auto& move = perm[g];
        move.resize(n);
        std::iota(move.begin(), move.end(), 0);
        auto& d = diff[g];
        d.assign(n, 0);
        for (auto [a, b] : match[g]) {
            if (d[a] || d[b]) return false;
            move[a] = b;
            move[b] = a;
            d[a] = 1;
            d[b] = -1;
        }
        for (const auto& row : match) {
            auto [u, v] = row.front();
            int z = at(move[u], move[v]);
            if (z < 0 || match[z].size() != row.size()) return false;
            for (auto [a, b] : row)
                if (at(move[a], move[b]) != z) return false;
        }
        return true;
    }
    bool adjacent(int i, int j, int k) const {
        for (int v = 0; v < n; ++v) {
            if (diff[i][perm[j][v]] != diff[i][v] + k * diff[j][v]) return false;
            if (diff[j][perm[i][v]] != diff[j][v] + k * diff[i][v]) return false;
        }
        return true;
    }
    bool extends(const std::vector<int>& seq, int j) const {
        for (size_t i = 0; i < seq.size(); ++i)
            if (!adjacent(seq[i], j, int(i + 1 == seq.size()))) return false;
        return true;
    }
    void fold() {
        std::vector<int> possible;
        for (int j = 0; j < int(match.size()); ++j)
            if (j < rev[j]) possible.push_back(j);
        std::stable_sort(possible.begin(), possible.end(),
                         [&](int a, int b) { return match[a].size() > match[b].size(); });
        std::vector<int> candidates;
        int tried = 0;
        for (int j : possible) {
            if (++tried > 256) break;
            time.check();
            if (!automorphism(j)) continue;
            bool separate = flips.empty() || match[j].size() == match[flips.front()].size();
            for (int h : flips)
                if (image(j, h) != h) {
                    separate = false;
                    break;
                }
            if (separate) {
                flips.push_back(j);
                continue;
            }
            candidates.push_back(j);
        }
        std::vector<int> swaps;
        for (int j : candidates) {
            bool ok = true;
            for (int h : flips)
                if (std::find(flips.begin(), flips.end(), image(j, h)) == flips.end()) {
                    ok = false;
                    break;
                }
            if (!ok) continue;
            swaps.push_back(j);
            swaps.push_back(rev[j]);
            perm[rev[j]] = perm[j];
            diff[rev[j]] = diff[j];
            for (int& x : diff[rev[j]]) x = -x;
        }
        for (int start : swaps) {
            std::vector<int> seq{start};
            while (seq.size() < (sizeof(unsigned long) >= 8 ? 15 : 11)) {
                int pick = -1;
                for (int g : swaps)
                    if (extends(seq, g)) {
                        pick = g;
                        break;
                    }
                if (pick < 0) break;
                seq.push_back(pick);
            }
            if (seq.size() > chain.size()) chain = std::move(seq);
            time.check();
        }
    }
};
template <int W> struct Solver {
    using Mask = bits::Set<W>;
    Relation& r;
    Mask full;
    std::vector<Mask> pos, neg, active;
    std::vector<int> order, directions, dual, pivots, sgn, swap;
    bool enabled = false;
    // A verified involution composed with global output complementation
    // must preserve all previous orientation constraints and weights.
    void prepare() {
        dual.resize(r.n);
        std::iota(dual.begin(), dual.end(), 0);
        for (int j : r.flips)
            for (int& x : dual) x = r.perm[j][x];
        for (int x = 0; x < r.n; ++x)
            if (dual[dual[x]] != x) return;
        auto preserves = [&](int j) {
            auto [u, v] = r.match[j].front();
            return r.at(dual[v], dual[u]) == j;
        };
        for (int j : r.flips)
            if (!preserves(j)) return;
        for (int j : r.chain)
            if (!preserves(j)) return;
        pivots.resize(r.n);
        std::iota(pivots.begin(), pivots.end(), 0);
        std::stable_sort(pivots.begin(), pivots.end(), [&](int a, int b) {
            return pos[a].size() * neg[a].size() > pos[b].size() * neg[b].size();
        });
        enabled = true;
    }
    std::vector<unsigned char> strict;
    std::vector<int> marked;
    Word nodes = 0, leaves = 0;
    mpz_class answer = 0;
    unsigned long subtotal = 0;
    Solver(Relation& rel) : r(rel), pos(r.n), neg(r.n), active(r.n), order(r.n), strict(r.match.size()) {
        for (int v = 0; v < r.n; ++v) {
            full.add(v);
            pos[v].add(v);
        }
        auto imply = [&](int j) {
            for (auto [a, b] : r.match[j]) pos[b].add(a);
        };
        for (int j : r.flips) imply(j);
        for (int j : r.chain) imply(j);
        for (int i = 0; i < r.n; ++i)
            for (int k = 0; k < r.n; ++k)
                if (pos[k].has(i)) pos[k] |= pos[i];
        for (int i = 0; i < r.n; ++i)
            for (int k = 0; k < r.n; ++k)
                if (pos[k].has(i)) neg[i].add(k);
        marked.reserve(strict.size());
        prepare();
        directions = r.id;
        std::vector<int> renamed(r.match.size(), -1);
        int next = 0;
        for (int j = 0; j < int(r.match.size()); ++j)
            if (renamed[j] < 0) {
                renamed[j] = next++;
                renamed[r.rev[j]] = next++;
            }
        for (int& v : directions)
            if (v >= 0) v = renamed[v];
        for (int j = 0; j < int(r.match.size()); ++j) {
            bool decided = true;
            for (auto [a, b] : r.match[j])
                if (!pos[b].has(a)) {
                    decided = false;
                    break;
                }
            if ((decided || std::all_of(r.match[j].begin(), r.match[j].end(),
                                        [&](auto p) { return pos[p.first].has(p.second); })) &&
                std::find(r.flips.begin(), r.flips.end(), j) == r.flips.end() &&
                std::find(r.chain.begin(), r.chain.end(), j) == r.chain.end())
                continue;
            for (auto [a, b] : r.match[j]) {
                active[a].add(b);
                active[b].add(a);
            }
        }
        for (int j : r.flips) sgn.push_back(renamed[j]);
        for (int j : r.chain) swap.push_back(renamed[j]);
        std::iota(order.begin(), order.end(), 0);
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
            return pos[a].size() - neg[a].size() > pos[b].size() - neg[b].size();
        });
    }
    void leaf(int twice) {
        ++leaves;
        unsigned signs = twice;
        for (int j : sgn) signs += strict[j];
        unsigned long ways = 1, tied = 1;
        for (size_t i = 0; i < r.chain.size(); ++i) {
            ways *= i + 2;
            if (strict[swap[i]])
                tied = 1;
            else {
                ++tied;
                ways /= tied;
            }
        }
        if (signs < sizeof(unsigned long) * 8 && ways <= (~0ul >> signs)) {
            ways <<= signs;
            if (ways > ~0ul - subtotal) {
                answer += subtotal;
                subtotal = 0;
            }
            subtotal += ways;
        } else
            answer += mpz_class(ways) << signs;
    }
    void search(Mask yes, Mask no, Mask left, int offset = 0, int pivot = 0, int twice = 0) {
        if ((++nodes & 4095) == 0) r.time.check();
        int v = -1;
        if (!twice && enabled) {
            while (pivot < r.n) {
                int a = pivots[pivot], b = dual[a];
                if (left.has(a)) {
                    v = a;
                    break;
                }
                if (left.has(b)) {
                    v = b;
                    break;
                }
                if (yes.has(a) == yes.has(b)) {
                    if (yes.has(a)) return;
                    twice = 1;
                    break;
                }
                ++pivot;
            }
        }
        if (!left.any()) {
            leaf(twice);
            return;
        }
        if (v < 0) {
            while (!left.has(order[offset])) ++offset;
            v = order[offset++];
        }
        for (int bit = 0; bit < 2; ++bit) {
            Mask fill = (bit ? pos[v] : neg[v]) & left;
            Mask remaining = fill;
            size_t top = marked.size();
            bool ok = true;
            for (int i = 0; ok && i < W; ++i)
                for (Word u = remaining.data[i]; u && ok; u &= u - 1) {
                    int a = 64 * i + std::countr_zero(u);
                    const int* ids = directions.data() + a * r.n;
                    for (int j = 0; ok && j < W; ++j) {
                        Word row = (bit ? no : yes).data[j] & active[a].data[j];
                        while (row) {
                            int b = 64 * j + std::countr_zero(row);
                            int idx = ids[b] ^ (bit ^ 1);
                            if (!strict[idx]) {
                                if (strict[idx ^ 1]) {
                                    ok = false;
                                    break;
                                }
                                strict[idx] = 1;
                                marked.push_back(idx);
                            }
                            row &= row - 1;
                        }
                    }
                }
            if (ok) {
                Mask y = yes, z = no;
                if (bit)
                    y |= fill;
                else
                    z |= fill;
                search(y, z, left - fill, offset, pivot, twice);
            }
            while (marked.size() > top) {
                strict[marked.back()] = 0;
                marked.pop_back();
            }
        }
    }
    Result run(std::string& detail) {
        r.time.check();
        search({}, {}, full);
        r.time.check();
        detail += " nodes " + std::to_string(nodes) + " leaves " + std::to_string(leaves);
        return mpz_class(answer + subtotal);
    }
};
inline Result solve(unsigned n, const Clauses& cs, Deadline end, std::string& detail) try {
    if (n < 4 || n > 512 || cs.empty() || cs.size() > 3000000) return {};
    return bits::on_support(n, cs, {end}, [&](unsigned live, const Clauses& rows) -> Result {
        if (live < 4) return {};
        Relation r(int(live), rows, {end});
        r.fold();
        detail = "directions " + std::to_string(r.match.size()) + " flips " +
                 std::to_string(r.flips.size()) + " chain " + std::to_string(r.chain.size());
        if (r.flips.empty() && live > 24) return {};
        if (live <= 64) return Solver<1>(r).run(detail);
        if (live <= 128) return Solver<2>(r).run(detail);
        if (live <= 256) return Solver<4>(r).run(detail);
        return Solver<8>(r).run(detail);
    });
} catch (const Stop&) {
    return {};
} catch (const std::bad_alloc&) {
    return {};
}
} // namespace Structural::paired
