// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/disjoint_sets.hpp"
#include "../circuit/formula.hpp"
#include "incidence.hpp"
#include <array>
#include <bit>
#include <numeric>

namespace GanakInt::labels::comparisons {

using circuit::Budget;
using circuit::Clauses;
using Pair = std::array<unsigned, 2>;
using Row = std::array<unsigned, 4>;
using Permutation = std::vector<unsigned>;

// Signed literals are 2*v and 2*v+1, so changing the sign is XOR 1.
// A pair p=(a,b) has score [a]+[b]-1. Its reverse has the opposite score.
// For each NAE(a,b,c,d), the scores of (a,b) and (!c,!d) cannot have
// opposite strict signs. Use all three partitions, so no orientation of
// the input variables has to be guessed.
struct Partition {
    unsigned n;
    Budget &work;
    std::vector<unsigned> id;
    std::vector<std::vector<Pair>> groups;
    std::vector<Pair> binary;
    static constexpr unsigned missing = ~0u;

    unsigned key(unsigned a, unsigned b) const {
        if (a > b) std::swap(a, b);
        return 4 * (a / 2 * n + b / 2) + 2 * ((a ^ b) & 1) + (a & 1);
    }
    unsigned at(unsigned a, unsigned b) const { return id[key(a, b)]; }

    // Reads the caller's clauses in place, including vectors of CMSat::Lit.
    template <class Rows> bool read(const Rows &input) try {
        std::vector<std::pair<Row, bool>> rows;
        work.charge(input.size());
        rows.reserve(input.size());
        for (const auto &clause : input) {
            if (clause.size() != 4 && clause.size() != 2 && clause.size() != 1) return false;
            Row r{};
            for (size_t j = 0; j < clause.size(); ++j) r[j] = decoder::index(clause[j], n);
            if (clause.size() < 4) {
                if (binary.size() == 4 * n) return false;
                if (clause.size() == 1) r[1] = r[0];
                binary.push_back({std::min(r[0], r[1]), std::max(r[0], r[1])});
                continue;
            }
            std::sort(r.begin(), r.end());
            for (unsigned j = 1; j < 4; ++j)
                if (r[j] / 2 == r[j - 1] / 2) return false;
            // Normalize the first literal and remember which member of
            // the complementary pair this was.
            bool reverse = r[0] & 1;
            if (reverse)
                for (auto &v : r) v ^= 1;
            rows.emplace_back(r, reverse);
        }
        if (rows.empty()) return false;
        work.charge(rows.size() * (4 + std::bit_width(rows.size())) + 16 * binary.size());
        std::sort(binary.begin(), binary.end());
        binary.erase(std::unique(binary.begin(), binary.end()), binary.end());
        std::sort(rows.begin(), rows.end());
        rows.erase(std::unique(rows.begin(), rows.end()), rows.end());
        if (rows.size() % 2) return false;
        for (size_t i = 0; i < rows.size(); i += 2)
            if (rows[i].first != rows[i + 1].first) return false;

        // A connected graph of comparisons only implies a common direction
        // if complete. Retain just the cliques, and then certify that they
        // cover every input constraint. Duplicate edges were removed above.
        unsigned size = 4 * n * n;
        work.charge(6 * size + 12 * rows.size());
        circuit::DisjointSets sets(size);
        std::vector<unsigned> degree(size), count(size);
        auto link = [&](unsigned a, unsigned b) {
            sets.join(a, b);
            ++degree[a];
            ++degree[b];
        };
        for (size_t i = 0; i < rows.size(); i += 2) {
            const Row &r = rows[i].first;
            for (unsigned j = 1; j < 4; ++j) {
                // Pair the first literal with each of the other three.
                unsigned u = key(r[0], r[j]);
                unsigned v = key(r[1 + j % 3], r[1 + (j + 1) % 3]);
                link(u, v ^ 1);
                link(u ^ 1, v);
            }
        }
        for (unsigned i = 0; i < size; ++i)
            if (degree[i]) ++count[sets.find(i)];
        for (unsigned i = 0; i < size; ++i) {
            unsigned root = sets.find(i);
            if (degree[i] + 1 != count[root]) count[root] = 0;
        }
        id.assign(size, missing);
        std::vector<unsigned> index(size, missing);
        for (unsigned a = 0; a < 2 * n; ++a)
            for (unsigned b = (a / 2 + 1) * 2; b < 2 * n; ++b) {
                unsigned k = key(a, b), root = sets.find(k);
                if (!count[root]) continue;
                if (index[root] == missing) {
                    index[root] = groups.size();
                    index[sets.find(k ^ 1)] = groups.size() + 1;
                    groups.resize(groups.size() + 2);
                }
                id[k] = index[root];
                groups[id[k]].push_back({a, b});
            }
        for (size_t i = 0; i < rows.size(); i += 2) {
            const Row &r = rows[i].first;
            if (at(r[0], r[1]) == missing && at(r[0], r[2]) == missing && at(r[0], r[3]) == missing)
                return false;
        }
        return true;
    } catch (const decoder::Miss &) {
        return false;
    }

    // Swap each pair with its reversed pair. This signed involution negates
    // the class score, fixing every assignment of score zero pointwise.
    // Accept only permutations preserving the whole certified partition.
    bool reflection(unsigned g, Permutation &move) const {
        work.charge(2 * n + 12 * binary.size());
        move.resize(2 * n);
        std::iota(move.begin(), move.end(), 0);
        for (auto [a, b] : groups[g]) {
            if (move[a] != a || move[b] != b) return false;
            move[a] = b ^ 1;
            move[b] = a ^ 1;
            move[a ^ 1] = b;
            move[b ^ 1] = a;
        }
        for (auto [a, b] : binary) {
            Pair p{move[a], move[b]};
            if (p[0] > p[1]) std::swap(p[0], p[1]);
            if (!std::binary_search(binary.begin(), binary.end(), p)) return false;
        }
        for (unsigned h = 0; h < groups.size(); h += 2) {
            const auto &pairs = groups[h];
            work.charge(pairs.size() + 1);
            auto [u, v] = pairs.front();
            unsigned target = at(move[u], move[v]);
            if (target == missing || groups[target].size() != pairs.size()) return false;
            for (auto [a, b] : pairs)
                if (at(move[a], move[b]) != target) return false;
        }
        return true;
    }
};

// A reflection can either change an independent sign or exchange two
// adjacent ranks. Verify the action on the signed coefficient vectors,
// so sorting is sound even when the generators have overlapping supports.
struct Symmetries {
    const Partition &p;
    std::vector<unsigned> signs, chain;
    struct Mirror {
        unsigned group;
        Permutation move;
        std::vector<int> score;
    };
    bool compatible(const Mirror &a, const Mirror &b, bool next) const {
        p.work.charge(p.n);
        for (unsigned v = 0; v < 2 * p.n; v += 2) {
            if (a.score[b.move[v]] != a.score[v] + next * b.score[v] ||
                b.score[a.move[v]] != b.score[v] + next * a.score[v])
                return false;
        }
        return true;
    }

    void discover() {
        std::vector<unsigned> order;
        for (unsigned g = 0; g < p.groups.size(); g += 2) order.push_back(g);
        p.work.charge(order.size() * (1 + std::bit_width(order.size())));
        std::stable_sort(order.begin(), order.end(),
                         [&](unsigned a, unsigned b) { return p.groups[a].size() > p.groups[b].size(); });
        // Only a heuristic limit. Omitting a symmetry costs speed.
        if (order.size() > 160) order.resize(160);
        std::vector<Mirror> candidates;
        for (unsigned g : order) {
            Permutation move;
            if (!p.reflection(g, move)) continue;
            p.work.charge(signs.size());
            auto image = [&](unsigned h) {
                auto [a, b] = p.groups[h].front();
                return p.at(move[a], move[b]);
            };
            if (signs.empty() ||
                (p.groups[g].size() == p.groups[signs.front()].size() &&
                 std::all_of(signs.begin(), signs.end(), [&](unsigned h) { return image(h) == h; }))) {
                signs.push_back(g);
                continue;
            }
            std::vector<int> score(2 * p.n);
            for (auto [a, b] : p.groups[g]) {
                score[a] = score[b] = 1;
                score[a ^ 1] = score[b ^ 1] = -1;
            }
            candidates.push_back({g, move, score});
            for (int &x : score) x = -x;
            candidates.push_back({g ^ 1, std::move(move), std::move(score)});
        }
        // Check the final set, including any signs chosen after a candidate.
        // Each allowed swap permutes these constraints and their weights.
        std::erase_if(candidates, [&](const Mirror &m) {
            p.work.charge(signs.size() * signs.size());
            for (auto h : signs) {
                auto [a, b] = p.groups[h].front();
                unsigned image = p.at(m.move[a], m.move[b]);
                if (std::find(signs.begin(), signs.end(), image) == signs.end()) return true;
            }
            return false;
        });
        for (const auto &start : candidates) {
            std::vector<const Mirror *> path{&start};
            while (path.size() < 15) {
                auto it = std::find_if(candidates.begin(), candidates.end(), [&](const Mirror &m) {
                    for (auto *h : path)
                        if (!compatible(*h, m, h == path.back())) return false;
                    return true;
                });
                if (it == candidates.end()) break;
                path.push_back(&*it);
            }
            if (path.size() > chain.size()) {
                chain.clear();
                for (auto *m : path) chain.push_back(m->group);
            }
        }
    }
};

// A bit denotes a signed literal forced true. Propagate all binary
// implications at once, then trail only the newly strict directions.
template <unsigned Words> struct Search {
    using Mask = std::array<uint64_t, Words>;
    const Partition &p;
    const Symmetries &sym;
    std::vector<Mask> force, active;
    std::vector<unsigned> order, trail;
    std::vector<uint8_t> strict;
    mpz_class answer = 0;
    uint64_t nodes = 0;
    static void set(Mask &m, unsigned a) { m[a / 64] |= uint64_t(1) << (a % 64); }
    static bool has(const Mask &m, unsigned a) { return (m[a / 64] >> (a % 64)) & 1; }
    static unsigned size(const Mask &m) {
        unsigned s = 0;
        for (auto w : m) s += std::popcount(w);
        return s;
    }

    Search(const Partition &partition, const Symmetries &symmetries)
        : p(partition), sym(symmetries), force(2 * p.n), active(2 * p.n), order(p.n),
          strict(p.groups.size()) {
        p.work.charge(4 * p.n * p.n * (Words + 2));
        for (unsigned a = 0; a < 2 * p.n; ++a) set(force[a], a);
        auto clause = [&](Pair ab) {
            auto [a, b] = ab;
            set(force[a ^ 1], b);
            set(force[b ^ 1], a);
        };
        for (auto ab : p.binary) clause(ab);
        for (unsigned g : sym.signs)
            for (auto ab : p.groups[g]) clause(ab);
        for (unsigned g : sym.chain)
            for (auto ab : p.groups[g]) clause(ab);
        for (unsigned a = 0; a < 2 * p.n; ++a)
            for (auto &row : force)
                if (has(row, a))
                    for (unsigned i = 0; i < Words; ++i) row[i] |= force[a][i];

        for (unsigned g = 0; g < p.groups.size(); g += 2) {
            auto possible = [&](unsigned h) {
                for (auto [a, b] : p.groups[h])
                    if (!has(force[a], b ^ 1)) return true;
                return false;
            };
            if (!possible(g) || !possible(g ^ 1)) continue;
            for (auto [a, b] : p.groups[g]) {
                set(active[a], b);
                set(active[b], a);
                set(active[a ^ 1], b ^ 1);
                set(active[b ^ 1], a ^ 1);
            }
        }
        std::iota(order.begin(), order.end(), 0);
        std::vector<bool> used(p.n);
        for (auto [a, b] : p.binary) used[a / 2] = used[b / 2] = true;
        for (auto &group : p.groups)
            for (auto [a, b] : group) used[a / 2] = used[b / 2] = true;
        std::erase_if(order, [&](unsigned i) { return !used[i]; });
        std::vector<unsigned> rank(p.n);
        for (unsigned i = 0; i < p.n; ++i) rank[i] = std::max(size(force[2 * i]), size(force[2 * i + 1]));
        std::stable_sort(order.begin(), order.end(),
                         [&](unsigned a, unsigned b) { return rank[a] > rank[b]; });
    }

    void leaf(const Mask &assigned) {
        auto changed = [&](unsigned g) {
            p.work.charge(p.groups[g].size());
            for (auto [a, b] : p.groups[g])
                if (has(assigned, a) && has(assigned, b)) return true;
            return false;
        };
        unsigned signs = 0;
        for (unsigned g : sym.signs) signs += changed(g);
        // Insert each next key in all positions. A run of tied keys
        // contributes only one position. 16! fits in uint64_t.
        uint64_t ways = 1, equal = 1;
        for (unsigned i = 0; i < sym.chain.size(); ++i) {
            equal = changed(sym.chain[i]) ? 1 : equal + 1;
            ways = ways * (i + 2) / equal;
        }
        answer += circuit::integer(ways) << signs;
    }

    bool extend(Mask &assigned, const Mask &implications) {
        for (unsigned i = 0; i < Words; ++i) {
            uint64_t all = assigned[i] | implications[i];
            if (all & (all >> 1) & 0x5555555555555555ULL) return false;
            for (auto bits = implications[i] & ~assigned[i]; bits; bits &= bits - 1) {
                unsigned a = 64 * i + std::countr_zero(bits);
                p.work.charge(Words);
                for (unsigned j = 0; j < Words; ++j) {
                    auto hits = assigned[j] & active[a][j];
                    p.work.charge(std::popcount(hits));
                    for (; hits; hits &= hits - 1) {
                        unsigned b = 64 * j + std::countr_zero(hits);
                        unsigned g = p.at(a, b);
                        if (strict[g ^ 1]) return false;
                        if (!strict[g]) {
                            strict[g] = 1;
                            trail.push_back(g);
                        }
                    }
                }
                set(assigned, a);
            }
        }
        return true;
    }

    void visit(const Mask &assigned, unsigned i) {
        ++nodes;
        p.work.charge(Words + 1);
        unsigned start = i;
        while (i < order.size() && (has(assigned, 2 * order[i]) || has(assigned, 2 * order[i] + 1))) ++i;
        p.work.charge(i - start);
        if (i == order.size()) {
            leaf(assigned);
            return;
        }
        size_t saved = trail.size();
        for (unsigned a : {2 * order[i], 2 * order[i] + 1}) {
            Mask next = assigned;
            if (extend(next, force[a])) visit(next, i + 1);
            while (trail.size() > saved) {
                strict[trail.back()] = 0;
                trail.pop_back();
            }
        }
    }
};

template <class Rows>
std::optional<mpz_class> count(unsigned n, const Rows &rows, Budget &work, std::string &detail) {
    if (n < 4 || n > 512 || rows.size() < 2 || rows.size() > 4'000'000) return {};
    if (rows.front().size() == 3 || rows.front().size() > 4) return {};
    Partition p{n, work, {}, {}, {}};
    if (!p.read(rows)) return {};
    Symmetries sym{p, {}, {}};
    sym.discover();
    // Two-pair classes merely restate a single complementary clause pair.
    // Without compression or a reflection, prefer the existing backends
    // (in particular, bit-encoded finite-domain tables).
    if (sym.signs.empty() && (n > 20 || std::none_of(p.groups.begin(), p.groups.end(),
                                                     [](const auto &g) { return g.size() > 2; })))
        return {};
    auto run = [&]<unsigned W>() {
        Search<W> search(p, sym);
        search.visit({}, 0);
        detail = "signed comparisons signs=" + std::to_string(sym.signs.size()) +
                 " swaps=" + std::to_string(sym.chain.size()) + " nodes=" + std::to_string(search.nodes);
        search.answer <<= n - search.order.size();
        return search.answer;
    };
    if (n <= 32) return run.template operator()<1>();
    if (n <= 256) return run.template operator()<8>();
    return run.template operator()<16>();
}
} // namespace GanakInt::labels::comparisons
