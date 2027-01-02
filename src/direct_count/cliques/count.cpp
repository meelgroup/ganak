// SPDX-License-Identifier: MIT
#include "count.hpp"

#include <array>
#include <bit>
#include <bitset>
#include <set>
#include <unordered_map>

namespace GanakInt::cliques {
namespace {

// A core has at most 45 edges. A word holds its entire triangle and
// every orbit size. The input itself may have up to 66 edge variables.
constexpr unsigned max_vertices = 12;
using EdgeSet = std::bitset<max_vertices * (max_vertices - 1) / 2>;
constexpr unsigned max_core = max_vertices - 2;
constexpr unsigned max_clique = 5;
using Family = std::array<unsigned, max_clique + 1>;
using Families = std::array<Family, 2>; // indexed by the forbidden edge value
using Mask = uint64_t;

struct Row {
    EdgeSet edges;
    EdgeSet negative;
};

// Two edges of K_n occur together most often when adjacent. For each
// adjacent pair, their common neighbors are the other spokes of the
// shared vertex, plus the isolated closing edge of the triangle (n >= 5).
// This only proposes an interpretation. Verify every edge and row below.
bool endpoints(unsigned n, const std::vector<Row> &rows, std::vector<unsigned> &ends) {
    const unsigned e = ends.size();
    std::vector<std::vector<unsigned>> together(e, std::vector<unsigned>(e));
    unsigned peak = 0;
    for (const auto &r : rows)
        for (unsigned i = 0; i < e; ++i)
            if (r.edges[i])
                for (unsigned j = i + 1; j < e; ++j)
                    if (r.edges[j]) peak = std::max(peak, ++together[i][j]);
    std::vector<EdgeSet> neighbors(e);
    for (unsigned i = 0; i < e; ++i)
        for (unsigned j = i + 1; j < e; ++j)
            if (together[i][j] == peak) {
                neighbors[i].set(j);
                neighbors[j].set(i);
            }
    std::vector<EdgeSet> stars;
    for (unsigned i = 0; i < e; ++i)
        for (unsigned j = i + 1; j < e; ++j) {
            if (!neighbors[i][j]) continue;
            EdgeSet common = neighbors[i] & neighbors[j];
            EdgeSet star;
            star.set(i).set(j);
            for (unsigned a = 0; a < e; ++a)
                if (common[a] && (neighbors[a] & common).any()) star.set(a);
            if (std::find(stars.begin(), stars.end(), star) == stars.end()) stars.push_back(star);
        }
    if (stars.size() != n) return false;
    for (unsigned i = 0; i < n; ++i)
        for (unsigned j = 0; j < e; ++j)
            if (stars[i][j]) ends[j] |= 1u << i;
    std::set<unsigned> pairs;
    for (auto p : ends)
        if (std::popcount(p) != 2 || !pairs.insert(p).second) return false;
    return true; // C(n,2) different pairs
}

bool recognize(unsigned variables, const circuit::Clauses &cnf, unsigned &n, unsigned &unused,
               Families &families) {
    std::vector<unsigned> occ(variables + 1), edge(variables + 1);
    for (const auto &cl : cnf) {
        if (cl.size() != 4 && cl.size() != 7 && cl.size() != 11) return false;
        for (int lit : cl) ++occ[circuit::var_of(lit)];
    }
    unsigned e = 0;
    for (unsigned v = 1; v <= variables; ++v) {
        if (occ[v] == 0) ++unused;
        if (occ[v] > 1) edge[v] = e++;
    }
    if (e + unused + cnf.size() != variables) return false;
    n = 5;
    while (n <= max_vertices && n * (n - 1) / 2 < e) ++n;
    if (n > max_vertices || e != n * (n - 1) / 2) return false;

    std::vector<Row> rows;
    for (const auto &cl : cnf) {
        unsigned leaves = 0;
        Row row;
        for (int lit : cl) {
            unsigned v = circuit::var_of(lit);
            if (occ[v] == 1) {
                ++leaves; // one private variable of either sign
                continue;
            }
            if (row.edges[edge[v]]) return false;
            row.edges.set(edge[v]);
            row.negative.set(edge[v], lit < 0);
        }
        if (leaves != 1) return false;
        rows.push_back(row);
    }

    // Complementing any shared variable is a bijection on models.
    // Infer a consistent choice of polarity along overlapping rows.
    // For a connected incidence graph one arbitrary starting edge
    // fixes all the others, up to swapping the two colors together.
    EdgeSet known, flip;
    known.set(0);
    while (known.count() < e) {
        EdgeSet before = known;
        for (const auto &row : rows) {
            EdgeSet shared = known & row.edges;
            if (shared.none() || shared == row.edges) continue;
            EdgeSet signs = (row.negative ^ flip) & shared;
            if (signs.any() && signs != shared) return false;
            flip |= signs.any() ? (row.edges ^ row.negative) : row.negative;
            known |= row.edges;
        }
        if (before == known) return false;
    }
    std::vector<unsigned> ends(e);
    if (!endpoints(n, rows, ends)) return false;

    // Exactly the full set of edges on the inferred support. Check the
    // multiplicity for *every* vertex subset, including missing subsets.
    std::vector<std::array<unsigned, 2>> counts(1u << n);
    for (const auto &r : rows) {
        EdgeSet signs = (r.negative ^ flip) & r.edges;
        if (signs.any() && signs != r.edges) return false;
        unsigned support = 0;
        for (unsigned b = 0; b < e; ++b)
            if (r.edges[b]) support |= ends[b];
        unsigned k = std::popcount(support);
        if (k > max_clique || r.edges.count() != k * (k - 1) / 2) return false;
        ++counts[support][signs.any()];
    }
    for (unsigned s = 1; s < counts.size(); ++s) {
        unsigned k = std::popcount(s);
        if (k < 3 || k > max_clique) continue;
        for (unsigned c : {0u, 1u}) {
            if (s == (1u << k) - 1) families[c][k] = counts[s][c];
            if (counts[s][c] != families[c][k]) return false;
        }
    }
    return true;
}

using Graph = std::array<unsigned, max_core>; // adjacency masks
using Orbits = std::unordered_map<Mask, uint64_t>;

// Ordered partition into cells, initially grouped by degree. Choose
// the first vertex from the first cell, splitting every cell by its
// adjacency to that vertex. The split fixes the whole first row of the
// upper triangle. Take the smallest complete triangle over tied choices.
// Equal keys always mean isomorphism: the key stores every edge.
Mask encode(const Graph &g, unsigned size, const Graph &cells, unsigned num,
            circuit::Budget &work) {
    if (size <= 1) return 0;
    Mask best = UINT64_MAX;
    for (unsigned choices = cells[0]; choices; choices &= choices - 1) {
        work.charge();
        unsigned i = std::countr_zero(choices);
        unsigned rest = choices & (choices - 1);
        // A transposition of twins leaves this graph and partition intact.
        while (rest) {
            unsigned j = std::countr_zero(rest);
            if (((g[i] ^ g[j]) & ~((1u << i) | (1u << j))) == 0) break;
            rest &= rest - 1;
        }
        if (rest) continue;
        Graph next;
        unsigned length = 0, pos = 0, row = 0;
        for (unsigned k = 0; k < num; ++k) {
            unsigned cell = cells[k] & ~(1u << i);
            if (unsigned no = cell & ~g[i]) {
                next[length++] = no;
                pos += std::popcount(no);
            }
            if (unsigned yes = cell & g[i]) {
                next[length++] = yes;
                unsigned bits = std::popcount(yes);
                row |= ((1u << bits) - 1) << pos;
                pos += bits;
            }
        }
        Mask suffix = encode(g, size - 1, next, length, work);
        best = std::min(best, row | (suffix << (size - 1)));
    }
    return best;
}

Graph decode(unsigned size, Mask key) {
    Graph g{};
    for (unsigned i = 0; i < size; ++i)
        for (unsigned j = i + 1; j < size; ++j) {
            if (key & 1) {
                g[i] |= 1u << j;
                g[j] |= 1u << i;
            }
            key >>= 1;
        }
    return g;
}

// Each labeled graph has exactly one predecessor on deleting the last
// label. For isomorphic predecessors the corresponding neighborhood sets
// are in bijection, so we can extend a representative with its full weight.
Orbits graphs(unsigned size, circuit::Budget &work) {
    Orbits current{{0, 1}};
    uint64_t permutations = 1;
    for (unsigned n = 1; n < size; ++n) {
        Orbits next;
        work.charge(current.size() * (uint64_t(1) << n));
        permutations *= n + 1;
        // Reserve by the number of labeled graphs divided by the
        // group size. This avoids a large late rehash on sparse cores.
        if (n + 1 == size)
            next.reserve((uint64_t(1) << (size * (size - 1) / 2)) / permutations);
        for (auto [key, freq] : current) {
            const Graph base = decode(n, key);
            // At the last step, visit just the sparser member of each
            // complementary pair. Keep both when edge counts tie.
            const int max_added = n + 1 == size
                ? int(size * (size - 1) / 4) - std::popcount(key) : int(n);
            for (unsigned s = 0; s < (1u << n); ++s) {
                int chosen_degree = std::popcount(s);
                if (chosen_degree > max_added) continue;
                Graph g = base;
                g[n] = s;
                for (unsigned b = s; b; b &= b - 1) g[std::countr_zero(b)] |= 1u << n;
                bool minimum = true;
                for (unsigned i = 0; i < n; ++i)
                    if (std::popcount(g[i]) < chosen_degree) {
                        minimum = false;
                        break;
                    }
                if (!minimum) continue;
                Graph degree{}, cells;
                for (unsigned i = 0; i <= n; ++i) degree[std::popcount(g[i])] |= 1u << i;
                unsigned length = 0;
                for (unsigned cell : degree)
                    if (cell) cells[length++] = cell;
                // Only insert a vertex of minimum degree. In the orbit
                // of a graph with t vertices of minimum degree, exactly
                // t/(n+1) of labelings have the last label in that set.
                // Delay division until the entire orbit is accumulated.
                next[encode(g, n + 1, cells, length, work)] += freq;
            }
        }
        for (auto &[key, freq] : next) {
            Graph g = decode(n + 1, key);
            int minimum = std::popcount(g[0]); // encoding uses degree order
            unsigned ties = 0;
            for (unsigned i = 0; i <= n; ++i) ties += std::popcount(g[i]) == minimum;
            freq = freq * (n + 1) / ties;
        }
        current.swap(next);
    }
    return current;
}

// A monochromatic clique uses zero, one or both extra vertices. In the
// last case the remaining vertices must lie in their common neighborhood.
constexpr unsigned max_subsets = 1u << max_core;
// At most 4096 clauses, hence each penalty fits in 16 bits.
using Table = std::array<uint16_t, max_subsets>;

// One byte per clique order. No carries between fields, since even
// the complete core has at most binom(10,5) = 252 cliques of any order.
// The low byte counts singletons. A clique either avoids v or consists
// of v and a clique in the remaining neighborhood (possibly empty).
using Packed = std::array<uint64_t, max_subsets>;
static_assert(max_core <= 10 && max_clique <= 8);

void build_tables(const Graph &g, unsigned full, Packed &red, Packed &blue) {
    red[0] = blue[0] = 0;
    for (unsigned s = 1; s <= full; ++s) {
        unsigned rest = s & (s - 1), neighbors = g[std::countr_zero(s)];
        red[s] = red[rest] + 1 + (red[rest & neighbors] << 8);
        blue[s] = blue[rest] + 1 + (blue[rest & ~neighbors] << 8);
    }
}

unsigned penalties(const Packed &cliques, unsigned full, unsigned color,
                   const Family &copies, Table &single, Table &both) {
    unsigned base = 0;
    for (unsigned k = 3; k <= max_clique; ++k) {
        if (!copies[k]) continue;
        base += copies[k] * ((cliques[full] >> (8 * (k - 1))) & 255);
        unsigned reverse = color ? 0 : full;
        for (unsigned s = 0; s <= full; ++s) {
            unsigned pair = unsigned(cliques[s] >> (8 * (k - 3)));
            single[reverse ^ s] += copies[k] * ((pair >> 8) & 255);
            both[s] += copies[k] * (pair & 255);
        }
    }
    return base;
}

// For one value of the edge between the last two vertices, write x(S)
// for the weight of choosing neighborhood S, and y(U) for the weight
// of the cliques completed at the intersection U. Möbius inversion
// gives y(U) = sum_{V subset U} h(V). Interchanging the sums yields
//
//   sum_{S,T} x(S) x(T) y(S & T) = sum_V h(V) (sum_{S superset V} x(S))^2.
//
// Scale each negative power of two by the largest penalty in its table.
// The original nonnegative sum bounds the result, even if intermediate
// terms wrap modulo the accumulator width. Both transforms use
// exact arithmetic, guarded separately. Wider cases use direct pairs.
struct Transforms {
    std::array<uint64_t, max_subsets> sums;
    std::array<int64_t, max_subsets> diff;

    // Fixed strides let the compiler vectorize without per-block
    // alias checks. Each level visits exactly count/2 pairs.
    template<unsigned bit = 1>
    void run(unsigned count) {
        for (unsigned block = 0; block < count; block += 2 * bit)
            for (unsigned j = block; j < block + bit; ++j) {
                sums[j] += sums[j + bit];
                diff[j + bit] -= diff[j];
            }
        if constexpr (2 * bit < max_subsets)
            if (2 * bit < count) run<2 * bit>(count);
    }
};

bool transformed(unsigned size, unsigned available, const Table &single, const Table &both,
                 mpz_class &result) {
    unsigned count = 1u << size;
    unsigned lo = single[0], hi = lo;
    for (unsigned s = 0; s < count; ++s) {
        lo = std::min<unsigned>(lo, single[s]);
        hi = std::max<unsigned>(hi, single[s]);
    }
    // The pair penalty counts cliques in an induced subgraph and
    // increases monotonically with the set.
    unsigned peak = both[count - 1];
    unsigned bits = hi - lo + size;
    if (bits >= 64 || peak + size >= 63) return false;

    Transforms tables;
    auto &[sums, diff] = tables;
    for (unsigned s = 0; s < count; ++s) {
        sums[s] = uint64_t(1) << (hi - single[s]);
        diff[s] = int64_t(1) << (peak - both[s]);
    }
    tables.run(count);

#ifdef __SIZEOF_INT128__
    using Word = __uint128_t;
#else
    using Word = uint64_t;
#endif
    if (2 * bits + peak < sizeof(Word) * 8) {
        Word total = 0;
        for (unsigned s = 0; s < count; ++s)
            total += Word(sums[s]) * sums[s] * Word(diff[s]);
        mpz_import(result.get_mpz_t(), 1, 1, sizeof(total), 0, 0, &total);
    } else {
        // Both transforms still fit. Widen only the dot product, also
        // on compilers without 128-bit integers. Avoid narrowing the
        // operands on ABIs with 32-bit unsigned long.
        mpz_class term, scale;
        for (unsigned s = 0; s < count; ++s) {
            if (!diff[s]) continue;
            uint64_t magnitude = diff[s] > 0 ? diff[s] : -diff[s];
            if constexpr (sizeof(unsigned long) >= sizeof(uint64_t)) {
                mpz_set_ui(term.get_mpz_t(), sums[s]);
                term *= term;
                if (diff[s] > 0) mpz_addmul_ui(result.get_mpz_t(), term.get_mpz_t(), magnitude);
                else mpz_submul_ui(result.get_mpz_t(), term.get_mpz_t(), magnitude);
            } else {
                mpz_import(term.get_mpz_t(), 1, 1, sizeof(sums[s]), 0, 0, &sums[s]);
                term *= term;
                mpz_import(scale.get_mpz_t(), 1, 1, sizeof(magnitude), 0, 0, &magnitude);
                if (diff[s] > 0) mpz_addmul(result.get_mpz_t(), term.get_mpz_t(), scale.get_mpz_t());
                else mpz_submul(result.get_mpz_t(), term.get_mpz_t(), scale.get_mpz_t());
            }
        }
    }

    // The core, the two stars and the shared edge own disjoint clause
    // sets. Even their separate maximum penalties fit in the clause count.
    result <<= available - 2 * hi - peak;
    return true;
}

mpz_class extend(unsigned size, unsigned available, const Table &single, const Table &both,
                 circuit::Budget &work) {
    const unsigned count = 1u << size;
    work.charge(count * (size + 4));
    mpz_class value = 0;
    if (transformed(size, available, single, both, value)) return value;
    // No histogram ever spans multiple cores. Even for a 66-edge
    // formula each bin has at most 2^20 ordered pairs.
    work.charge(count * (count + 1) / 2);
    std::vector<unsigned> hist(available + 1);
    for (unsigned s = 0; s < count; ++s) {
        for (unsigned t = 0; t < s; ++t)
            hist[single[s] + single[t] + both[s & t]] += 2;
        ++hist[2 * single[s] + both[s]];
    }
    mpz_class answer = 0;
    for (unsigned p = 0; p <= available; ++p)
        if (hist[p]) answer += mpz_class(hist[p]) << (available - p);
    return answer;
}

// A violated edge disjunction forces its private literal. Every other
// private variable is free. Evaluate both connecting edge colors.
mpz_class contribution(unsigned size, unsigned clauses, const Families &families,
                       const Packed &red, const Packed &blue, circuit::Budget &work) {
    unsigned full = (1u << size) - 1;
    Table single{}, red_pair{}, blue_pair{};
    unsigned available = clauses - penalties(red, full, 1, families[1], single, red_pair);
    available -= penalties(blue, full, 0, families[0], single, blue_pair);
    auto result = extend(size, available, single, red_pair, work);
    std::reverse(single.begin(), single.begin() + full + 1);
    result += extend(size, available, single, blue_pair, work);
    return result;
}

} // namespace

std::optional<mpz_class> count(unsigned variables, const circuit::Clauses &rows,
                               circuit::Budget &work, std::string &detail) {
    if (rows.empty() || rows.size() > 4096 || variables > 16384 || rows.size() + 10 > variables)
        return {};
    work.charge(variables + rows.size() * 64);
    unsigned n = 0, unused = 0;
    Families families{};
    if (!recognize(variables, rows, n, unused, families)) return {};
    if (n == 12) {
        // At this order large penalties would require too many slow pairs.
        for (const auto &f : families)
            if (f[5] || f[3] + f[4] > 1) return {};
    }

    const unsigned size = n - 2, full = (1u << size) - 1;
    auto cores = graphs(size, work);
    detail = std::to_string(n) + " vertices, " + std::to_string(cores.size()) + " stored core orbits";
    work.charge(cores.size() * uint64_t(full + 1) * 2 * max_clique);

    mpz_class answer = 0;
    for (auto [key, weight] : cores) {
        Packed red, blue;
        build_tables(decode(size, key), full, red, blue);
        auto extensions = contribution(size, rows.size(), families, red, blue, work);
        // Complementation preserves the number of labelings. Identical
        // families have the same weight after swapping all colors. For
        // unequal families reuse the tables, exchanging red and blue.
        if (2 * unsigned(std::popcount(key)) < size * (size - 1) / 2) {
            if (families[0] == families[1]) weight *= 2;
            else extensions += contribution(size, rows.size(), families, blue, red, work);
        }
        answer += circuit::integer(weight) * extensions;
    }
    return answer << unused;
}

} // namespace GanakInt::cliques
