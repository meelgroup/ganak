// SPDX-License-Identifier: MIT
#pragma once

#include "circuit/formula.hpp"
#include <utility>

// Inline signed ORs before structural counting. Both the input and the
// returned clauses use their own variable numbering. Unmentioned variables
// are retained. The caller protects visible bits of a strict projection and
// every variable carrying a non-unit price.
namespace GanakInt::or_normalize {
using circuit::Budget;
using circuit::Clause;
using circuit::Clauses;
using circuit::Projection;
using circuit::var_of;

struct Result {
    unsigned n = 0;
    Clauses clauses;
    std::vector<uint32_t> remap; // one based, zero for an eliminated output
};

inline constexpr uint64_t default_work = 1ULL << 28;

namespace detail {
inline int literal(int x) { return x; }
template<class Lit> int literal(Lit x) {
    return x.sign() ? -int(x.var()+1) : int(x.var()+1);
}

struct Occurrences {
    uint32_t binary = 0, other = 0, row = 0;
};

// Reading CMSat rows directly avoids a second copy of binary-heavy CNFs.
template<class Rows>
std::optional<Result> run(int n, const Rows &rows, const Projection &protect, Budget &b,
                          bool full_count) {
    b.charge(8ULL*n + rows.size());
    std::vector<Occurrences> occurrence(2*n+1);
    auto occ = [&](int x) -> Occurrences & { return occurrence[n+x]; };
    uint64_t literals = 0;
    Projection pinned(n+1);
    for (uint32_t i = 0; i < rows.size(); ++i) {
        const auto &c = rows[i];
        b.charge(c.size());
        literals += c.size();
        for (auto lit : c) {
            int x = literal(lit);
            if (!x || x < -n || x > n) return {};
            if (c.size() == 1) pinned[var_of(x)] = 1;
            if (c.size() == 2) ++occ(x).binary;
            else {
                ++occ(x).other;
                occ(x).row = i;
            }
        }
    }

    // Only one nonbinary occurrence of -g, the reverse clause
    // (-g | x1 | ... | xk). Further occurrences in binary implications
    // (-g | p) are common for inputs of parent gates. Keep polarity
    // boundaries and skip candidates with more such edges than parent rows.
    auto candidate = [&](int g) {
        const auto &rev = occ(-g);
        if (rev.other != 1 || protect[var_of(g)] || pinned[var_of(g)] || rev.binary > occ(g).other) return false;
        size_t size = rows[rev.row].size();
        return size >= 3 && occ(g).binary >= size-1;
    };
    Clause candidates;
    for (int g = -n; g <= n; ++g)
        if (g && candidate(g)) candidates.push_back(g);
    if (candidates.empty()) return {};

    b.charge(8ULL*n + 2*rows.size());
    std::vector<int> chosen(rows.size());
    std::vector<uint8_t> drop(rows.size());
    Clause output(n+1), queue;
    // At a pinned, protected or opposite-polarity boundary an implication
    // (-g | p) may stay and be expanded into one binary per leaf. Keep
    // other mixed uses intact unless the parent itself is inlined.
    auto boundary = [&](int p) {
        return (!occ(p).other && !occ(-p).binary) || protect[var_of(p)] || pinned[var_of(p)];
    };
    {
        // Index only the possible outputs. The two signs of a variable
        // cannot both qualify (one would need two binary and at most one
        // binary occurrence). No hashing or pairwise scan of long clauses.
        std::vector<std::vector<uint32_t>> binary(2*n+1);
        Clause parents(n+1);
        for (int g : candidates) binary[n+g].reserve(occ(g).binary);
        for (uint32_t i = 0; i < rows.size(); ++i)
            if (rows[i].size() == 2)
                for (auto lit : rows[i]) {
                    int g = literal(lit);
                    if (candidate(g)) binary[n+g].push_back(i);
                    int p = literal(rows[i][0]) + literal(rows[i][1]) - g;
                    if (candidate(-g) && !boundary(p)) ++parents[var_of(g)];
                }

        // If a clique gives several orientations, favour the output with
        // a long consumer, then the fewest external uses to limit copying.
        auto cost = [&](int g) {
            return std::pair{!occ(g).other, occ(g).binary + occ(g).other};
        };
        std::vector<uint32_t> witness(2*n+1);
        auto prove = [&](int g, bool remove) {
            const auto &reverse = rows[occ(-g).row];
            b.charge(2 * (binary[n+g].size() + reverse.size()));
            for (auto i : binary[n+g]) {
                int x = literal(rows[i][0]) + literal(rows[i][1]) - g;
                witness[n-x] = i+1;
            }
            bool valid = true;
            for (auto lit : reverse) {
                int x = literal(lit);
                if (x == -g) continue;
                if (x == g || !witness[n+x]) valid = false;
                else if (remove && !drop[witness[n+x]-1]) {
                    drop[witness[n+x]-1] = 1;
                    if (!boundary(g) && candidate(x) && chosen[occ(-x).row] == x &&
                        !--parents[var_of(x)]) queue.push_back(x);
                }
            }
            for (auto i : binary[n+g]) {
                int x = literal(rows[i][0]) + literal(rows[i][1]) - g;
                witness[n-x] = 0;
            }
            return valid;
        };
        // A symmetric group can encode an entire domain with no
        // distinguished auxiliary. Preserve that structure on a tie
        // instead of making the view depend on the input numbering.
        std::vector<uint8_t> tied(n+1);
        for (int g : candidates) {
            if (!prove(g, false)) continue;
            int &best = chosen[occ(-g).row];
            if (!best || cost(g) < cost(best)) best = g;
            else if (cost(g) == cost(best)) tied[var_of(best)] = 1;
        }
        for (int g : candidates)
            if (tied[var_of(g)] && chosen[occ(-g).row] == g) chosen[occ(-g).row] = 0;
        // Peel roots first. Every dependency x -> g consumes the distinct
        // witness (-x | g) before releasing x. A cycle cannot be peeled.
        // An opposite-sign dependency would need a second reverse row
        // or a second orientation of one row, both excluded above.
        for (int g : candidates)
            if (chosen[occ(-g).row] == g && !parents[var_of(g)]) queue.push_back(g);
        if (queue.empty()) return {};
        for (size_t j = 0; j < queue.size(); ++j) {
            int g = queue[j];
            auto i = occ(-g).row;
            output[var_of(g)] = g;
            drop[i] = 1;
            prove(g, true);
        }
    }

    auto inputs = [&](int g, auto visit) {
        const auto &c = rows[occ(-g).row];
        b.charge(c.size());
        for (auto lit : c) {
            int x = literal(lit);
            if (x != -g) visit(x);
        }
    };
    Result result;
    result.remap.resize(n+1);
    for (int v = 1; v <= n; ++v)
        if (!output[v]) result.remap[v] = ++result.n;
    if (queue.size() != n-result.n) return {};

    // Every assignment to the retained bits extends uniquely by evaluating
    // the DAG. Drop the union of its defining clauses, substituting in ALL
    // remaining rows. A positive occurrence splices in a disjunction. A
    // remaining negative binary use (-g | p) becomes one implication per
    // leaf, e.g. the forward direction of a retained parent definition.
    // Visit shared prefixes at most once per expansion, without recursion.
    std::vector<uint8_t> seen(2*n+1);
    auto expand = [&](Clause &leaves) {
        queue.clear();
        auto push = [&](int x) {
            if (!seen[n+x]) {
                seen[n+x] = 1;
                queue.push_back(x);
            }
        };
        for (int x : leaves) push(x);
        leaves.clear();
        bool tautology = false;
        for (size_t j = 0; j < queue.size(); ++j) {
            int x = queue[j];
            if (output[var_of(x)] == x) inputs(x, push);
            else {
                tautology |= seen[n-x];
                int v = int(result.remap[var_of(x)]);
                leaves.push_back(x < 0 ? -v : v);
            }
        }
        for (int x : queue) seen[n+x] = 0;
        return !tautology;
    };
    b.charge(rows.size() + literals);
    result.clauses.reserve(rows.size());
    // Never grow the number of row headers. Allow 64 MiB more literal
    // storage for expanding shared disjunctions.
    literals += 1U << 24;
    auto emit = [&](const Clause &c) {
        if (result.clauses.size() == rows.size() || c.size() > literals) return false;
        literals -= c.size();
        result.clauses.push_back(c);
        return true;
    };
    Clause positive, negative;
    for (uint32_t i = 0; i < rows.size(); ++i) {
        if (drop[i]) continue;
        positive.clear();
        negative.clear();
        for (auto lit : rows[i]) {
            int x = literal(lit);
            if (output[var_of(x)] == -x) negative.push_back(-x);
            else positive.push_back(x);
        }
        // A surviving (-g | p) would distribute one implication into
        // many and change the fan-in of a retained circuit. For full
        // counts keep that representation unless p is fixed or protected.
        // For projection the flattened network can expose hidden witnesses.
        if (full_count && !negative.empty()) {
            if (positive.size() != 1) return {};
            int v = var_of(positive.front());
            if (!pinned[v] && !protect[v]) return {};
        }
        if (!expand(positive)) continue;
        if (negative.empty()) {
            if (!emit(positive)) return {};
        } else {
            if (negative.size() != 1) return {};
            expand(negative);
            b.charge(negative.size() * (1+positive.size()));
            for (int x : negative) {
                positive.push_back(-x);
                if (!emit(positive)) return {};
                positive.pop_back();
            }
        }
    }
    return result;
}
} // namespace detail

template<class Rows>
std::optional<Result> normalize(unsigned n, const Rows &rows, const Projection &protect, Budget &b,
                                bool full_count = false) try {
    // At most 2^21 signed slots and 2^24 row indices, keeping the copy of
    // the vector headers under 384 MiB on a 64-bit build.
    if (!n || n > (1U << 20) || rows.size() > (1U << 24) || protect.size() != n+1) return {};
    return detail::run(int(n), rows, protect, b, full_count);
} catch (const circuit::OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::or_normalize
