// SPDX-License-Identifier: MIT
#pragma once

#include "../circuit/simplify.hpp"
#include "../elimination/count.hpp"
#include "../elimination/dense.hpp"
#include "../elimination/diagram.hpp"

#include <bit>
#include <map>

namespace GanakInt::control {
namespace shared {
inline constexpr unsigned wide = 16;
using namespace circuit;
struct Limit {};

struct Counter {
    Budget &budget;
    std::map<Clause, mpz_class> cache;
    uint64_t stored = 0, live = 0;
    unsigned nodes = 0, hits = 0, guards = 0, sparse = 0;
    uint64_t tries = 0;

    std::optional<elimination::diagram::ADD> diagram;
    unsigned contractions = 0;

    explicit Counter(Budget &work) : budget(work) {}

    mpz_class solve(const Formula &f, unsigned depth) {
        if (depth > 256) throw Limit{};
        // Account for simultaneous parent copies, simplified components,
        // keys and scratch arrays. Dense elimination has its own cap.
        uint64_t bytes = 1024 + 128ULL * f.n + 384ULL * f.clauses.size();
        for (const auto &row : f.clauses) bytes += 48ULL * row.size();
        if ((live += bytes) > (120u << 20)) throw Limit{};
        budget.charge(f.n + f.clauses.size());
        auto u = simplify(f, budget);
        mpz_class result = 0;
        if (!u.unsatisfiable) {
            unsigned unused = 0;
            auto parts = components(u.formula, unused, budget);
            result = mpz_class(1) << (unused + u.free);
            for (const auto &p : parts) {
                result *= component(p, depth);
                if (!result) break;
            }
        }
        live -= bytes;
        return result;
    }

    mpz_class component(const Formula &f, unsigned depth) {
        // Components use contiguous local IDs and have no unused bits.
        // Match every signed literal and every clause boundary exactly.
        Clause key;
        for (const auto &row : f.clauses) {
            key.insert(key.end(), row.begin(), row.end());
            key.push_back(0);
        }
        budget.charge(key.size() * (2 + std::bit_width(cache.size())));
        if (auto it = cache.find(key); it != cache.end()) {
            ++hits;
            return it->second;
        }
        if (++nodes > 1000000) throw Limit{};
        auto result = split(f, depth + 1);
        auto bytes = 160 + 8ULL * key.size() + (f.n + 8) / 8;
        if (stored + bytes <= (48u << 20)) {
            stored += bytes;
            cache.emplace(std::move(key), result);
        }
        return result;
    }

    mpz_class split(const Formula &f, unsigned next) {
        const int n = int(f.n);
        const unsigned threshold = diagram ? 20 : wide;
        std::vector<unsigned> score(n + 1), freq(2 * n + 1);
        unsigned peak = 0;
        int decision = 1;
        for (const auto &row : f.clauses) {
            budget.charge(1 + 4 * row.size());
            for (int l : row) {
                if (row.size() > threshold) peak = std::max(peak, ++freq[n + l]);
                int x = var_of(l);
                score[x] += diagram ? 1 : 1 + 256 / row.size();
                if (score[x] > score[decision]) decision = x;
            }
        }

        if (diagram) decision = int(std::max_element(score.begin(), score.end()) - score.begin());

        // Pick a conjunction of pins falsifying a frequent disjunction G.
        // This is only an ordering heuristic. Verify full containment by
        // signed membership in each normalized clause before removing it.
        if (peak) {
            Clause mask(n + 1);
            size_t width = 0;
            const Clause *best = nullptr;
            for (const auto &row : f.clauses) {
                if (row.size() <= threshold) continue;
                size_t weight = 0;
                for (int l : row) weight += freq[n + l] == peak;
                if (weight > width) {
                    width = weight;
                    best = &row;
                }
            }
            if (width > 1) {
                ++guards;
                for (int l : *best)
                    if (freq[n + l] == peak) mask[var_of(l)] = l;
                Formula rest{f.n, {}};
                for (const auto &row : f.clauses) {
                    size_t count = 0;
                    for (int l : row) count += mask[var_of(l)] == l;
                    if (count != width) rest.clauses.push_back(row);
                }
                // F and rest coincide when G is true. Count that side
                // by subtraction, and retain all of F when G is false.
                // Keep the original variable universe in all three terms.
                auto answer = solve(rest, next);
                auto pinned = f;
                for (int l : mask)
                    if (l) {
                        rest.clauses.push_back({-l});
                        pinned.clauses.push_back({-l});
                    }
                answer -= solve(rest, next);
                if (answer < 0) throw Limit{};
                answer += solve(pinned, next);
                return answer;
            }
        } else if (diagram) {
            // Condition high-fanout selectors first. For smaller scopes,
            // combine factors and sum out the last shared variable in a
            // single pass. If a diagram fills, discard it and resume
            // Shannon splitting on the original component.
            if (f.n <= 1024 && score[decision] < 100) {
                auto order = elimination::diagram::order(f, budget);
                if (!order.empty()) {
                    diagram->reset(f.n);
                    try {
                        auto answer = diagram->count(f, order);
                        ++contractions;
                        return answer;
                    } catch (const elimination::diagram::Capacity &) {
                    }
                }
            }
        } else {
            // After a common guard disappears, many clauses can share
            // the same small scope. Merge these into sparse factors
            // before considering dense tables or another branch.
            if (f.n >= 32 && tries < 24000000) {
                std::string info;
                auto before = budget.used();
                auto z = budget.limited(
                    4000000, [&](Budget &b) { return elimination::count(f.n, f.clauses, b, info); });
                if (z) {
                    ++sparse;
                    return *z;
                }
                tries += budget.used() - before;
                if (!budget.remaining()) throw OutOfBudget{};
            }
            try {
                auto z = budget.limited(3500000, [&](Budget &b) { return elimination::count_dense(f, b); });
                if (z) return *z;
            } catch (const OutOfBudget &) {
                if (!budget.remaining()) throw;
            }
        }
        auto pinned = f;
        pinned.clauses.push_back({-decision});
        auto result = solve(pinned, next);
        pinned.clauses.back()[0] = decision;
        result += solve(pinned, next);
        return result;
    }
};
} // namespace shared

enum class GuardMode { unrestricted, overlapping, overlapping_with_diagrams };

struct GuardAttempt {
    std::optional<mpz_class> count;
    bool hit_limit = false;
};

// Only a work or state limit warrants a retry with diagram leaves.
// Unsupported inputs and allocation failures decline without retrying.
inline GuardAttempt count_shared(unsigned n, const circuit::Clauses &rows,
                                 circuit::Budget &budget, std::string &detail,
                                 GuardMode mode = GuardMode::unrestricted) {
    const bool diagram_leaves = mode == GuardMode::overlapping_with_diagrams;
    detail.clear();
    if (!circuit::within_limits(n, rows) || rows.size() > 250000) return {};
    try {
        budget.charge(n + rows.size());
        bool overlap = mode == GuardMode::unrestricted;
        std::vector<uint8_t> seen(overlap ? 0 : 2 * n + 1);
        for (const auto &row : rows) {
            budget.charge(row.size());
            for (int l : row)
                if (!l || l < -int(n) || l > int(n)) return {};
            if (!overlap && row.size() > shared::wide) {
                unsigned common = 0;
                for (int l : row) common += seen[int(n) + l];
                for (int l : row) seen[int(n) + l] = 1;
                overlap = common >= 2;
            }
        }
        if (!overlap) return {};
        shared::Counter counter(budget);
        if (diagram_leaves) counter.diagram.emplace(std::min(n, 1024u), budget);
        auto result = counter.solve({n, rows}, 0);
        detail = "shared guards=" + std::to_string(counter.guards) +
                 " nodes=" + std::to_string(counter.nodes) + " hits=" + std::to_string(counter.hits) +
                 " sparse=" + std::to_string(counter.sparse);
        if (diagram_leaves) detail += " diagrams=" + std::to_string(counter.contractions);
        return {std::move(result)};
    } catch (const shared::Limit &) {
        detail = "shared guard state limit";
    } catch (const circuit::OutOfBudget &) {
        detail = "shared guard work limit";
    } catch (const std::bad_alloc &) {
        detail = "out of memory";
        return {};
    }
    return {std::nullopt, true};
}
} // namespace GanakInt::control
