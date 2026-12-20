// SPDX-License-Identifier: MIT
#include "count.hpp"

#include "../circuit/disjoint_sets.hpp"
#include "../circuit/inline.hpp"
#include "../coverage/count.hpp"
#include "../finite_domain/count.hpp"
#include "../relations/count.hpp"

#include <algorithm>
#include <limits>

namespace GanakInt::composition {
namespace {
using namespace circuit;
using Result = std::optional<mpz_class>;
constexpr unsigned none = std::numeric_limits<unsigned>::max();

struct Block : Formula {
    Clause pins;
};

// Rebuild and certify the partition independently of the cut heuristic.
// A variable used only by the removed clause is its own (free) factor.
std::vector<Block> partition(unsigned n, const Clauses &rows, unsigned skip,
                             unsigned &free, Budget &budget) {
    budget.charge(4ULL * n + rows.size());
    DisjointSets sets(n + 1);
    std::vector<unsigned> owner(n + 1, none), index(n + 1);
    for (unsigned i = 0; i < rows.size(); ++i) {
        const auto &row = rows[i];
        budget.charge(3 * row.size());
        for (int l : row) {
            unsigned v = var_of(l);
            index[v] = 1;
            if (i != skip) sets.join(v, var_of(row.front()));
        }
    }
    std::vector<Block> blocks;
    for (unsigned v = 1; v <= n; ++v) {
        if (!index[v]) {
            ++free;
            continue;
        }
        unsigned &id = owner[sets.find(v)];
        if (id == none) {
            id = blocks.size();
            blocks.emplace_back();
        }
        owner[v] = id;
        index[v] = ++blocks[id].n;
    }
    auto local = [&](int lit) {
        int x = index[var_of(lit)];
        return lit < 0 ? -x : x;
    };
    for (unsigned i = 0; i < rows.size(); ++i) {
        const auto &row = rows[i];
        if (i == skip) {
            for (int l : row) blocks[owner[var_of(l)]].pins.push_back(-local(l));
            continue;
        }
        auto &out = blocks[owner[var_of(row.front())]].clauses.emplace_back();
        out.reserve(row.size());
        for (int l : row) out.push_back(local(l));
    }
    return blocks;
}

// Iterative low-link search on the bipartite incidence graph of a
// connected block. Rank by size of largest remaining variable component.
// Use clause indices only for ties. Never recurse on the input depth.
std::vector<unsigned> cuts(const Formula &f, Budget &budget) {
    const unsigned n = f.n, total = n + f.clauses.size();
    budget.charge(10ULL * total);
    std::vector<std::vector<unsigned>> graph(total);
    for (unsigned i = 0; i < f.clauses.size(); ++i) {
        budget.charge(5 * f.clauses[i].size());
        for (int lit : f.clauses[i]) {
            const unsigned v = var_of(lit) - 1;
            graph[v].push_back(n + i);
            graph[n + i].push_back(v);
        }
    }
    struct Node {
        unsigned enter = 0, low = 0, next = 0, size = 0, removed = 0, largest = 0;
    };
    std::vector<Node> data(total);
    std::vector<unsigned> stack{0};
    unsigned order = 0;
    std::vector<std::pair<unsigned, unsigned>> best;
    while (!stack.empty()) {
        const unsigned v = stack.back();
        auto &a = data[v];
        if (!a.enter) {
            a.enter = a.low = ++order;
            a.size = v < n;
        }
        if (a.next < graph[v].size()) {
            unsigned u = graph[v][a.next++];
            if (!data[u].enter) stack.push_back(u);
            else a.low = std::min(a.low, data[u].enter);
            continue;
        }
        if (v >= n && a.removed) {
            const unsigned largest = std::max(a.largest, n - a.removed);
            if (n - largest >= 2) {
                best.emplace_back(largest, v - n);
                std::sort(best.begin(), best.end());
                if (best.size() > 4) best.pop_back();
            }
        }
        stack.pop_back();
        if (stack.empty()) break;
        auto &parent = data[stack.back()];
        parent.size += a.size;
        parent.low = std::min(parent.low, a.low);
        if (a.low >= parent.enter) {
            parent.removed += a.size;
            parent.largest = std::max(parent.largest, a.size);
        }
    }
    std::vector<unsigned> result;
    for (const auto &candidate : best) result.push_back(candidate.second);
    return result;
}

class Dispatch {
    Limits left;
    Budget &budget;

    Result local(const Formula &f) {
        if (f.clauses.empty()) return mpz_class(1) << f.n;
        std::string why;
        auto call = [&](uint64_t &allowance, auto method) -> Result {
            // Reserve room for other methods and other blocks on a poor fit.
            uint64_t limit = std::min({allowance, budget.remaining(), uint64_t(25'000'000)});
            if (!limit) return {};
            uint64_t used = 0;
            auto result = method(limit, used);
            budget.charge(used);
            allowance -= used;
            return result;
        };
        if (left.finite && finite_domain::within_limits(f.n, f.clauses))
            if (auto z = call(left.finite, [&](uint64_t w, uint64_t &used) {
                    return finite_domain::count_cnf(f.n, f.clauses, w, why, &used);
                })) return z;
        if (auto z = call(left.circuit, [&](uint64_t w, uint64_t &used) {
                return circuit::count_cnf(f.n, f.clauses, w, why, nullptr, &used);
            })) return z;
        if (auto z = call(left.relations, [&](uint64_t w, uint64_t &used) -> Result {
                Budget child(w);
                Result result;
                try { result = relations::count(f.n, f.clauses, child, why); }
                catch (const OutOfBudget &) {}
                used = child.used();
                return result;
            })) return z;
        if (f.n <= coverage::max_variables && f.clauses.size() <= coverage::max_clauses)
            return call(left.coverage, [&](uint64_t w, uint64_t &used) {
                return coverage::count(f.n, f.clauses, w, why, &used);
            });
        return {};
    }

    Result bridge(const Formula &f, unsigned cut) {
        unsigned free = 0;
        auto parts = partition(f.n, f.clauses, cut, free, budget);
        if (parts.size() < 2 || free) return {};
        mpz_class all = 1, falsified = 1;
        for (auto &part : parts) {
            budget.charge(part.n + 1);
            auto count = local(part);
            if (!count) return {};
            if (*count == 0) return mpz_class(0);
            all *= *count;
            if (falsified == 0) continue;
            for (int pin : part.pins) part.clauses.push_back({pin});
            auto bad = local(part);
            if (!bad) return {};
            falsified *= *bad;
        }
        return all - falsified;
    }

    Result at_cut(const Formula &f) {
        if (f.n < 4) return {};
        for (auto cut : cuts(f, budget))
            if (auto z = bridge(f, cut)) return z;
        return {};
    }

public:
    Dispatch(Limits l, Budget &b) : left(l), budget(b) {}

    Result run(unsigned n, const Clauses &rows, Remainder *partial, std::string &detail) {
        unsigned free = 0;
        auto blocks = partition(n, rows, none, free, budget);
        Remainder rest;
        rest.multiplier <<= free;
        unsigned bridges = 0;
        for (auto &block : blocks) {
            Result answer;
            if (budget.remaining()) {
                try {
                    budget.charge(1 + block.n);
                    // The caller already tried the unchanged whole CNF.
                    if (blocks.size() > 1 || free) answer = local(block);
                    if (!answer && block.n >= 4) {
                        answer = at_cut(block);
                        if (!answer && budget.remaining()) {
                            // A split bridge may appear to connect more
                            // components than the underlying constraint.
                            if (auto view = inline_disjunction_tree(block.n, block.clauses, budget))
                                answer = at_cut(*view);
                        }
                        if (answer) ++bridges;
                    }
                } catch (const OutOfBudget &) {
                    // A proof for another, disconnected block remains valid.
                }
            }
            if (!budget.remaining() && !rest.completed && !answer) return {};
            if (answer) {
                if (*answer == 0) return mpz_class(0);
                ++rest.completed;
                rest.multiplier *= *answer;
            } else {
                if (!partial) return {};
                // Only copy entire uncounted blocks. The original signed
                // clause that was cut on a failed attempt is still present.
                for (auto &row : block.clauses) {
                    for (int &l : row) l += l < 0 ? -int(rest.formula.n) : int(rest.formula.n);
                    rest.formula.clauses.push_back(std::move(row));
                }
                rest.formula.n += block.n;
            }
        }
        detail = "components=" + std::to_string(blocks.size()) + " counted=" +
                 std::to_string(rest.completed) + " bridges=" + std::to_string(bridges) +
                 " free=" + std::to_string(free);
        if (rest.completed == blocks.size()) return rest.multiplier;
        if (partial && rest.completed) *partial = std::move(rest);
        return {};
    }
};
} // namespace

Result count(unsigned n, const Clauses &rows, Limits limits, Budget &budget,
             std::string &detail, Remainder *partial) {
    detail.clear();
    if (partial) *partial = {};
    if (!circuit::within_limits(n, rows) || !(limits.finite || limits.circuit ||
                                             limits.coverage || limits.relations)) return {};
    try {
        bool empty = false;
        for (const auto &row : rows) {
            budget.charge(1 + row.size());
            empty |= row.empty();
            for (int l : row)
                if (!l || l < -int(n) || l > int(n)) return {};
        }
        if (empty) return mpz_class(0);
        return Dispatch(limits, budget).run(n, rows, partial, detail);
    } catch (const circuit::OutOfBudget &) {
        detail = "work limit";
    } catch (const std::bad_alloc &) {
        detail = "out of memory";
    }
    return {};
}
} // namespace GanakInt::composition
