// SPDX-License-Identifier: MIT
#pragma once

#include <bit>
#include "../circuit/binary_clauses.hpp"
#include <cadical.hpp>
#include <utility>
#include <set>

namespace GanakInt::project_cover {
using namespace circuit;

struct Decline {};
struct Row {
    int guard;
    Clause body;
};
using Branch = std::vector<Row>;
using Union = std::vector<Branch>;

// Decode an OR of CNFs. A signed OR tree, irrespective of fan-in, is
// certified by a reverse clause (¬output | inputs) and the corresponding
// binary implications. Only harmless unused primary inputs may remain.
inline Union decode(const Formula &f, const Projection &visible, Budget &b) {
    BinaryClauses binary;
    std::vector<bool> used(f.clauses.size());
    std::vector<int> output(f.n + 1);
    Clauses inputs(f.n + 1);
    for (uint32_t i = 0; i < f.clauses.size(); ++i) {
        const auto &c = f.clauses[i];
        if (c.size() == 2) binary.emplace(pair_key(c[0], c[1]), i);
    }
    for (uint32_t i = 0; i < f.clauses.size(); ++i) {
        const auto &c = f.clauses[i];
        if (c.size() < 3) continue;
        for (int l : c) {
            int v = var_of(l);
            if (visible[v] || output[v]) continue;
            Clause terms;
            std::vector<uint32_t> proof;
            b.charge(c.size());
            if (!prove_and(binary, c, l, terms, proof)) continue;
            for (int &t : terms) t = -t;
            output[v] = -l;
            inputs[v] = std::move(terms);
            used[i] = true;
            for (auto k : proof) used[k] = true;
            break;
        }
    }
    Clause root;
    for (size_t i = 0; i < used.size(); ++i) {
        if (used[i]) continue;
        if (!root.empty() || f.clauses[i].empty()) throw Decline{};
        root = f.clauses[i];
    }
    // Require every definition to be reached exactly once. This rules
    // out cycles and bounds the size of the expansion by the source.
    std::vector<bool> seen(f.n + 1);
    auto flatten = [&](Clause queue) {
        Clause leaves;
        for (size_t i = 0; i < queue.size(); ++i) {
            int l = queue[i], v = var_of(l);
            if (output[v] != l) {
                leaves.push_back(l);
                continue;
            }
            if (seen[v]) throw Decline{};
            seen[v] = true;
            queue.insert(queue.end(), inputs[v].begin(), inputs[v].end());
        }
        b.charge(queue.size());
        return leaves;
    };
    Union result;
    for (int term : flatten(root)) {
        Branch branch;
        for (int neg : flatten({-term})) {
            Row row{0, {}};
            for (int l : flatten({-neg})) {
                if (output[var_of(l)]) throw Decline{};
                if (!visible[var_of(l)]) row.body.push_back(l);
                else if (row.guard) throw Decline{};
                else row.guard = l;
            }
            branch.push_back(std::move(row));
        }
        result.push_back(std::move(branch));
    }
    for (unsigned v = 1; v <= f.n; ++v)
        if (output[v] && !seen[v]) throw Decline{};
    if (result.empty()) throw Decline{};
    return result;
}

using Mask = uint64_t;
struct Packed {
    Mask pos = 0, neg = 0;
    int guard = 0;
};
struct Search {
    Budget &budget;
    std::vector<Packed> rows;
    Clause variables;
    Clause needed;
    const Clause *model = nullptr;
    int limit = 0;
    uint64_t nodes = 0, stop = UINT64_MAX;
    Search(unsigned n, const Branch &branch, Budget &b) : budget(b) {
        b.charge(n);
        Clause ids(n+1, -1);
        for (auto &row : branch) {
            Packed r{0,0,row.guard};
            for (int l : row.body) {
                int &i = ids[var_of(l)];
                if (i < 0) {
                    if (variables.size() == 64) throw Decline{};
                    i = int(variables.size());
                    variables.push_back(var_of(l));
                }
                (l > 0 ? r.pos : r.neg) |= Mask(1) << i;
            }
            rows.push_back(r);
        }
    }

    // A violated clause body requires its visible guard. In the seed
    // search prune by a lower bound from disjoint pairs of conflicting
    // unit bodies. During refinement a false guard makes its body hard.
    // These are search heuristics. The only witnesses emitted below
    // have every body either satisfied or guarded by a recorded literal.
    template<class Emit> void visit(Mask pos, Mask neg, Emit &emit) {
        if (nodes >= stop || limit < 0) return;
        ++nodes;
        budget.charge(rows.size() + 2 * variables.size());
        uint64_t score[2][64]{};
        Mask force[2]{}, units[2]{};
        int pairs = 0;
        needed.clear();
        for (auto [p,n,g] : rows) {
            if ((p & pos) || (n & neg)) continue;
            bool hard = !g || (model && (*model)[var_of(g)] != g);
            p &= ~neg;
            n &= ~pos;
            int k = std::popcount(p | n);
            if (!k) {
                if (hard) return;
                needed.push_back(g);
                if (int(needed.size()) + pairs > limit) return;
                continue;
            }
            if (k == 1) {
                int i = n != 0;
                if (hard) {
                    if (force[!i] & (p|n)) return;
                    force[i] |= p|n;
                }
                if (units[!i] & (p|n)) {
                    units[!i] &= ~(p|n);
                    if (++pairs + int(needed.size()) > limit) return;
                } else units[i] |= p|n;
            }
            unsigned w = (k == 1 ? 64 : k == 2 ? 8 : 1) * (hard ? 4 : 1);
            for (; p; p &= p-1) score[0][std::countr_zero(p)] += w;
            for (; n; n &= n-1) score[1][std::countr_zero(n)] += w;
        }
        if (force[0] || force[1]) {
            visit(pos|force[0],neg|force[1],emit);
            return;
        }
        unsigned ix=0;
        uint64_t best = 0;
        for (unsigned i=0; i<variables.size(); ++i) {
            auto a=score[0][i], b=score[1][i], s=a*b+a+b;
            if (s > best) { best=s; ix=i; }
        }
        if (!best) {
            emit(needed,variables,pos);
            if (model) {
                limit = int(needed.size())-1;
                // Spend up to two more full mask depths improving the witness.
                stop = std::min(stop, nodes + 128);
            }
            return;
        }
        Mask bit = Mask(1) << ix;
        bool first = score[0][ix] > score[1][ix];
        if (first) visit(pos|bit,neg,emit);
        visit(pos,neg|bit,emit);
        if (!first) visit(pos|bit,neg,emit);
    }
};
struct Proof {
    virtual ~Proof() = default;
    virtual void witness(const Clause &, const Clause &, Mask) = 0;
};
struct Stats {
    uint64_t nodes=0, witnesses=0, queries=0;
};

inline mpz_class solve(const Formula &f, const Projection &visible, Budget &budget,
                       Stats &stats, Proof *proof = nullptr) {
    auto branches = decode(f,visible,budget);
    CaDiCaL::Solver master;
    master.set("quiet",1);
    Clause show;
    for (unsigned i=1;i<=f.n;++i)
        if (visible[i]) {
            master.freeze(i);
            show.push_back(i);
        }
    std::vector<Search> searches;
    for (const auto &branch : branches)
        searches.emplace_back(f.n,branch,budget);
    std::set<Clause> seen;
    uint64_t lits = 0;
    auto emit = [&](Clause cube, const Clause &vars, Mask pos) {
        budget.charge(1+cube.size());
        std::sort(cube.begin(),cube.end());
        cube.erase(std::unique(cube.begin(),cube.end()),cube.end());
        for (int l : cube)
            if (l > 0 && std::binary_search(cube.begin(), cube.end(), -l)) return;
        if (!seen.insert(cube).second) return;
        if ((lits += cube.size()) > (1U << 22)) throw Decline{};
        if (++stats.witnesses > (1U<<18)) throw Decline{};
        if (proof) proof->witness(cube,vars,pos);
        for (int l : cube) master.add(-l);
        master.add(0);
    };
    // Seed with large cubes. Four failed bodies still give at least
    // 1/16 of the projection space when the requirements are consistent.
    for (Search &search : searches) {
        search.limit = 4;
        search.visit(0,0,emit);
        stats.nodes += search.nodes;
    }
    // Add witnesses for uncovered points. A false result must never
    // follow from failing to find a witness. Only UNSAT of the blocking
    // clauses proves the union complete.
    Clause model(f.n+1);
    for (;;) {
        ++stats.queries;
        if (!master.limit("decisions",2000000) || !master.limit("conflicts",200000)) throw Decline{};
        auto before = master.get_statistic_value("ticks");
        int status = master.solve();
        auto ticks = master.get_statistic_value("ticks") - before;
        if (before<0 || ticks<0) throw Decline{};
        budget.charge(1+ticks+show.size());
        if (status==20) return mpz_class(1) << show.size();
        if (status!=10) throw Decline{};
        for (int v:show) model[v] = master.val(v);
        auto old = stats.witnesses;
        for (Search &s:searches) {
            s.model=&model;
            s.limit=int(s.rows.size());
            s.stop=UINT64_MAX;
            s.nodes=0;
            s.visit(0,0,emit);
            stats.nodes+=s.nodes;
        }
        if (stats.witnesses==old) throw Decline{};
    }
}

inline std::optional<mpz_class> count(unsigned n, const Clauses &rows,
                                     const Projection &visible, Budget &b,
                                     Stats &stats, Proof *proof = nullptr) try {
    // Look for a single asserted root and one binary implication
    // per input of each definition, before making a copy.
    if (!within_limits(n, rows) || visible.size() != n + 1) return {};
    size_t units = 0, binaries = 0, inputs = 0;
    for (const auto &row : rows) {
        b.charge();
        if (row.empty()) return {};
        if (row.size() == 1) {
            if (++units > 1) return {};
        } else if (row.size() == 2) ++binaries;
        else inputs += row.size() - 1;
    }
    if (units != 1 || !inputs || binaries != inputs) return {};
    b.charge(n + rows.size() + 4 * binaries);
    Formula f{n, rows};
    Clause marks(n + 1);
    for (auto &row : f.clauses) {
        auto size = row.size();
        if (!normalize_clause(row, marks, false) || row.size() != size) return {};
    }
    return solve(f, visible, b, stats, proof);
} catch (const Decline &) {
    return {};
} catch (const OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}

} // namespace GanakInt::project_cover
