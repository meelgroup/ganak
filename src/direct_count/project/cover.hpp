// SPDX-License-Identifier: MIT
#pragma once

#include <bit>
#include "../circuit/binary_clauses.hpp"
#include "sat_limit.hpp"
#include "proof/witness_record.hpp"
#include <utility>
#include <set>
#include <random>

namespace GanakInt::project_cover {
using namespace circuit;

struct Decline {};
struct Row {
    int guard;
    Clause body;
};
using Branch = std::vector<Row>;
using Union = std::vector<Branch>;

// The gates that decode found, for --unicert: each output literal is the OR of its inputs. In `order`, a gate comes after
// the gates that its inputs are. `wanted[v]` says how the clauses use the gate of variable v: only to get an input from
// the output (true), or only to get the output from an input (false). `branch[v]` is the branch that the gate is part of,
// or -1 if it is above the branches.
struct Gates {
    std::vector<int> output;
    Clauses inputs;
    Clause order;
    std::vector<char> wanted;
    Clause branch;
};

// Decode an OR of CNFs. A signed OR tree, irrespective of fan-in, is
// certified by a reverse clause (¬output | inputs) and the corresponding
// binary implications. Only harmless unused primary inputs may remain.
inline Union decode(const Formula &f, const Projection &visible, Budget &b, Gates *gates = nullptr) {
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
    const Clause terms = flatten(root);
    for (int term : terms) {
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
    if (gates) {
        // The root is wanted true, so a gate is wanted the way its output is used
        gates->wanted.assign(f.n + 1, 0);
        std::vector<std::pair<int, bool>> stack;
        for (int l : root) stack.emplace_back(l, true);
        while (!stack.empty()) {
            auto [l, want] = stack.back();
            stack.pop_back();
            int v = var_of(l);
            if (!output[v]) continue;
            if (output[v] != l) want = !want;
            gates->wanted[v] = want;
            gates->order.push_back(v);
            for (int x : inputs[v]) stack.emplace_back(x, want);
        }
        std::reverse(gates->order.begin(), gates->order.end());
        gates->branch.assign(f.n + 1, -1);
        for (size_t k = 0; k < terms.size(); ++k) {
            Clause below{var_of(terms[k])};
            for (size_t i = 0; i < below.size(); ++i) {
                int v = below[i];
                if (!output[v]) continue;
                gates->branch[v] = int(k);
                for (int x : inputs[v]) below.push_back(var_of(x));
            }
        }
        gates->output = std::move(output);
        gates->inputs = std::move(inputs);
    }
    return result;
}

// --unicert: each witness as literals of the hidden variables that make all clauses true where its cube is, once the
// clauses that are blocked on a hidden variable are gone. A gate has the value that the cube and the witness give it; if
// they give none, or if it is part of another branch, the one that its remaining clauses allow whatever its inputs are. Nothing here is trusted: the
// certificate is checked again when it is written, and by its checker.
struct Found {
    unsigned branch;
    Clause cube;
    uint64_t pos;
};
inline void record_witnesses(const Formula &f, const Projection &visible, const Gates &gates,
                             const std::vector<Clause> &variables, const std::vector<Found> &found,
                             WitnessRecord &record) {
    record.clear();
    std::vector<signed char> known(f.n + 1), value(f.n + 1);
    std::vector<std::vector<signed char>> base(variables.size());
    std::vector<char> any(variables.size());
    auto evaluate = [&](const Found &w) {
        std::fill(known.begin(), known.end(), 0);
        for (int l : w.cube) known[var_of(l)] = l > 0 ? 1 : -1;
        const auto &vars = variables[w.branch];
        for (size_t i = 0; i < vars.size(); ++i) known[vars[i]] = (w.pos >> i) & 1 ? 1 : -1;
        value = known;
        for (int v : gates.order) {
            // A gate of another branch has the same value in all witnesses of this one
            int out = gates.branch[v] >= 0 && unsigned(gates.branch[v]) != w.branch ? 0 : -1;
            if (out) for (int l : gates.inputs[v]) {
                int x = l > 0 ? known[var_of(l)] : -known[var_of(l)];
                if (x > 0) { out = 1; break; }
                if (!x) out = 0;
            }
            int sign = gates.output[v] > 0 ? 1 : -1;
            known[v] = (signed char)(sign * out);
            value[v] = (signed char)(out ? sign * out : gates.wanted[v] ? -sign : sign);
        }
    };
    // What all witnesses of a branch share
    for (const auto &w : found) {
        evaluate(w);
        auto &common = base[w.branch];
        if (!any[w.branch]) {
            any[w.branch] = 1;
            common = value;
            for (unsigned v = 1; v <= f.n; ++v) if (visible[v]) common[v] = 0;
        } else
            for (unsigned v = 1; v <= f.n; ++v) if (common[v] != value[v]) common[v] = 0;
    }
    std::vector<int> family(variables.size(), -1);
    for (size_t k = 0; k < variables.size(); ++k) {
        if (!any[k]) continue;
        family[k] = int(record.bases.size());
        record.bases.emplace_back();
        for (unsigned v = 1; v <= f.n; ++v)
            if (base[k][v]) record.bases.back().push_back(base[k][v] > 0 ? int(v) : -int(v));
    }
    record.guarded.reserve(found.size());
    for (const auto &w : found) {
        evaluate(w);
        WitnessRecord::Guarded g{unsigned(family[w.branch]), w.cube, {}};
        const auto &common = base[w.branch];
        for (unsigned v = 1; v <= f.n; ++v)
            if (!visible[v] && value[v] && !common[v]) g.lits.push_back(value[v] > 0 ? int(v) : -int(v));
        record.guarded.push_back(std::move(g));
    }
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

    // WalkSAT over the hidden bodies. A cube consists of the guards of
    // ALL unsatisfied bodies, and is valid only if none is unguarded.
    // Missing a cube only affects search. The final master must prove
    // that no visible assignment escapes the emitted cubes.
    template<class Emit> void seed(std::mt19937_64 &rng, Emit &emit, uint64_t allowance) {
        const auto start = budget.used();
        const auto height = variables.size();
        // Keep the exhaustive seed pass where even a complete binary
        // tree fits. Allow for visiting and emitting at every node.
        const auto node_cost = 2 * (rows.size() + height) + 1;
        if (height < 63 && (Mask(2) << height) <= allowance / node_cost) {
            limit = 4;
            visit(0, 0, emit);
            return;
        }
        if (!height) return;
        std::vector<std::vector<unsigned>> uses(height);
        for (unsigned i = 0; i < rows.size(); ++i) {
            Mask bits = rows[i].pos | rows[i].neg;
            budget.charge(1 + std::popcount(bits));
            // Flattening gates can produce tautological bodies.
            if (rows[i].pos & rows[i].neg) continue;
            for (; bits; bits &= bits - 1) uses[std::countr_zero(bits)].push_back(i);
        }
        Mask pos = 0;
        auto satisfied = [&](unsigned i) {
            return (rows[i].pos & pos) | (rows[i].neg & ~pos);
        };
        std::vector<unsigned> broken, where(rows.size());
        auto add = [&](unsigned i) {
            where[i] = unsigned(broken.size());
            broken.push_back(i);
        };
        for (uint64_t t = 0; budget.used() - start < allowance; ++t) {
            // Restart after a linear walk (32 flips per hidden bit).
            if (!(t % (32 * height))) {
                budget.charge(rows.size());
                pos = rng();
                broken.clear();
                for (unsigned i = 0; i < rows.size(); ++i)
                    if (!satisfied(i)) add(i);
            }
            // Each consistent seed covers at least 1/64 of the space.
            if (broken.size() <= 6) {
                needed.clear();
                for (auto i : broken)
                    if (rows[i].guard) needed.push_back(rows[i].guard);
                if (needed.size() == broken.size()) emit(needed, variables, pos);
                if (broken.empty()) return;
            }
            // Repair one random violated body, minimizing the number of
            // newly broken bodies. Prefer a free repair unconditionally,
            // otherwise use a random flip half the time to escape minima.
            const auto &row = rows[broken[rng() % broken.size()]];
            Mask bits = row.pos | row.neg;
            if (!bits) return;
            unsigned best = ~0U, ties = 0, choice = 0;
            budget.charge(std::popcount(bits));
            for (Mask b = bits; b; b &= b - 1) {
                unsigned k = std::countr_zero(b), lost = 0;
                for (auto i : uses[k]) {
                    budget.charge();
                    lost += satisfied(i) == (Mask(1) << k);
                    if (lost > best) break;
                }
                if (lost > best) continue;
                if (lost < best) {
                    best = lost;
                    ties = 0;
                }
                if (!(rng() % ++ties)) choice = k;
            }
            if (best && rng() % 2) {
                auto k = rng() % std::popcount(bits);
                while (k--) bits &= bits - 1;
                choice = std::countr_zero(bits);
            }
            // Exactly the incident bodies with zero true literals or
            // only the flipped bit true change satisfaction.
            budget.charge(uses[choice].size());
            Mask bit = Mask(1) << choice;
            for (auto i : uses[choice]) {
                Mask old = satisfied(i);
                if (old == bit) add(i);
                else if (!old) {
                    unsigned j = broken.back();
                    where[j] = where[i];
                    broken[where[i]] = j;
                    broken.pop_back();
                }
            }
            pos ^= bit;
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
                       Stats &stats, Proof *proof = nullptr, WitnessRecord *record = nullptr) {
    Gates gates;
    auto branches = decode(f,visible,budget,record ? &gates : nullptr);
    std::vector<Found> found;
    unsigned current = 0;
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
        if (++stats.witnesses > project_sat::max_witnesses) throw Decline{};
        if (proof) proof->witness(cube,vars,pos);
        if (record) found.push_back({current,cube,pos});
        for (int l : cube) master.add(-l);
        master.add(0);
    };
    // Split a quarter of the attempt among the branches for seeds.
    // Most work remains available to refine uncovered points and prove
    // coverage. Every scan and SAT call still debits the same budget.
    std::mt19937_64 rng(0);
    uint64_t seed = std::min<uint64_t>(1U << 25, budget.remaining() / 4) / searches.size();
    for (Search &search : searches) {
        current = unsigned(&search - searches.data());
        search.seed(rng, emit, seed);
        stats.nodes += search.nodes;
    }
    // Add witnesses for uncovered points. A false result must never
    // follow from failing to find a witness. Only UNSAT of the blocking
    // clauses proves the union complete.
    Clause model(f.n+1);
    for (;;) {
        ++stats.queries;
        if (!project_sat::limits(master, budget, 2000000, 200000)) throw Decline{};
        auto before = master.get_statistic_value("ticks");
        int status = master.solve();
        auto ticks = master.get_statistic_value("ticks") - before;
        if (before<0 || ticks<0) throw Decline{};
        budget.charge(1+ticks+show.size());
        if (status==20) {
            if (record) {
                std::vector<Clause> variables;
                for (const Search &s : searches) variables.push_back(s.variables);
                record_witnesses(f,visible,gates,variables,found,*record);
            }
            return mpz_class(1) << show.size();
        }
        if (status!=10) throw Decline{};
        for (int v:show) model[v] = master.val(v);
        auto old = stats.witnesses;
        for (Search &s:searches) {
            current = unsigned(&s - searches.data());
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
                                     Stats &stats, Proof *proof = nullptr, WitnessRecord *record = nullptr) try {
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
    return solve(f, visible, b, stats, proof, record);
} catch (const Decline &) {
    return {};
} catch (const OutOfBudget &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}

} // namespace GanakInt::project_cover
