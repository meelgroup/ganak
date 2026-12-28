// SPDX-License-Identifier: MIT
#include "../elimination/count.hpp"
#include "../elimination/dense.hpp"
#include "../circuit/simplify.hpp"
#include "priority.hpp"
#include "fold.hpp"
#include "shared_guard.hpp"
#include "word_order.hpp"
#include "count.hpp"
#include "../circuit/affine_basis.hpp"
#include "../circuit/affine_recovery.hpp"
#include "../circuit/binary_clauses.hpp"
#include "../circuit/disjoint_sets.hpp"

#include <bit>
#include <map>
#include <numeric>

namespace GanakInt::control {
namespace {
using namespace circuit;
using affine::Inconsistent;
using affine::Limit;
using Rows = std::vector<Disjunction>;

struct IncompleteEnumeration {};

constexpr size_t max_terms = 2'000'000;
constexpr size_t max_rows = 250'000;

struct Gate {
    int output = 0;
    Clause inputs;
};

// Substitute a layer of wide AND definitions, including both polarities
// of their uses. Each output has exactly one extension. No selected
// output may occur in another selected definition, including a proof row.
struct Compiler {
    Budget &budget;
    unsigned gates = 0;
    std::map<Clause, int> triggers;
    std::vector<unsigned> priority;

    Compiler(unsigned n, Budget &b) : budget(b), priority(n + 1) {}

    Formula expand(unsigned n, const Clauses &input, bool indicators) {
        Formula f{n, {}};
        BinaryClauses binary;
        for (unsigned i = 0; i < input.size(); ++i)
            if (input[i].size() == 2) binary.emplace(pair_key(input[i][0], input[i][1]), i);
        // Preserve the smaller logic feeding a bank of large switches.
        size_t minimum = 4;
        for (const auto &row : input)
            if (row.size() <= 257) minimum = std::max(minimum, std::min<size_t>(9, row.size() / 3));
        std::vector<Gate> gate(n + 1);
        std::vector<bool> used(n + 1), proof(input.size());
        for (unsigned i = 0; i < input.size(); ++i) {
            const auto &row = input[i];
            if (row.size() < minimum || row.size() > 257) continue;
            if (std::any_of(row.begin(), row.end(), [&](int l) { return gate[var_of(l)].output; })) continue;
            for (int out : row) {
                if (used[var_of(out)]) continue;
                Clause inputs;
                std::vector<uint32_t> ids;
                budget.charge(row.size());
                if (!prove_and(binary, row, out, inputs, ids)) continue;
                gate[var_of(out)] = {out, std::move(inputs)};
                for (int l : row) used[var_of(l)] = true;
                for (unsigned id : ids) proof[id] = true;
                proof[i] = true;
                ++gates;
                break;
            }
        }

        // Replacing a positive use distributes over the inputs. Bound
        // intermediate products even if normalization later discards them.
        size_t volume = 0;
        Clause marks(n + 1);
        for (unsigned i = 0; i < input.size(); ++i) {
            if (proof[i]) continue;
            Clause base, negative;
            std::vector<const Clause *> choices;
            bool guarded = false;
            for (int l : input[i]) {
                const auto &g = gate[var_of(l)];
                if (!g.output)
                    base.push_back(l);
                else {
                    guarded = true;
                    if (g.output == l)
                        choices.push_back(&g.inputs);
                    else {
                        if (negative.size() + g.inputs.size() > max_terms) throw Limit{};
                        for (int x : g.inputs) negative.push_back(-x);
                    }
                }
            }
            if (guarded && indicators && !base.empty()) {
                // In pattern mode share one fresh OR over the control
                // literals of every use with the same signed condition.
                // Both directions are required for unique extension.
                auto [it, fresh] = triggers.emplace(base, int(f.n + 1));
                const int t = it->second;
                if (fresh) {
                    if (triggers.size() > 1024 || f.n == 200000) throw Limit{};
                    ++f.n;
                    priority.push_back(1);
                    marks.push_back(0);
                    volume += 4 * base.size() + 2;
                    budget.charge(4 * base.size() + 2);
                    if (volume > max_terms || f.clauses.size() + base.size() + 1 > max_rows) throw Limit{};
                    for (int x : base) f.clauses.push_back({-x, t});
                    base.push_back(-t);
                    f.clauses.push_back(std::move(base));
                }
                base = {t};
            } else if (guarded) {
                for (int l : base) ++priority[var_of(l)];
            }
            base.insert(base.end(), negative.begin(), negative.end());
            size_t copies = 1;
            for (const auto *c : choices) {
                copies *= c->size();
                if (copies > max_rows) throw Limit{};
            }
            volume += copies * (1 + base.size() + choices.size());
            if (volume > max_terms || f.clauses.size() + copies > max_rows) throw Limit{};
            budget.charge(copies * (1 + base.size() + choices.size()));
            for (size_t j = 0; j < copies; ++j) {
                Clause c = base;
                size_t index = j;
                for (const auto *options : choices) {
                    c.push_back((*options)[index % options->size()]);
                    index /= options->size();
                }
                if (normalize_clause(c, marks)) f.clauses.push_back(std::move(c));
            }
        }
        return f;
    }
};

struct Counter {
    Budget &budget;
    affine::Basis basis;
    std::vector<unsigned> guards, activity;
    size_t live_bytes = 0, cache_bytes = 0;
    unsigned pattern_count = 0, table_count = 0, nodes = 0, hits = 0, conflicts = 0;
    std::map<Clause, mpz_class> cache;

    Counter(unsigned n, Budget &b) : budget(b), basis(n, b), guards(n + 1), activity(n + 1) {}

    // Dimensions excludes substituted outputs and already installed pivots.
    // Keep guard coordinates and frequent comparison results free when
    // possible. This can separate entire word lanes on an acyclic network.
    mpz_class run(const Formula &f, const Compiler &compiler, Enumerator enumerate) {
        auto system = affine_recovery::recover(f, budget);
        if (system.inconsistent) return 0;
        std::vector<unsigned> order(f.n), frequency(f.n + 1);
        std::iota(order.begin(), order.end(), 1);
        for (const auto &row : system.residual)
            for (int l : row) ++frequency[var_of(l)];
        std::stable_sort(order.begin(), order.end(), [&](unsigned a, unsigned b) {
            if (compiler.priority[a] != compiler.priority[b])
                return compiler.priority[a] > compiler.priority[b];
            return frequency[a] > frequency[b];
        });
        Clause id(f.n + 1);
        for (unsigned i = 0; i < f.n; ++i) {
            id[order[i]] = i + 1;
            guards[i + 1] = compiler.priority[order[i]];
        }
        for (auto &eq : system.equations) {
            for (auto &v : eq.vars) v = id[v];
            std::sort(eq.vars.begin(), eq.vars.end());
            basis.add(std::move(eq));
        }
        Rows rows;
        for (const auto &c : system.residual) {
            auto &r = rows.emplace_back();
            for (int l : c) r.push_back({{id[var_of(l)]}, l < 0});
        }
        unsigned dim = f.n - compiler.gates - basis.rank();
        if (!enumerate) return solve(rows, dim, 0);

        Clause indicators;
        for (const auto &entry : compiler.triggers) indicators.push_back(entry.second);
        auto patterns = budget.limited(120'000'000, [&](Budget &b) { return enumerate(f, indicators, b); });
        if (!patterns) throw IncompleteEnumeration{};
        pattern_count = patterns->size();
        mpz_class answer = 0;
        for (const auto &pattern : *patterns) {
            Disjunction assignment;
            if (pattern.size() != indicators.size()) throw IncompleteEnumeration{};
            for (size_t j = 0; j < pattern.size(); ++j) {
                int v = indicators[j];
                if (pattern[j] != v && pattern[j] != -v) throw IncompleteEnumeration{};
                assignment.push_back({{id[v]}, pattern[j] > 0});
            }
            // A single hard cofactor can exhaust the entire pattern budget.
            // Retry it on the expanded CNF before continuing with that
            // representation. An interrupted basis is never reused.
            mpz_class term;
            bool retry = table_count != 0;
            if (!retry) {
                try {
                    term = budget.limited(128'000'000, [&](Budget &) {
                        return solve(rows, dim, 0, assignment);
                    });
                } catch (const OutOfBudget &) {
                    if (!budget.remaining()) throw;
                    retry = true;
                }
            }
            if (retry) {
                term = conditioned(f, pattern, compiler.gates);
                ++table_count;
            }
            // Every supplied projection must have an extension.
            if (term <= 0) throw Limit{};
            answer += term;
        }
        return answer;
    }

    // Pin exactly the certified projection, including its negative bits.
    // Expansion removed the gate outputs but kept their variable numbers.
    // Simplification reports these holes as free, although each original
    // output has exactly one value. Preserve every other unused variable.
    mpz_class conditioned(const Formula &f, const Clause &pattern, unsigned gates) {
        budget.charge(f.clauses.size() + pattern.size());
        auto pinned = f;
        for (int l : pattern) pinned.clauses.push_back({l});
        auto u = simplify(pinned, budget);
        if (u.unsatisfiable || u.free < gates) throw Limit{};
        auto count = elimination::count_dense(u.formula, budget);
        if (!count) {
            std::string info;
            count = elimination::count(u.formula.n, u.formula.clauses, budget, info);
            if (!count) throw Limit{};
        }
        return *count << (u.free - gates);
    }

    // The only learned information is branch priority. No failure is
    // inferred from a score. A conflict requires an empty clause or an
    // inconsistent linear system under this branch's assumptions.
    mpz_class solve(const Rows &rows, unsigned dim, unsigned depth, const Disjunction &zero = {},
                    int decision = 0) {
        if (depth > 512 || ++nodes > 1'000'000) throw Limit{};
        size_t saved = live_bytes, rank = basis.rank();
        mpz_class answer;
        try {
            for (const auto &f : zero) basis.add(f);
            answer = visit(rows, dim - (basis.rank() - rank), depth);
        } catch (const Inconsistent &) {
            ++conflicts;
            if (decision) ++activity[decision];
            answer = 0;
        }
        basis.undo(rank);
        live_bytes = saved;
        return answer;
    }

    Rows propagate(const Rows &input, unsigned &dim) {
        const size_t initial = live_bytes;
        Rows previous;
        for (const Rows *in = &input;; in = &previous) {
            Rows result;
            bool again = false;
            live_bytes = initial;
            for (const auto &row : *in) {
                budget.charge(1 + row.size());
                Disjunction reduced;
                bool satisfied = false;
                for (const auto &lit : row) {
                    budget.charge(lit.vars.size());
                    Form f = basis.reduce(lit);
                    if (f.vars.empty()) {
                        if (f.constant) {
                            satisfied = true;
                            break;
                        }
                    } else {
                        live_bytes += 128 + 16 * f.vars.size();
                        if (live_bytes > (192u << 20)) throw Limit{};
                        reduced.push_back(std::move(f));
                    }
                }
                if (satisfied) continue;
                std::sort(reduced.begin(), reduced.end());
                reduced.erase(std::unique(reduced.begin(), reduced.end()), reduced.end());
                for (size_t j = 1; j < reduced.size(); ++j)
                    if (reduced[j - 1].vars == reduced[j].vars) satisfied = true;
                if (satisfied) continue;
                if (reduced.empty()) throw Inconsistent{};
                if (reduced.size() == 1) {
                    reduced[0].constant ^= true;
                    basis.add(std::move(reduced[0]));
                    --dim;
                    again = true;
                } else
                    result.push_back(std::move(reduced));
            }
            if (!again) return result;
            previous.swap(result);
        }
    }

    mpz_class visit(const Rows &input, unsigned dim, unsigned depth) {
        auto rows = propagate(input, dim);
        if (rows.empty()) return mpz_class(1) << dim;
        std::sort(rows.begin(), rows.end());
        rows.erase(std::unique(rows.begin(), rows.end()), rows.end());

        // Compress exactly the free coordinates used by this residual.
        // An identical key is an explicit order-preserving isomorphism.
        std::map<int, unsigned> local;
        for (const auto &row : rows)
            for (const auto &f : row)
                for (int v : f.vars) local.emplace(v, 0);
        unsigned size = 0;
        for (auto &[v, i] : local) i = ++size;
        DisjointSets parts(size + 1);
        Clause key;
        for (const auto &row : rows) {
            unsigned root = local.at(row[0].vars[0]);
            for (const auto &f : row) {
                key.push_back(f.constant ? -int(f.vars.size()) : int(f.vars.size()));
                for (int v : f.vars) {
                    unsigned i = local.at(v);
                    parts.join(root, i);
                    key.push_back(i);
                }
            }
            key.push_back(0);
        }
        budget.charge(key.size() * (1 + std::bit_width(cache.size())));
        const auto free = dim - size;
        if (auto it = cache.find(key); it != cache.end()) {
            ++hits;
            return it->second << free;
        }
        std::map<unsigned, Rows> groups;
        for (auto &row : rows) {
            unsigned root = parts.find(local.at(row[0].vars[0]));
            groups[root].push_back(std::move(row));
        }
        mpz_class result = 1;
        if (groups.size() > 1) {
            std::vector<unsigned> sizes(size + 1);
            for (unsigned i = 1; i <= size; ++i) ++sizes[parts.find(i)];
            for (const auto &[root, group] : groups) {
                result *= solve(group, sizes[root], depth + 1);
                if (!result) break;
            }
        } else
            result = split(groups.begin()->second, size, depth);

        size_t bytes = 160 + 8ULL * key.size() + (size + 8) / 8;
        if (cache.size() < 200'000 && cache_bytes + bytes <= (96u << 20)) {
            cache_bytes += bytes;
            cache.emplace(std::move(key), result);
        }
        return result << free;
    }

    mpz_class split(Rows &rows, unsigned dim, unsigned depth) {
        std::map<int, uint64_t> scores;
        for (const auto &row : rows)
            for (const auto &lit : row)
                if (lit.vars.size() == 1 && guards[lit.vars[0]]) scores[lit.vars[0]] += 1 + 256 / row.size();
        uint64_t best = 0;
        int guard = 0;
        for (auto [v, score] : scores) {
            score += guards[v];
            score += 1000ULL * activity[v];
            if (score > best) {
                best = score;
                guard = v;
            }
        }
        if (guard) {
            mpz_class a = solve(rows, dim, depth + 1, {{{guard}, false}}, guard);
            a += solve(rows, dim, depth + 1, {{{guard}, true}}, guard);
            return a;
        }

        if (rows.size() <= 8) return exclude(rows, rows.size() - 1, dim, depth);
        auto wide = solve_data(rows, dim);
        if (wide.first) return *wide.first;
        return exclude(rows, wide.second, dim, depth);
    }

    // Count the other clauses, then subtract their intersection with
    // !D. Falsifying D adds a conjunction of linear equations.
    mpz_class exclude(Rows &rows, size_t index, unsigned dim, unsigned depth) {
        auto last = std::move(rows[index]);
        rows.erase(rows.begin() + index);
        mpz_class all = solve(rows, dim, depth + 1);
        if (all != 0) all -= solve(rows, dim, depth + 1, last);
        return all;
    }

    // Each small disjunction forbids a set of points. Send one clause
    // for each such point to exact elimination. An oversized scope is
    // returned by index so the caller can exclude it symbolically.
    std::pair<std::optional<mpz_class>, size_t> solve_data(const Rows &rows, unsigned dim) {
        Clauses cnf;
        std::map<int, int> ids;
        for (size_t r = 0; r < rows.size(); ++r) {
            Clause vars;
            for (const auto &f : rows[r])
                for (int v : f.vars) {
                    ids.emplace(v, ids.size() + 1);
                    if (std::find(vars.begin(), vars.end(), v) == vars.end()) vars.push_back(v);
                    if (vars.size() > 8) return {std::nullopt, r};
                }
            const unsigned size = 1u << vars.size();
            std::vector<bool> sat(size);
            for (const auto &f : rows[r]) {
                unsigned mask = 0;
                for (int v : f.vars) mask |= 1u << (std::find(vars.begin(), vars.end(), v) - vars.begin());
                budget.charge(size);
                for (unsigned j = 0; j < size; ++j)
                    if ((std::popcount(j & mask) & 1) != f.constant) sat[j] = true;
            }
            for (unsigned j = 0; j < size; ++j) {
                if (sat[j]) continue;
                if (cnf.size() >= 100000) throw Limit{};
                auto &c = cnf.emplace_back();
                for (unsigned i = 0; i < vars.size(); ++i)
                    c.push_back((j >> i & 1) ? -ids.at(vars[i]) : ids.at(vars[i]));
            }
        }
        std::string info;
        auto answer = elimination::count(dim, cnf, budget, info);
        if (!answer) {
            if (!budget.remaining()) throw OutOfBudget{};
            throw Limit{};
        }
        return {answer, 0};
    }
};

std::optional<mpz_class> compile(unsigned n, const Clauses &clauses, Budget &budget, std::string &detail,
                                 Enumerator enumerate, PrefixCounter prefix) {
    detail.clear();
    try {
        if (!circuit::within_limits(n, clauses) || clauses.size() > max_rows) {
            detail = "control input limit";
            return {};
        }
        budget.charge(n + clauses.size());
        Clause marks(n + 1);
        Clauses input;
        for (auto row : clauses) {
            budget.charge(row.size() + 1);
            for (int l : row)
                if (!l || l < -int(n) || l > int(n)) {
                    detail = "invalid literal";
                    return {};
                }
            if (normalize_clause(row, marks)) input.push_back(std::move(row));
        }
        if (enumerate || prefix) n = Comparisons(n, budget).run(input);
        Compiler compiler(n, budget);
        auto f = compiler.expand(n, input, enumerate || prefix);
        if (!compiler.gates) {
            detail = "no wide definitions";
            return {};
        }
        if (prefix) {
            Clause indicators;
            for (const auto &entry : compiler.triggers) indicators.push_back(entry.second);
            try {
                auto order = budget.limited(96'000'000'000, [&](Budget &b) {
                    return word_order::count(f, indicators, compiler.gates, b, detail);
                });
                if (order) return order;
            } catch (const OutOfBudget &) {
                if (!budget.remaining()) throw;
            }
            return prefix(f, indicators, compiler.gates, budget, detail);
        }
        Counter solver(f.n, budget);
        auto prior = enumerate
                         ? Result{}
                         : priorities(n, n + 1, input, std::min<uint64_t>(budget.remaining() / 8, 32000000));
        budget.charge(prior.work);
        if (!prior.score.empty()) {
            for (unsigned i = 1; i <= n; ++i)
                if (compiler.priority[i]) compiler.priority[i] += unsigned(50000 * prior.score[i]);
        }
        auto answer = solver.run(f, compiler, enumerate);
        detail = "control gates=" + std::to_string(compiler.gates) +
                 " nodes=" + std::to_string(solver.nodes) + " hits=" + std::to_string(solver.hits) +
                 " conflicts=" + std::to_string(solver.conflicts);
        if (enumerate) detail += " patterns=" + std::to_string(solver.pattern_count);
        if (solver.table_count) detail += " conditioned=" + std::to_string(solver.table_count);
        return answer;
    } catch (const Inconsistent &) {
        detail = "control contradiction";
        return mpz_class(0);
    } catch (const IncompleteEnumeration &) {
        detail = "control incomplete pattern enumeration";
    } catch (const Limit &) {
        detail = "control state limit";
    } catch (const circuit::OutOfBudget &) {
        detail = "control work limit";
    } catch (const std::bad_alloc &) {
        detail = "out of memory";
    }
    return {};
}
} // namespace

std::optional<mpz_class> count(unsigned n, const circuit::Clauses &clauses, circuit::Budget &budget,
                               std::string &detail) {
    return compile(n, clauses, budget, detail, nullptr, nullptr);
}

std::vector<unsigned> guards(unsigned n, const Clauses &clauses, Budget &budget) {
    if (!circuit::within_limits(n, clauses) || clauses.size() > max_rows) return {};
    try {
        Clause marks(n + 1);
        Clauses input;
        for (auto row : clauses) {
            budget.charge(row.size() + 1);
            if (normalize_clause(row, marks)) input.push_back(std::move(row));
        }
        for (const bool folded : {false, true}) {
            const unsigned all = folded ? Comparisons(n, budget).run(input) : n;
            Compiler compiler(all, budget);
            compiler.expand(all, input, folded);
            if (!compiler.gates) continue;
            compiler.priority.resize(n + 1); // without the variables added here
            // Behind indicators: the variables of their definitions
            for (const auto &[base, indicator] : compiler.triggers)
                for (int l : base)
                    if (var_of(l) <= int(n)) ++compiler.priority[var_of(l)];
            return std::move(compiler.priority);
        }
    } catch (const Limit &) {
    }
    return {};
}

std::optional<mpz_class> count_with_patterns(unsigned n, const circuit::Clauses &clauses,
                                             circuit::Budget &budget, std::string &detail,
                                             Enumerator enumerate) {
    return compile(n, clauses, budget, detail, enumerate, nullptr);
}

std::optional<mpz_class> extend(unsigned n, const Clauses &rows, Budget &budget, std::string &detail,
                                PrefixCounter counter) {
    // Shared disjunctions can survive even if there is no gate to compile.
    // Keep a failed raw trial from consuming the entire prefix allowance.
    if (!within_limits(n, rows) || rows.size() > max_rows) return {};
    auto raw = budget.limited(240'000'000, [&](Budget &b) {
        return count_shared(n, rows, b, detail, GuardMode::overlapping);
    });
    if (raw.hit_limit && budget.remaining()) {
        raw = budget.limited(900'000'000, [&](Budget &b) {
            return count_shared(n, rows, b, detail, GuardMode::overlapping_with_diagrams);
        });
    }
    if (raw.count || !counter || !budget.remaining()) return raw.count;
    auto answer = compile(n, rows, budget, detail, nullptr, counter);
    if (answer || !budget.remaining()) return answer;

    // A copy in just one clause can hide a gate proof or a rank bit.
    // Retry once on the exact signed quotient. Each removed coordinate
    // has a unique extension, so the count needs no free-variable factor.
    auto reduced = circuit::coalesce_aliases(n, rows, budget);
    if (!reduced) return {};
    answer = compile(reduced->n, reduced->clauses, budget, detail, nullptr, counter);
    if (answer) detail += " aliases=" + std::to_string(n - reduced->n);
    return answer;
}
} // namespace GanakInt::control
