// SPDX-License-Identifier: MIT

// Counts by branching on groups of variables of which one is true (the label of a vertex, a cell, ..), and writes the
// count proof. Uses symmetry and the pigeonhole rule. Subproblems that are the same up to renaming are one lemma.

#include "proof.hpp"
#include "count.hpp"
#include "../circuit/binary_clauses.hpp"
#include "../count_proof/problem.hpp"
#include "../elimination/proof.hpp"
#include "arrange.hpp"
#include "naming.hpp"
#include "pigeonholes.hpp"

#include <algorithm>
#include <map>
#include <numeric>
#include <unordered_map>

namespace GanakInt::finite_domain {
namespace {

using circuit::pair_key;
using count_proof::Lemmas;
using count_proof::literal_form;
using count_proof::word;

// What rule `b` counts, for problems whose counts fit in 64 bits.
uint64_t sum_out(const Problem &p, const std::vector<unsigned> &order, Budget &budget) {
    struct Table {
        IDs vars; // bit i of an index is the value of vars[i]
        std::vector<uint64_t> cells;
    };
    std::vector<Table> tables;
    for (const auto &row : p.rows) {
        Table t;
        for (int lit : row) t.vars.push_back(var_of(lit));
        std::sort(t.vars.begin(), t.vars.end());
        t.vars.erase(std::unique(t.vars.begin(), t.vars.end()), t.vars.end());
        t.cells.assign(size_t(1) << t.vars.size(), 0);
        for (int lit : row) {
            const auto at = std::lower_bound(t.vars.begin(), t.vars.end(), var_of(lit)) - t.vars.begin();
            for (size_t i = 0; i < t.cells.size(); ++i) t.cells[i] |= ((i >> at) & 1) == (lit > 0);
        }
        tables.push_back(std::move(t));
    }
    uint64_t total = 1;
    size_t left = p.vars.size();
    for (unsigned x : order) {
        std::vector<Table> with, others;
        for (auto &t : tables)
            (std::binary_search(t.vars.begin(), t.vars.end(), int(x)) ? with : others).push_back(std::move(t));
        Table sum;
        for (const auto &t : with) sum.vars.insert(sum.vars.end(), t.vars.begin(), t.vars.end());
        std::sort(sum.vars.begin(), sum.vars.end());
        sum.vars.erase(std::unique(sum.vars.begin(), sum.vars.end()), sum.vars.end());
        std::erase(sum.vars, int(x));
        std::vector<uint64_t> all(size_t(2) << sum.vars.size(), 1);
        const size_t top = sum.vars.size();
        budget.charge(all.size() * with.size());
        for (const auto &t : with) {
            IDs at;
            for (int v : t.vars)
                at.push_back(v == int(x) ? int(top)
                                         : int(std::lower_bound(sum.vars.begin(), sum.vars.end(), v) - sum.vars.begin()));
            for (size_t i = 0; i < all.size(); ++i) {
                size_t j = 0;
                for (size_t k = 0; k < at.size(); ++k) j |= ((i >> at[k]) & 1) << k;
                all[i] *= t.cells[j];
            }
        }
        sum.cells.resize(size_t(1) << top);
        for (size_t i = 0; i < sum.cells.size(); ++i) sum.cells[i] = all[i] + all[i | (size_t(1) << top)];
        --left;
        if (sum.vars.empty())
            total *= sum.cells[0];
        else
            others.push_back(std::move(sum));
        tables = std::move(others);
    }
    return total << left;
}

struct Plan {
    bool ranked;
    bool finish; // decide a whole group also if more than one of it can be true
    unsigned table_vars;
    uint64_t table_cells;
};

class Prover {
  public:
    using Uses = std::unordered_map<Hash, unsigned>;
    // With the uses of an earlier run, what was used once is written in place and not as a lemma.
    Prover(const Plan &how, Budget &work, size_t max_text, const Uses *known = nullptr)
        : plan(how), budget(work), limit(max_text), earlier(known) {}

    mpz_class run(Problem p, const IDs &rank, std::string &out) { return solve(std::move(p), {}, rank, out); }
    const std::string &lemma_text() const { return lemmas.text(); }
    size_t lemma_count() const { return lemmas.size(); }
    size_t orbits = 0, swaps = 0, leaves = 0;
    bool overlaps = false; // `finish` made a difference
    Uses times_used;

  private:
    using Pairs = std::unordered_map<Hash, size_t>;
    Plan plan;
    Budget &budget;
    size_t limit;
    const Uses *earlier;
    Lemmas lemmas;

    // `focus`: the group that is being branched on, its other literals are next.
    mpz_class solve(Problem p, IDs focus, const IDs &rank, std::string &out) {
        if (!count_proof::propagate(p, out, budget)) {
            out += "f\n";
            return 0;
        }
        std::erase_if(focus, [&](int l) { return !std::binary_search(p.vars.begin(), p.vars.end(), var_of(l)); });
        if (!focus.empty()) return branch(p, focus, rank, out);
        unsigned free = 0;
        const auto parts = count_proof::components(p, free, budget);
        mpz_class count = mpz_class(1) << free;
        for (size_t i = 0; i < parts.size(); ++i) {
            const bool last = i + 1 == parts.size() && !free;
            if (!last) count_proof::part(parts[i], out);
            count *= lemma(parts[i], rank, out);
            if (last) return count;
        }
        out += "t\n";
        return count;
    }

    mpz_class lemma(const Problem &p, const IDs &rank, std::string &out) {
        IDs images;
        const Grid grid(p, budget);
        Naming naming(grid);
        naming.finish(images);
        const Problem c = naming.problem();
        Hash key = c.vars.size();
        for (const auto &row : c.rows) {
            for (int l : row) key = mix(key + Hash(int64_t(l)));
            key = mix(key);
        }
        ++times_used[key];
        if (earlier) {
            const auto it = earlier->find(key);
            if (it != earlier->end() && it->second == 1) {
                if (out.size() > limit) throw circuit::OutOfBudget{};
                return body(p, c, images, rank, out);
            }
        }
        const auto *known = lemmas.find(c);
        if (!known) {
            IDs ranks(images.size() + 1);
            for (size_t i = 0; i < images.size(); ++i) ranks[i + 1] = rank[var_of(images[i])];
            std::string tree;
            IDs same(images.size());
            std::iota(same.begin(), same.end(), 1);
            const mpz_class count = body(c, c, same, ranks, tree);
            known = &lemmas.add(c, count, tree);
            if (lemmas.text().size() > limit) throw circuit::OutOfBudget{};
        }
        Lemmas::use(*known, images, out);
        return known->count;
    }

    // Counts `p`, which is `c` with other names: all choices are made in `c`.
    mpz_class body(const Problem &p, const Problem &c, const IDs &images, const IDs &rank, std::string &out) {
        if (c.vars.size() <= plan.table_vars) {
            elimination::TableLimits limits;
            limits.width = 14;
            limits.cells = plan.table_cells;
            const std::vector<unsigned> vars(c.vars.begin(), c.vars.end());
            auto t = elimination::prove_tables(vars, c.rows, budget, limits);
            if (t && !t->cut) {
                ++leaves;
                const auto count = circuit::integer(sum_out(c, t->order, budget));
                for (unsigned &x : t->order) x = unsigned(var_of(images[x - 1]));
                out += t->line();
                return count;
            }
        }
        IDs ranks(images.size() + 1);
        for (size_t i = 0; i < images.size(); ++i) ranks[i + 1] = rank[var_of(images[i])];
        IDs group = choose(c, ranks);
        for (int &l : group) l = l < 0 ? -images[-l - 1] : images[l - 1];
        return branch(p, group, rank, out);
    }

    Pairs exclusions(const Problem &p) {
        Pairs pairs;
        for (size_t i = 0; i < p.rows.size(); ++i)
            if (p.rows[i].size() == 2) pairs.emplace(pair_key(-p.rows[i][0], -p.rows[i][1]), i);
        budget.charge(4 * p.rows.size());
        return pairs;
    }

    static bool exclusive(const Clause &row, const Pairs &pairs) {
        for (size_t i = 0; i < row.size(); ++i)
            for (size_t j = 0; j < i; ++j)
                if (!pairs.count(pair_key(row[i], row[j]))) return false;
        return true;
    }

    const Clause &choose(const Problem &p, const IDs &rank) {
        const auto pairs = exclusions(p);
        std::unordered_map<int, unsigned> occurs;
        int first = 0;
        for (const auto &row : p.rows)
            for (int l : row) {
                ++occurs[l];
                if (!first || rank[var_of(l)] < rank[first]) first = var_of(l);
            }
        const Clause *best = nullptr;
        double best_score = -1;
        for (const auto &row : p.rows) {
            budget.charge(2 * row.size());
            if (plan.ranked && std::none_of(row.begin(), row.end(), [&](int l) { return var_of(l) == first; })) continue;
            double score = 0;
            const auto size = double(row.size());
            if (plan.ranked)
                score = 1 / size;
            else {
                unsigned most = 0;
                for (int l : row) {
                    const auto it = occurs.find(-l);
                    if (it == occurs.end()) continue;
                    score += it->second;
                    most = std::max(most, it->second);
                }
                score /= size * size;
                if (most < 2) score /= 1000;
            }
            if (exclusive(row, pairs)) score += 1e6;
            if (score > best_score) {
                best_score = score;
                best = &row;
            }
        }
        return *best;
    }

    // Renamings of `p` that take literal from[i] to to[i]: the variables they move.
    static std::vector<std::pair<int, int>> moves(const IDs &from, const IDs &to) {
        std::vector<std::pair<int, int>> moved;
        for (size_t i = 0; i < from.size(); ++i)
            if (from[i] != to[i]) moved.emplace_back(var_of(from[i]), from[i] < 0 ? -to[i] : to[i]);
        return moved;
    }

    // Equal CNFs do not imply it: without such a symmetry, the names say nothing about the literals singled out.
    static bool takes(const IDs &from, const IDs &to, const IDs &lits, const IDs &images) {
        for (size_t i = 0; i < lits.size(); ++i) {
            const auto at = std::find_if(from.begin(), from.end(), [&](int l) { return var_of(l) == var_of(lits[i]); });
            const int image = to[size_t(at - from.begin())];
            if ((*at == lits[i] ? image : -image) != images[i]) return false;
        }
        return true;
    }

    static void write_sym(const std::vector<std::pair<int, int>> &sym, std::string &out) {
        word(out, sym.size());
        for (const auto &[v, l] : sym) {
            word(out, uint64_t(v));
            out += std::to_string(l) + ' ';
        }
    }

    struct Case {
        int lit;
        size_t from, sym;
    };
    struct Orbit {
        std::vector<Case> cases;
        std::vector<std::vector<std::pair<int, int>>> syms;
    };

    // The largest set of literals in `group` that exclude each other and that symmetries take to each other.
    Orbit symmetric(const Problem &p, const IDs &group, const Pairs &pairs) {
        Orbit best;
        if (group.size() < 2) return best;
        const Grid grid(p, budget);
        const Naming base(grid);
        std::map<Hash, IDs> classes;
        for (int l : group) classes[base.color_of(l)].push_back(l);
        for (auto &[hash, all] : classes) {
            IDs left = all;
            while (left.size() > best.cases.size() && left.size() > 1) {
                Orbit o;
                const int root = left[0];
                o.cases.push_back({root, 0, 0});
                Naming named = base;
                named.single_out(root);
                IDs from;
                named.finish(from);
                const Hash form = named.fingerprint();
                std::vector<std::unordered_map<int, int>> maps;
                auto has = [&](int l) {
                    return std::any_of(o.cases.begin(), o.cases.end(), [&](const Case &c) { return c.lit == l; });
                };
                auto excluded = [&](int l) {
                    return std::all_of(o.cases.begin(), o.cases.end(),
                                       [&](const Case &c) { return pairs.count(pair_key(c.lit, l)); });
                };
                auto close = [&] {
                    for (size_t i = 0; i < o.cases.size(); ++i)
                        for (size_t s = 0; s < maps.size(); ++s) {
                            const int l = maps[s].at(o.cases[i].lit);
                            if (!has(l) && std::find(left.begin(), left.end(), l) != left.end() && excluded(l))
                                o.cases.push_back({l, i, s});
                        }
                };
                for (int l : left) {
                    if (has(l) || !excluded(l)) continue;
                    Naming other = base;
                    other.single_out(l);
                    IDs to;
                    other.finish(to);
                    if (other.fingerprint() != form) continue;
                    std::unordered_map<int, int> map;
                    for (size_t i = 0; i < from.size(); ++i) {
                        map[from[i]] = to[i];
                        map[-from[i]] = -to[i];
                    }
                    maps.push_back(std::move(map));
                    o.syms.push_back(moves(from, to));
                    close();
                }
                std::erase_if(left, has);
                if (o.cases.size() > 1 && o.cases.size() > best.cases.size()) best = std::move(o);
            }
        }
        return best;
    }

    struct Swaps {
        IDs lits;
        std::vector<std::vector<std::pair<int, int>>> syms;
    };

    // Many literals of `group` such that any two neighbors can be swapped and all others stay.
    Swaps interchangeable(const Problem &p, const IDs &group) {
        Swaps best;
        const Grid grid(p, budget);
        const Naming base(grid);
        std::map<Hash, IDs> classes;
        for (int l : group) classes[base.color_of(l)].push_back(l);
        for (const auto &[hash, all] : classes) {
            if (all.size() <= std::max<size_t>(1, best.lits.size())) continue;
            const auto named = [&](const IDs &order, IDs &images) {
                Naming n = base;
                for (int l : order) n.single_out(l);
                n.finish(images);
                return n.fingerprint();
            };
            IDs from;
            const Hash form = named(all, from);
            Swaps now{{all[0]}, {}};
            for (size_t i = 0; i + 1 < all.size(); ++i) {
                IDs order = all, to;
                std::swap(order[i], order[i + 1]);
                if (named(order, to) == form && takes(from, to, all, order))
                    now.syms.push_back(moves(from, to));
                else {
                    if (now.lits.size() > std::max<size_t>(1, best.lits.size())) best = now;
                    now = Swaps{};
                }
                now.lits.push_back(all[i + 1]);
            }
            if (now.lits.size() > std::max<size_t>(1, best.lits.size())) best = std::move(now);
        }
        return best;
    }

    mpz_class branch_swaps(const Problem &p, const Swaps &s, const IDs &others, const IDs &rank, std::string &out) {
        ++swaps;
        const size_t m = s.lits.size();
        out += "h ";
        word(out, m);
        for (int l : s.lits) literal_form(out, l);
        for (const auto &sym : s.syms) write_sym(sym, out);
        out.back() = '\n';
        mpz_class count = 0, times = 1;
        for (size_t t = 0; t <= m; ++t) {
            Problem q = p;
            Clauses front;
            for (size_t i = 0; i < m; ++i) front.push_back({i < t ? s.lits[i] : -s.lits[i]});
            q.rows.insert(q.rows.begin(), front.begin(), front.end());
            count += times * solve(std::move(q), others, rank, out);
            times = times * (unsigned long)(m - t) / (unsigned long)(t + 1);
        }
        return count;
    }

    static void write(const Orbit &o, size_t row, const Pairs &pairs, std::string &out) {
        out += "o ";
        word(out, row);
        word(out, o.syms.size());
        for (const auto &sym : o.syms) write_sym(sym, out);
        literal_form(out, o.cases[0].lit);
        word(out, o.cases.size() - 1);
        for (size_t i = 1; i < o.cases.size(); ++i) {
            literal_form(out, o.cases[i].lit);
            word(out, i - 1 - o.cases[i].from);
            word(out, o.cases[i].sym);
            for (size_t j = i; j--;) word(out, pairs.at(pair_key(o.cases[i].lit, o.cases[j].lit)));
        }
        out.back() = '\n';
    }

    mpz_class branch(const Problem &p, const IDs &group, const IDs &rank, std::string &out) {
        const auto pairs = exclusions(p);
        if (!exclusive(group, pairs)) {
            overlaps = true;
            if (plan.finish) {
                const Swaps s = interchangeable(p, group);
                if (s.lits.size() > 1) {
                    IDs others = group;
                    std::erase_if(others, [&](int l) { return std::find(s.lits.begin(), s.lits.end(), l) != s.lits.end(); });
                    return branch_swaps(p, s, others, rank, out);
                }
                auto [yes, no] = count_proof::split(p, group[0], out);
                const IDs others(group.begin() + 1, group.end());
                mpz_class count = solve(std::move(yes), others, rank, out);
                count += solve(std::move(no), others, rank, out);
                return count;
            }
        }
        const Orbit o = symmetric(p, group, pairs);
        if (o.cases.size() < 2) {
            const int lit = group[0];
            auto [yes, no] = count_proof::split(p, lit, out);
            mpz_class count = solve(std::move(yes), {}, rank, out);
            count += solve(std::move(no), IDs(group.begin() + 1, group.end()), rank, out);
            return count;
        }
        ++orbits;
        const auto in_orbit = [&](int l) {
            return std::any_of(o.cases.begin(), o.cases.end(), [&](const Case &c) { return c.lit == l; });
        };
        size_t covered = 0;
        for (size_t i = 0; i < p.rows.size() && !covered; ++i)
            if (std::all_of(p.rows[i].begin(), p.rows[i].end(), in_orbit)) covered = i + 1;
        write(o, covered, pairs, out);
        Problem first = p;
        first.rows.insert(first.rows.begin(), Clause{o.cases[0].lit});
        mpz_class count = solve(std::move(first), {}, rank, out) * (unsigned long)o.cases.size();
        if (covered) return count;
        Problem rest = p;
        Clauses front;
        for (const Case &c : o.cases) front.push_back({-c.lit});
        rest.rows.insert(rest.rows.begin(), front.begin(), front.end());
        IDs others = group;
        std::erase_if(others, in_orbit);
        count += solve(std::move(rest), others, rank, out);
        return count;
    }
};

} // namespace

std::optional<circuit::CountProof> prove_labels(const circuit::Formula &formula, Budget &budget,
                                                std::string &detail) {
    if (!within_limits(formula.n, formula.clauses)) {
        detail = "too large";
        return {};
    }
    Problem p;
    p.vars.resize(formula.n);
    std::iota(p.vars.begin(), p.vars.end(), 1);
    p.rows = formula.clauses;
    IDs rank;
    std::string holes;
    size_t cliques = 0;
    try {
        Pigeonholes pigeonholes(formula, budget);
        pigeonholes.merge(p, holes);
        cliques = pigeonholes.apply(p, holes);
        rank = arrange({formula.n, p.rows}, budget);
    } catch (const circuit::OutOfBudget &) {
        detail = "work limit";
        return {};
    }
    const Plan plans[] = {{false, true, 48, 1 << 12}, {true, true, 48, 1 << 12}, {false, false, 48, 1 << 12}};
    std::optional<circuit::CountProof> best;
    size_t max_text = size_t(1) << 30;
    bool overlaps = false;
    // Each plan first gets little work, so that a bad one does not use up all.
    for (uint64_t work = 20000000; !best && budget.remaining(); work *= 4)
        for (const Plan &plan : plans) {
            if (!plan.finish && !overlaps) continue;
            const auto attempt = [&](const Prover::Uses *uses, Prover::Uses &now) {
                Prover prover(plan, budget, max_text, uses);
                std::string tree;
                mpz_class count;
                try {
                    budget.limited(work, [&](Budget &) { count = prover.run(p, rank, tree); });
                } catch (const circuit::OutOfBudget &) {
                    overlaps |= prover.overlaps;
                    return false;
                }
                overlaps |= prover.overlaps;
                now = std::move(prover.times_used);
                std::string text = count_proof::keep_all(formula.clauses.size()) + prover.lemma_text() + holes + tree;
                if (best && best->text.size() <= text.size()) return true;
                max_text = text.size();
                detail = std::string(plan.ranked ? "in order" : "by degree") + (plan.finish ? "" : ", single") +
                         " lemmas=" + std::to_string(prover.lemma_count()) +
                         " cliques=" + std::to_string(cliques) + " orbits=" + std::to_string(prover.orbits) + " swaps=" + std::to_string(prover.swaps) +
                         " tables=" + std::to_string(prover.leaves) + " bytes=" + std::to_string(text.size());
                best = {std::move(count), std::move(text)};
                return true;
            };
            Prover::Uses uses, unused;
            if (attempt(nullptr, uses)) attempt(&uses, unused);
        }
    if (!best) detail = "work limit";
    return best;
}

} // namespace GanakInt::finite_domain
