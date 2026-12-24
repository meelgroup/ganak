// SPDX-License-Identifier: MIT

// Counts by branching on groups of variables of which one is true (the label of a vertex, a cell, ..), and writes the
// count proof. Uses symmetry and the pigeonhole rule. Subproblems that are the same up to renaming are one lemma.

#include "proof.hpp"
#include "count.hpp"
#include "../count_proof/problem.hpp"
#include "../elimination/proof.hpp"

#include <algorithm>
#include <numeric>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

namespace GanakInt::finite_domain {
namespace {

using circuit::Budget;
using circuit::Clause;
using circuit::Clauses;
using circuit::var_of;
using count_proof::Lemmas;
using count_proof::literal_form;
using count_proof::Problem;
using count_proof::word;
using Hash = uint64_t;
using IDs = std::vector<int>;

Hash mix(Hash x) {
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

Hash pair_key(int a, int b) {
    if (a > b) std::swap(a, b);
    return (Hash(uint32_t(a)) << 32) | uint32_t(b);
}

// The clauses by position of their variables: literal 2i or 2i+1 is variable i or its negation.
struct Grid {
    const Problem &p;
    Budget &budget;
    size_t n;
    std::vector<int> lits, in_rows;
    std::vector<size_t> ends{0}, first; // of the rows in `lits`, and of the literals in `in_rows`

    Grid(const Problem &problem, Budget &work) : p(problem), budget(work), n(p.vars.size()), first(2 * n + 2) {
        std::vector<int> index(size_t(p.vars.back()) + 1);
        for (size_t i = 0; i < n; ++i) index[p.vars[i]] = int(i);
        for (const auto &row : p.rows) {
            for (int lit : row) {
                lits.push_back(2 * index[var_of(lit)] + (lit < 0));
                ++first[lits.back() + 2];
            }
            ends.push_back(lits.size());
        }
        for (size_t l = 2; l < first.size(); ++l) first[l] += first[l - 1];
        in_rows.resize(lits.size());
        for (size_t r = 0; r < p.rows.size(); ++r)
            for (size_t i = ends[r]; i < ends[r + 1]; ++i) in_rows[first[lits[i] + 1]++] = int(r);
        budget.charge(4 * lits.size() + n);
    }

    size_t place(int lit) const {
        const auto at = std::lower_bound(p.vars.begin(), p.vars.end(), var_of(lit)) - p.vars.begin();
        return 2 * size_t(at) + (lit < 0);
    }
};

// Colors of literals that do not depend on names or order, made finer until each literal has
// its own. Choices between literals of the same color are not all tried: if they are not
// symmetric, equal problems can look different. That costs lemmas, never correctness.
class Naming {
  public:
    explicit Naming(const Grid &grid) : g(&grid), of(2 * g->n), classes{{1, 2 * g->n}} {
        std::vector<int> all(2 * g->n);
        std::iota(all.begin(), all.end(), 0);
        refine(std::move(all));
    }

    Hash color_of(int lit) const { return classes[of[g->place(lit)]].color; }
    void single_out(int lit) { mark(int(g->place(lit))); }

    // images[i - 1] is the literal that gets the name i.
    void finish(IDs &images) {
        while (classes.size() < 2 * g->n) mark(pick());
        std::vector<std::pair<Hash, int>> order(g->n);
        for (int i = 0; i < int(g->n); ++i) {
            const Hash yes = classes[of[2 * i]].color, no = classes[of[2 * i + 1]].color;
            order[i] = {std::max(yes, no), 2 * i + (no > yes)};
        }
        std::sort(order.begin(), order.end());
        name.resize(2 * g->n);
        images.resize(g->n);
        for (size_t i = 0; i < g->n; ++i) {
            const int l = order[i].second;
            name[l] = int(i) + 1;
            name[l ^ 1] = -int(i) - 1;
            images[i] = (l & 1) ? -g->p.vars[l / 2] : g->p.vars[l / 2];
        }
        g->budget.charge(8 * g->n);
    }

    // The renamed problem, after finish().
    Problem problem() const {
        Problem r;
        r.vars.resize(g->n);
        std::iota(r.vars.begin(), r.vars.end(), 1);
        for (size_t row = 0; row + 1 < g->ends.size(); ++row) {
            Clause c;
            for (size_t i = g->ends[row]; i < g->ends[row + 1]; ++i) c.push_back(name[g->lits[i]]);
            std::sort(c.begin(), c.end());
            c.erase(std::unique(c.begin(), c.end()), c.end());
            r.rows.push_back(std::move(c));
        }
        std::sort(r.rows.begin(), r.rows.end());
        r.rows.erase(std::unique(r.rows.begin(), r.rows.end()), r.rows.end());
        g->budget.charge(10 * g->lits.size());
        return r;
    }

    // Of the renamed rows, whatever their order.
    Hash fingerprint() const {
        Hash all = 0;
        for (size_t row = 0; row + 1 < g->ends.size(); ++row) {
            Hash h = 0;
            for (size_t i = g->ends[row]; i < g->ends[row + 1]; ++i) h += mix(Hash(int64_t(name[g->lits[i]])));
            all += mix(h);
        }
        g->budget.charge(g->lits.size());
        return all;
    }

  private:
    struct Class {
        Hash color;
        size_t size;
    };
    const Grid *g;
    std::vector<int> of; // class of a literal
    std::vector<Class> classes;
    IDs name;
    Hash marks = 0;

    void refine(std::vector<int> changed) {
        std::vector<char> row_seen(g->ends.size()), lit_seen(2 * g->n);
        std::vector<Hash> sum(2 * g->n);
        std::vector<int> rows, touched;
        while (!changed.empty() && classes.size() < 2 * g->n) {
            uint64_t work = 0;
            rows.clear();
            touched.clear();
            const auto touch = [&](int l) {
                if (!lit_seen[l]) {
                    lit_seen[l] = 1;
                    touched.push_back(l);
                }
            };
            for (int l : changed) {
                touch(l ^ 1);
                sum[l ^ 1] += mix(classes[of[l]].color + 7);
                work += g->first[l + 1] - g->first[l];
                for (size_t i = g->first[l]; i < g->first[l + 1]; ++i) {
                    const int r = g->in_rows[i];
                    if (!row_seen[r]) {
                        row_seen[r] = 1;
                        rows.push_back(r);
                    }
                }
            }
            for (int r : rows) {
                row_seen[r] = 0;
                Hash h = 0;
                const size_t from = g->ends[r], to = g->ends[r + 1];
                for (size_t i = from; i < to; ++i) h += mix(classes[of[g->lits[i]]].color);
                h = mix(h + (to - from));
                for (size_t i = from; i < to; ++i) {
                    touch(g->lits[i]);
                    sum[g->lits[i]] += h;
                }
                work += 2 * (to - from);
            }
            std::vector<std::tuple<Hash, Hash, int>> order;
            for (int l : touched) {
                order.emplace_back(classes[of[l]].color, sum[l], l);
                lit_seen[l] = 0;
                sum[l] = 0;
            }
            std::sort(order.begin(), order.end());
            g->budget.charge(work + 8 * order.size() + g->n / 8);
            changed.clear();
            for (size_t i = 0, j; i < order.size(); i = j) {
                const int old = of[std::get<2>(order[i])];
                // Runs of the same new color, the longest keeps the old one if nothing else does.
                std::vector<std::pair<size_t, size_t>> runs;
                for (j = i; j < order.size() && std::get<0>(order[j]) == std::get<0>(order[i]); ++j)
                    if (j == i || std::get<1>(order[j]) != std::get<1>(order[j - 1]))
                        runs.emplace_back(j, 1);
                    else
                        ++runs.back().second;
                size_t keeps = runs.size();
                if (j - i == classes[old].size) {
                    keeps = 0;
                    for (size_t k = 1; k < runs.size(); ++k)
                        if (runs[k].second > runs[keeps].second) keeps = k;
                }
                for (size_t k = 0; k < runs.size(); ++k) {
                    if (k == keeps) continue;
                    const auto [at, size] = runs[k];
                    classes[old].size -= size;
                    classes.push_back({mix(std::get<0>(order[at]) + 3 * mix(std::get<1>(order[at]))), size});
                    for (size_t x = at; x < at + size; ++x) {
                        const int l = std::get<2>(order[x]);
                        of[l] = int(classes.size()) - 1;
                        changed.push_back(l);
                    }
                }
            }
        }
    }

    void mark(int l) {
        const Hash color = mix(classes[of[l]].color + ++marks);
        if (classes[of[l]].size == 1) {
            classes[of[l]].color = color;
            return refine({l});
        }
        --classes[of[l]].size;
        of[l] = int(classes.size());
        classes.push_back({color, 1});
        refine({l});
    }

    // The first literal of a smallest class.
    int pick() const {
        int best = -1;
        for (int i = 0; i < int(classes.size()); ++i) {
            const auto &c = classes[i];
            if (c.size > 1 && (best < 0 || std::pair(c.size, c.color) < std::pair(classes[best].size, classes[best].color)))
                best = i;
        }
        g->budget.charge(classes.size());
        return int(std::find(of.begin(), of.end(), best) - of.begin());
    }
};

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
                if (named(order, to) == form)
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

// An order of the variables, groups together, in which few groups are open at any time.
IDs arrange(const circuit::Formula &f, Budget &budget) {
    std::unordered_set<Hash> pairs;
    for (const auto &row : f.clauses)
        if (row.size() == 2) pairs.insert(pair_key(-row[0], -row[1]));
    IDs group(f.n + 1, -1);
    std::vector<IDs> members;
    std::vector<size_t> longest(f.clauses.size());
    std::iota(longest.begin(), longest.end(), 0);
    std::stable_sort(longest.begin(), longest.end(),
                     [&](size_t a, size_t b) { return f.clauses[a].size() > f.clauses[b].size(); });
    for (bool exclusive : {true, false})
        for (size_t i : longest) {
            const auto &row = f.clauses[i];
            if (row.size() < (exclusive ? 2 : 3) || row.size() > 256) continue;
            budget.charge(row.size() * row.size());
            bool ok = std::all_of(row.begin(), row.end(), [&](int l) { return group[var_of(l)] < 0; });
            for (size_t a = 0; a < row.size() && ok && exclusive; ++a)
                for (size_t b = 0; b < a && ok; ++b) ok = pairs.count(pair_key(row[a], row[b]));
            if (!ok) continue;
            members.emplace_back();
            for (int l : row)
                if (group[var_of(l)] < 0) {
                    group[var_of(l)] = int(members.size()) - 1;
                    members.back().push_back(var_of(l));
                }
        }
    for (unsigned v = 1; v <= f.n; ++v)
        if (group[v] < 0) {
            group[v] = int(members.size());
            members.push_back({int(v)});
        }
    const size_t m = members.size();
    if (m > 4000) {
        IDs rank(f.n + 1);
        std::iota(rank.begin(), rank.end(), 0);
        return rank;
    }
    std::vector<IDs> near(m);
    for (const auto &row : f.clauses) {
        if (row.size() > 64) continue;
        budget.charge(row.size() * row.size());
        for (int a : row)
            for (int b : row)
                if (group[var_of(a)] != group[var_of(b)]) near[group[var_of(a)]].push_back(group[var_of(b)]);
    }
    for (auto &a : near) {
        std::sort(a.begin(), a.end());
        a.erase(std::unique(a.begin(), a.end()), a.end());
    }

    IDs best;
    double best_cost = 0;
    const size_t starts = std::min<size_t>(m, 1 + 2000000 / (m * m + 1));
    for (size_t s = 0; s < starts; ++s) {
        std::vector<char> placed(m), open(m);
        std::vector<unsigned> fresh(m); // neighbors neither placed nor open
        for (size_t i = 0; i < m; ++i) fresh[i] = unsigned(near[i].size());
        IDs order;
        size_t width = 0;
        double cost = 0;
        auto touch = [&](size_t x) {
            for (int y : near[x]) --fresh[y];
        };
        for (size_t step = 0; step < m; ++step) {
            budget.charge(m);
            size_t next = m;
            if (!step)
                next = s * m / starts;
            else {
                auto rate = [&](size_t i) { return std::pair(fresh[i] + !open[i], !open[i]); };
                for (size_t i = 0; i < m; ++i)
                    if (!placed[i] && (next == m || rate(i) < rate(next))) next = i;
            }
            placed[next] = 1;
            order.push_back(int(next));
            if (open[next])
                --width;
            else
                touch(next);
            open[next] = 0;
            for (int y : near[next])
                if (!placed[y] && !open[y]) {
                    open[y] = 1;
                    ++width;
                    touch(size_t(y));
                }
            cost += double(uint64_t(1) << std::min<size_t>(width, 60));
        }
        if (best.empty() || cost < best_cost) {
            best = order;
            best_cost = cost;
        }
    }
    IDs rank(f.n + 1);
    int at = 0;
    for (int g : best)
        for (int v : members[g]) rank[v] = ++at;
    return rank;
}

// Rows (vertices) of literals (labels), where a label of one row can exclude the same label of
// another. If as many rows as there are labels exclude each other, then each of them has exactly
// one label, and each label is used: line `x`. Two such sets that differ by one row show that these
// two rows have the same labels: line `i`, and one of them goes away.
class Pigeonholes {
  public:
    explicit Pigeonholes(const circuit::Formula &f, Budget &work) : budget(work), label(f.n + 1), cell(f.n + 1) {
        std::vector<IDs> near(f.n + 1);
        for (const auto &row : f.clauses) {
            if (row.size() != 2 || var_of(row[0]) == var_of(row[1])) continue;
            for (int l : row) cell[var_of(l)] += l < 0 ? 1 : -1;
        }
        for (const auto &row : f.clauses) // a row can have two literals too
            if (row.size() == 2 && is_cell(-row[0]) && is_cell(-row[1])) {
                near[var_of(row[0])].push_back(var_of(row[1]));
                near[var_of(row[1])].push_back(var_of(row[0]));
            }
        budget.charge(4 * f.clauses.size() + f.n);
        int groups = 0;
        for (unsigned v = 1; v <= f.n; ++v) {
            if (label[v]) continue;
            IDs todo{int(v)};
            label[v] = ++groups;
            while (!todo.empty()) {
                const int now = todo.back();
                todo.pop_back();
                for (int w : near[now])
                    if (!label[w]) {
                        label[w] = groups;
                        todo.push_back(w);
                    }
            }
        }
    }

    // Merges rows until there is nothing to merge.
    void merge(Problem &p, std::string &out) {
        for (;;) {
            read(p);
            for (const Set &s : sets)
                if (s.width < s.rows.size()) return;
            std::vector<char> used(sets.size());
            for (const Set &s : sets)
                if (s.from) used[&s - sets.data()] = used[s.from - 1] = 1;
            if (std::none_of(used.begin(), used.end(), [](char c) { return c; })) return;
            std::vector<size_t> at(sets.size()); // of the first column of a set
            size_t total = 0;
            std::string text;
            Clauses front;
            size_t count = 0;
            for (size_t i = 0; i < sets.size(); ++i)
                if (used[i]) {
                    write(p, sets[i], 0, true, text, front);
                    ++count;
                }
            for (size_t i = sets.size(); i--;)
                if (used[i]) {
                    at[i] = total;
                    total += sets[i].width;
                }
            finish(count, text, out);
            if (!join(p, front, at, total, out)) return;
        }
    }

    size_t apply(Problem &p, std::string &out) {
        read(p);
        std::vector<char> single(p.rows.size());
        for (int r : rows) single[r] = exactly_one(p.rows[r]);
        std::string text;
        Clauses front;
        for (Set s : sets) {
            std::stable_partition(s.rows.begin(), s.rows.end(), [&](int i) { return single[rows[i]]; });
            size_t last = 0;
            for (int i : s.rows) {
                last += !single[rows[i]];
                single[rows[i]] = 1;
            }
            write(p, s, last, false, text, front);
        }
        if (sets.empty()) return 0;
        finish(sets.size(), text, out);
        p.rows.insert(p.rows.begin(), front.begin(), front.end());
        return sets.size();
    }

  private:
    struct Set {
        IDs rows; // indices of `rows`
        size_t width;
        size_t from = 0; // the set, counted from 1, that has `other` in place of the last row
        int other = 0;
    };
    Budget &budget;
    IDs label, cell; // cell: the sign of the literal of v that others exclude
    IDs rows; // indices of rows of the problem
    std::vector<std::map<int, int>> by_label; // of each of them: label -> literal
    std::vector<Set> sets;
    std::unordered_map<Hash, size_t> pairs;

    bool exactly_one(const Clause &row) {
        budget.charge(row.size() * row.size());
        for (size_t i = 0; i < row.size(); ++i)
            for (size_t j = 0; j < i; ++j)
                if (!pairs.count(pair_key(row[i], row[j]))) return false;
        return true;
    }

    bool is_cell(int l) const { return l > 0 ? cell[var_of(l)] > 0 : cell[var_of(l)] < 0; }

    size_t width(const IDs &of) const {
        IDs all;
        for (int r : of)
            for (const auto &[l, lit] : by_label[r]) all.push_back(l);
        std::sort(all.begin(), all.end());
        return size_t(std::unique(all.begin(), all.end()) - all.begin());
    }

    void read(const Problem &p) {
        pairs.clear();
        rows.clear();
        by_label.clear();
        sets.clear();
        std::set<std::map<int, int>> known;
        std::unordered_map<int, IDs> in_rows;
        for (size_t i = 0; i < p.rows.size(); ++i) {
            const auto &row = p.rows[i];
            budget.charge(2 * row.size());
            if (row.size() == 2 && var_of(row[0]) != var_of(row[1])) pairs.emplace(pair_key(-row[0], -row[1]), i);
            if (row.size() > 64) continue;
            std::map<int, int> of;
            for (int l : row)
                if (is_cell(l)) of.emplace(label[var_of(l)], l);
            if (of.empty() || of.size() != row.size() || !known.insert(of).second) continue;
            for (int l : row) in_rows[l].push_back(int(rows.size()));
            rows.push_back(int(i));
            by_label.push_back(std::move(of));
        }
        const size_t n = rows.size();
        if (n > 2000) return;
        std::vector<std::vector<unsigned>> count(n, std::vector<unsigned>(n));
        for (const auto &row : p.rows) {
            if (row.size() != 2 || label[var_of(row[0])] != label[var_of(row[1])]) continue;
            const auto a = in_rows.find(-row[0]), b = in_rows.find(-row[1]);
            if (a == in_rows.end() || b == in_rows.end() || pairs.at(pair_key(-row[0], -row[1])) != size_t(&row - p.rows.data()))
                continue;
            for (int r : a->second)
                for (int s : b->second)
                    if (r != s) {
                        ++count[r][s];
                        ++count[s][r];
                    }
        }
        std::vector<std::vector<char>> edge(n, std::vector<char>(n));
        for (size_t r = 0; r < n; ++r)
            for (size_t s = 0; s < r; ++s) {
                if (!count[r][s]) continue;
                size_t common = 0;
                for (const auto &[l, lit] : by_label[r]) common += by_label[s].count(l);
                budget.charge(4 * by_label[r].size());
                edge[r][s] = edge[s][r] = common == count[r][s];
            }
        budget.charge(n * n + 2 * p.rows.size());
        std::vector<char> placed(n);
        for (size_t base = 0; base < n; ++base) {
            if (placed[base] || by_label[base].size() < 2) continue;
            Set s{{int(base)}, 0};
            IDs left, degree(n);
            for (size_t i = 0; i < n; ++i)
                if (edge[base][i]) left.push_back(int(i));
            for (int i : left)
                for (int j : left) degree[i] += edge[i][j];
            budget.charge(left.size() * left.size() + n);
            while (!left.empty()) {
                const int next = *std::max_element(left.begin(), left.end(), [&](int a, int b) { return degree[a] < degree[b]; });
                s.rows.push_back(next);
                IDs keep;
                for (int i : left)
                    if (edge[next][i])
                        keep.push_back(i);
                    else
                        for (int j : left) degree[j] -= edge[i][j];
                budget.charge(left.size() * (left.size() - keep.size() + 1));
                left = std::move(keep);
            }
            s.width = width(s.rows);
            if (s.rows.size() < s.width) continue;
            if (s.rows.size() > s.width) {
                sets = {s};
                return;
            }
            for (int r : s.rows) placed[r] = 1;
            sets.push_back(std::move(s));
            for (size_t k = sets.size() - 1; k < sets.size(); ++k)
                for (size_t r = 0; r < n; ++r) {
                    if (placed[r]) continue;
                    Set now = sets[k];
                    size_t missing = 0;
                    for (int m : now.rows)
                        if (!edge[r][m]) {
                            ++missing;
                            now.other = m;
                        }
                    budget.charge(now.rows.size());
                    if (missing != 1) continue;
                    std::erase(now.rows, now.other);
                    now.rows.push_back(int(r));
                    if (width(now.rows) != now.width) continue;
                    now.from = k + 1;
                    placed[r] = 1;
                    sets.push_back(std::move(now));
                }
        }
    }

    static void finish(size_t count, const std::string &text, std::string &out) {
        out += "x ";
        word(out, count);
        out += text;
        out.back() = '\n';
    }

    // The new rows go in front of those of earlier sets.
    void write(const Problem &p, const Set &s, size_t last, bool full, std::string &out, Clauses &front) {
        const size_t m = s.rows.size();
        std::map<int, size_t> column;
        for (int r : s.rows)
            for (const auto &[l, lit] : by_label[r]) column.emplace(l, 0);
        size_t next = 0;
        for (auto &[l, c] : column) c = ++next;
        for (size_t x : {s.width, last, size_t(full), m}) word(out, x);
        std::vector<size_t> excl;
        for (size_t k = 0; k < m; ++k) {
            const auto &row = p.rows[rows[s.rows[k]]];
            word(out, size_t(rows[s.rows[k]]));
            for (int l : row) {
                const int name = label[var_of(l)];
                word(out, column[name]);
                for (size_t e = k; e--;) {
                    const auto it = by_label[s.rows[e]].find(name);
                    if (it != by_label[s.rows[e]].end()) excl.push_back(pairs.at(pair_key(l, it->second)));
                }
            }
            word(out, 0);
        }
        word(out, excl.size());
        for (size_t x : excl) word(out, x);
        budget.charge(8 * excl.size());
        Clauses now;
        if (s.width < m)
            now.emplace_back();
        else {
            for (size_t k = 0; k < last; ++k) {
                const auto &row = p.rows[rows[s.rows[m - 1 - k]]];
                for (size_t i = 0; i < row.size(); ++i)
                    for (size_t j = i + 1; j < row.size(); ++j) now.push_back({-row[i], -row[j]});
            }
            if (full)
                for (auto it = column.rbegin(); it != column.rend(); ++it) now.push_back(in_column(s, it->first));
        }
        now.insert(now.end(), front.begin(), front.end());
        front = std::move(now);
    }

    Clause in_column(const Set &s, int name) const {
        Clause c;
        for (size_t k = s.rows.size(); k--;) {
            const auto it = by_label[s.rows[k]].find(name);
            if (it != by_label[s.rows[k]].end()) c.push_back(it->second);
        }
        return c;
    }

    // `front` has the columns of the sets, those of set i from at[i] on.
    bool join(Problem &p, const Clauses &front, const std::vector<size_t> &at, size_t total, std::string &out) {
        std::unordered_map<int, size_t> entry; // of the variable that goes away, from 1
        std::unordered_map<int, int> image;
        std::unordered_set<int> seen;
        std::string text, gone;
        const auto place = [&](size_t i, int name) {
            size_t after = 0;
            std::set<int> names;
            for (int r : sets[i].rows)
                for (const auto &[l, lit] : by_label[r]) names.insert(l);
            for (int l : names) after += l > name;
            return at[i] + after;
        };
        for (size_t i = 0; i < sets.size(); ++i) {
            const Set &s = sets[i];
            if (!s.from) continue;
            for (const auto &[name, a] : by_label[s.rows.back()]) {
                const auto it = by_label[s.other].find(name);
                if (it == by_label[s.other].end() || seen.count(var_of(a)) || var_of(it->second) == var_of(a)) continue;
                const int b = it->second;
                const size_t ci = place(s.from - 1, name), cj = place(i, name);
                std::vector<size_t> hints;
                for (int l : front[ci])
                    if (l != b) hints.push_back(total + pairs.at(pair_key(a, l)));
                for (int l : front[cj])
                    if (l != a) hints.push_back(total + pairs.at(pair_key(b, l)));
                literal_form(text, a);
                literal_form(text, b);
                word(text, ci);
                word(text, cj);
                const auto via = entry.find(var_of(b));
                word(text, via == entry.end() ? 0 : via->second);
                word(text, hints.size());
                for (size_t h : hints) word(text, h);
                budget.charge(8 * hints.size() + 100);
                int to = b;
                if (via != entry.end()) to = b > 0 ? image.at(b) : -image.at(-b);
                image[var_of(a)] = a > 0 ? to : -to;
                word(gone, size_t(var_of(a)));
                word(gone, entry.size());
                entry.emplace(var_of(a), entry.size() + 1);
                seen.insert(var_of(a));
                seen.insert(var_of(b));
            }
        }
        if (entry.empty()) {
            p.rows.insert(p.rows.begin(), front.begin(), front.end());
            return false;
        }
        out += "j ";
        word(out, entry.size());
        out += text;
        out.back() = '\n';
        out += "E " + gone + "0\n";
        Clauses all;
        for (const Clauses *from : {&front, &std::as_const(p.rows)})
            for (const auto &row : *from) {
                Clause c;
                bool sat = false;
                for (int l : row) {
                    const auto it = image.find(var_of(l));
                    if (it != image.end()) l = l > 0 ? it->second : -it->second;
                    if (std::find(c.begin(), c.end(), -l) != c.end()) {
                        sat = true;
                        break;
                    }
                    if (std::find(c.begin(), c.end(), l) == c.end()) c.push_back(l);
                }
                budget.charge(4 * row.size());
                if (!sat) all.push_back(std::move(c));
            }
        p.rows = std::move(all);
        std::erase_if(p.vars, [&](int v) { return image.count(v); });
        return true;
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
