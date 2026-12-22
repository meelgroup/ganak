// SPDX-License-Identifier: MIT
#include "proof.hpp"
#include "../count_proof/problem.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <numeric>

namespace GanakInt::relations {
namespace {
using namespace circuit;
using namespace count_proof;
using Lits = std::vector<int>;

// Names only propose symmetries: every swap is compared with the clauses before use.
struct Names {
    std::vector<int> cell, label, sign;

    Names(unsigned n, const Clauses &rows, Budget &budget)
        : cell(n + 1, -1), label(n + 1, -1), sign(n + 1) {
        orient(rows, budget);
        std::vector<Lits> covers, near(n + 1);
        std::vector<std::vector<unsigned>> in(n + 1);
        for (const auto &c : rows) {
            budget.charge(1 + c.size());
            if (c.size() < 2) continue;
            if (std::all_of(c.begin(), c.end(), [&](int l) { return sign[var_of(l)] * l > 0; })) {
                Lits cover;
                for (int l : c) cover.push_back(var_of(l));
                std::sort(cover.begin(), cover.end());
                if (std::adjacent_find(cover.begin(), cover.end()) == cover.end())
                    covers.push_back(std::move(cover));
            } else if (c.size() == 2 && var_of(c[0]) != var_of(c[1])) {
                near[var_of(c[0])].push_back(var_of(c[1]));
                near[var_of(c[1])].push_back(var_of(c[0]));
            }
        }
        std::stable_sort(covers.begin(), covers.end(),
                         [](const Lits &a, const Lits &b) { return a.size() > b.size(); });
        for (unsigned i = 0; i < covers.size(); ++i)
            for (int v : covers[i]) in[v].push_back(i);
        std::vector<int> hit(n + 1, -1);
        for (const auto &seed : covers) {
            if (std::any_of(seed.begin(), seed.end(), [&](int v) { return label[v] >= 0; })) continue;
            std::vector<Lits> cells{seed};
            for (size_t j = 0; j < seed.size(); ++j) name(seed[j], int(j));
            ++rows_named;
            for (size_t i = 0; i < cells.size(); ++i) {
                const Lits here = cells[i];
                budget.charge(1 + here.size());
                for (int v : here)
                    for (int y : near[v]) {
                        if (label[y] >= 0) continue;
                        for (unsigned k : in[y])
                            if (match(here, covers[k], near, hit, budget)) {
                                ++rows_named;
                                cells.push_back(covers[k]);
                                break;
                            }
                    }
            }
        }
        for (bool more = true; more;) {
            more = false;
            for (unsigned v = 1; v <= n; ++v) {
                if (label[v] >= 0) continue;
                budget.charge(1 + near[v].size());
                int l = -1;
                for (int u : near[v])
                    if (label[u] >= 0) l = l == -1 || l == label[u] ? label[u] : -2;
                if (l < 0) continue;
                name(int(v), l);
                const int home = missing(v, near, budget);
                if (home >= 0)
                    cell[v] = home;
                else
                    ++rows_named;
                more = true;
            }
        }
        for (unsigned v = 1; v <= n; ++v)
            if (label[v] < 0) {
                label[v] = 0;
                cell[v] = rows_named++;
            }
        find_single(near, budget);
    }

    int rows_named = 0;
    // Cells among as many pairwise conflicting ones as there are labels. Only for the order.
    std::vector<char> single;

  private:
    void name(int v, int l) {
        label[v] = l;
        cell[v] = rows_named;
    }

    void find_single(const std::vector<Lits> &near, Budget &budget) {
        single.assign(rows_named, 0);
        std::vector<std::vector<int>> links(rows_named);
        for (size_t v = 1; v < near.size(); ++v)
            for (int u : near[v])
                if (cell[v] != cell[u] && label[v] == label[u]) links[cell[v]].push_back(cell[u]);
        for (auto &l : links) {
            budget.charge(1 + 8 * l.size());
            std::sort(l.begin(), l.end());
            l.erase(std::unique(l.begin(), l.end()), l.end());
        }
        const size_t labels = size_t(*std::max_element(label.begin(), label.end())) + 1;
        std::vector<int> by(rows_named);
        std::iota(by.begin(), by.end(), 0);
        std::stable_sort(by.begin(), by.end(), [&](int a, int b) { return links[a].size() > links[b].size(); });
        for (int i : by) {
            if (single[i]) continue;
            std::vector<int> clique{i};
            for (int j : by) {
                if (clique.size() == labels) break;
                budget.charge(clique.size());
                if (std::all_of(clique.begin(), clique.end(), [&](int k) {
                        return std::binary_search(links[k].begin(), links[k].end(), j);
                    }))
                    clique.push_back(j);
            }
            if (clique.size() == labels)
                for (int j : clique) single[j] = 1;
        }
    }

    // The cell without this label that has all the neighbours, and the fewest others.
    int missing(unsigned v, const std::vector<Lits> &near, Budget &budget) {
        std::vector<char> want(rows_named + 1);
        size_t wanted = 0;
        for (int u : near[v])
            if (label[u] >= 0 && !want[cell[u]]) {
                want[cell[u]] = 1;
                ++wanted;
            }
        std::vector<std::vector<int>> links(rows_named);
        std::vector<char> has(rows_named);
        for (unsigned u = 1; u < label.size(); ++u) {
            if (label[u] < 0 || u == v) continue;
            budget.charge(1 + near[u].size());
            has[cell[u]] |= label[u] == label[v];
            if (links[cell[u]].empty())
                for (int w : near[u])
                    if (label[w] == label[u]) links[cell[u]].push_back(cell[w]);
        }
        int best = -1;
        size_t fewest = SIZE_MAX;
        for (int i = 0; i < rows_named; ++i) {
            if (has[i]) continue;
            size_t hits = 0;
            for (int j : links[i]) hits += want[j];
            if (hits == wanted && links[i].size() < fewest) {
                best = i;
                fewest = links[i].size();
            }
        }
        return best;
    }

    void orient(const Clauses &rows, Budget &budget) {
        for (const auto &c : rows)
            if (c.size() > 2)
                for (int l : c)
                    if (!sign[var_of(l)]) sign[var_of(l)] = l < 0 ? -1 : 1;
        for (bool more = true; more;) {
            more = false;
            for (const auto &c : rows) {
                budget.charge(1);
                if (c.size() != 2) continue;
                for (int i = 0; i < 2; ++i) {
                    const int a = c[i], b = c[1 - i];
                    if (!sign[var_of(a)] || sign[var_of(b)]) continue;
                    const bool cover = sign[var_of(a)] * a > 0;
                    sign[var_of(b)] = (b > 0) == cover ? 1 : -1;
                    more = true;
                }
            }
        }
        for (int &s : sign)
            if (!s) s = 1;
    }

    bool match(const Lits &from, const Lits &to, const std::vector<Lits> &near, std::vector<int> &hit,
               Budget &budget) {
        for (int z : to)
            if (label[z] >= 0) return false;
        for (int v : from)
            for (int z : near[v]) {
                budget.charge(1);
                hit[z] = hit[z] == -1 ? label[v] : -2;
            }
        std::vector<int> found;
        for (int z : to) found.push_back(hit[z]);
        for (int v : from)
            for (int z : near[v]) hit[z] = -1;
        auto sorted = found;
        std::sort(sorted.begin(), sorted.end());
        if (sorted.front() < 0 || std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
            return false;
        for (size_t j = 0; j < to.size(); ++j) name(to[j], found[j]);
        return true;
    }
};

struct NotCrowded {};

struct Choice {
    Lits forms;                                       // literals, all true or false by number
    std::vector<std::vector<std::pair<int, int>>> swaps; // variable -> literal
};

class Prover {
    const Names &names;
    Budget &budget;
    const bool narrow_first;
    std::map<std::vector<int>, std::pair<mpz_class, unsigned>> known;
    bool writing = false;

    static std::vector<int> key(const Problem &p) {
        std::vector<int> k{int(p.vars.size())};
        for (const auto &c : p.rows) {
            k.insert(k.end(), c.begin(), c.end());
            k.push_back(0);
        }
        return k;
    }

    // Labels with the same rows come next to each other, so equal problems up
    // to the names of the labels mostly become equal.
    std::vector<int> order(const Problem &p, const std::vector<int> &orig) {
        std::map<int, std::vector<std::pair<int, int>>> columns;
        std::map<int, int> uses;
        for (const auto &c : p.rows) {
            budget.charge(1 + c.size());
            for (int l : c) uses[var_of(l)] += c.size() > 2 ? 1000 : 1;
        }
        for (int v : p.vars) columns[names.label[orig[v]]].emplace_back(names.cell[orig[v]], -uses[v]);
        std::vector<std::pair<std::vector<std::pair<int, int>>, int>> sorted;
        for (auto &[l, c] : columns) {
            std::sort(c.begin(), c.end());
            sorted.emplace_back(std::move(c), l);
        }
        std::sort(sorted.begin(), sorted.end());
        std::map<int, int> rank;
        for (const auto &[c, l] : sorted) rank.emplace(l, int(rank.size()));
        std::vector<int> r = p.vars;
        budget.charge(8 * r.size());
        std::stable_sort(r.begin(), r.end(), [&](int a, int b) {
            const int x = orig[a], y = orig[b];
            return std::pair{names.cell[x], rank.at(names.label[x])} <
                   std::pair{names.cell[y], rank.at(names.label[y])};
        });
        return r;
    }

    // Swapping two labels, as a renaming of the canonical problem c; empty if c changes.
    std::vector<std::pair<int, int>> swap(const Problem &c, const std::vector<int> &orig, int a, int b) {
        std::map<int, std::pair<int, int>> pairs;
        for (int v : c.vars) {
            const int l = names.label[orig[v]];
            if (l == a) pairs[names.cell[orig[v]]].first = v;
            if (l == b) pairs[names.cell[orig[v]]].second = v;
        }
        std::vector<int> image(c.vars.size() + 1);
        std::vector<std::pair<int, int>> r;
        for (const auto &[cell, pair] : pairs) {
            const auto [x, y] = pair;
            if (!x || !y) return {};
            const int flip = names.sign[orig[x]] * names.sign[orig[y]];
            image[x] = flip * y;
            image[y] = flip * x;
            r.emplace_back(x, flip * y);
            r.emplace_back(y, flip * x);
        }
        for (const auto &row : c.rows) {
            budget.charge(1 + row.size());
            Clause moved = row;
            bool changed = false;
            for (int &l : moved)
                if (const int to = image[var_of(l)]) {
                    l = l < 0 ? -to : to;
                    changed = true;
                }
            if (!changed) continue;
            budget.charge(8);
            std::sort(moved.begin(), moved.end());
            if (!std::binary_search(c.rows.begin(), c.rows.end(), moved)) return {};
        }
        return r;
    }

    Choice choose(const Problem &c, const std::vector<int> &orig) {
        const size_t n = c.vars.size();
        std::vector<int> degree(n + 1);
        std::map<int, std::vector<int>> columns;
        std::map<int, const Clause *> covers;
        for (const auto &row : c.rows) {
            for (int l : row) ++degree[var_of(l)];
            const int cell = names.cell[orig[var_of(row[0])]];
            if (std::all_of(row.begin(), row.end(), [&](int l) {
                    return names.cell[orig[var_of(l)]] == cell && names.sign[orig[var_of(l)]] * l > 0;
                })) {
                auto &cover = covers.emplace(cell, &row).first->second;
                if (row.size() < cover->size()) cover = &row;
            }
        }
        for (int v : c.vars) {
            auto &column = columns[names.label[orig[v]]];
            column.push_back(names.cell[orig[v]]);
            column.push_back(degree[v]);
        }
        std::map<std::vector<int>, int> kinds;
        std::map<int, int> kind;
        for (const auto &[l, column] : columns)
            kind[l] = kinds.emplace(column, int(kinds.size())).first->second;

        using Score = std::array<int, 4>;
        std::pair<Score, std::vector<int>> best;
        for (size_t i = 0; i < n;) {
            const int cell = names.cell[orig[c.vars[i]]];
            std::vector<int> vars, here;
            int links = 0;
            for (; i < n && names.cell[orig[c.vars[i]]] == cell; ++i) {
                vars.push_back(c.vars[i]);
                links += degree[c.vars[i]];
            }
            // A row that needs one of only some labels keeps the labels from being
            // interchangeable, so it comes first.
            const auto cover = covers.find(cell);
            const bool narrow = narrow_first && cover != covers.end() && cover->second->size() < vars.size();
            if (narrow) {
                vars.clear();
                for (int l : *cover->second) vars.push_back(var_of(l));
            }
            for (int v : vars) here.push_back(kind[names.label[orig[v]]]);
            std::sort(here.begin(), here.end());
            int cases = names.single[cell] ? 0 : 1;
            for (size_t j = 0, k; j < here.size(); j = k) {
                for (k = j; k < here.size() && here[k] == here[j];) ++k;
                if (names.single[cell])
                    ++cases;
                else
                    cases = std::min(1 << 20, cases * int(k - j + 1));
            }
            const Score score{!narrow, cases, int(vars.size()), -links};
            if (best.second.empty() || score < best.first) best = {score, vars};
        }

        std::map<int, std::vector<int>> classes;
        for (int v : best.second) classes[kind[names.label[orig[v]]]].push_back(v);
        const auto largest = std::max_element(classes.begin(), classes.end(), [](const auto &a, const auto &b) {
            return a.second.size() < b.second.size();
        });
        Choice r;
        for (int v : largest->second) {
            if (!r.forms.empty()) {
                auto moved = swap(c, orig, names.label[orig[var_of(r.forms.back())]], names.label[orig[v]]);
                if (moved.empty()) continue;
                r.swaps.push_back(std::move(moved));
            }
            r.forms.push_back(names.sign[orig[v]] * v);
        }
        return r;
    }

    // `images` takes the variables of the choice to those of p.
    mpz_class branch(const Problem &p, const std::vector<int> &orig, const Choice &choice,
                     const std::vector<int> &images, std::string &out) {
        auto to = [&](int l) { return l < 0 ? -images[-l - 1] : images[l - 1]; };
        const size_t m = choice.forms.size();
        if (p.rows.size() == 1 && p.rows[0].size() == p.vars.size()) {
            out += "m 0\nt\n";
            Problem q{p.vars, {}};
            for (int l : p.rows[0]) q.rows.push_back({-l});
            return (mpz_class(1) << p.vars.size()) - solve(std::move(q), orig, out);
        }
        const int cell = names.cell[orig[var_of(to(choice.forms[0]))]];
        if (m == 1) {
            auto [yes, no] = split(p, to(choice.forms[0]), out);
            mpz_class r = solve(std::move(yes), orig, out, cell);
            return r + solve(std::move(no), orig, out);
        }
        if (writing) {
            out += "h ";
            word(out, m);
            for (int l : choice.forms) literal_form(out, to(l));
            for (const auto &s : choice.swaps) {
                word(out, s.size());
                for (auto [v, l] : s) {
                    word(out, to(v));
                    out += std::to_string(to(l)) + ' ';
                }
            }
            out.back() = '\n';
        }
        mpz_class total = 0, ways = 1;
        for (size_t t = 0; t <= m; ++t) {
            Problem q{p.vars, {}};
            for (size_t i = 0; i < m; ++i) q.rows.push_back({i < t ? to(choice.forms[i]) : -to(choice.forms[i])});
            q.rows.insert(q.rows.end(), p.rows.begin(), p.rows.end());
            total += ways * solve(std::move(q), orig, out, t ? cell : -1);
            ways = ways * (unsigned long)(m - t) / (unsigned long)(t + 1);
        }
        return total;
    }

    // Cells that conflict pairwise and have fewer labels than cells, if a search
    // that adds the cell with the fewest new labels finds some.
    std::vector<int> crowded(const Problem &c, const std::vector<int> &orig) {
        std::map<int, uint64_t> labels;
        std::map<std::pair<int, int>, uint64_t> conflicts;
        for (const auto &row : c.rows) {
            budget.charge(1 + row.size());
            const int v = orig[var_of(row[0])], cell = names.cell[v];
            uint64_t mask = 0;
            bool cover = true;
            for (int l : row) {
                const int u = orig[var_of(l)];
                if (names.label[u] >= 64) return {};
                mask |= uint64_t(1) << names.label[u];
                cover &= names.cell[u] == cell && names.sign[u] * l > 0;
            }
            if (cover) {
                auto &old = labels.emplace(cell, mask).first->second;
                if (std::popcount(mask) < std::popcount(old)) old = mask;
            } else if (row.size() == 2 && std::popcount(mask) == 1) {
                const int other = names.cell[orig[var_of(row[1])]];
                if (names.sign[v] * row[0] < 0 && names.sign[orig[var_of(row[1])]] * row[1] < 0)
                    conflicts[std::minmax(cell, other)] |= mask;
            }
        }
        const size_t n = labels.size();
        std::vector<std::pair<int, uint64_t>> cells(labels.begin(), labels.end());
        std::vector<std::vector<unsigned>> near(n);
        std::map<int, unsigned> index;
        for (unsigned i = 0; i < n; ++i) index.emplace(cells[i].first, i);
        for (const auto &[pair, mask] : conflicts) {
            const auto a = index.find(pair.first), b = index.find(pair.second);
            if (a == index.end() || b == index.end()) continue;
            if (cells[a->second].second & cells[b->second].second & ~mask) continue;
            near[a->second].push_back(b->second);
            near[b->second].push_back(a->second);
        }
        std::vector<unsigned> seen(n);
        for (unsigned start = 0; start < n; ++start) {
            std::vector<unsigned> clique{start};
            uint64_t all = cells[start].second;
            for (unsigned i : near[start]) seen[i] = 1;
            for (;;) {
                if (size_t(std::popcount(all)) < clique.size()) {
                    std::vector<int> r;
                    for (unsigned i : clique) r.push_back(cells[i].first);
                    std::sort(r.begin(), r.end());
                    return r;
                }
                budget.charge(1 + near[start].size());
                int best = -1, fewest = 65;
                for (unsigned i : near[start])
                    if (seen[i] == clique.size() && std::popcount(all | cells[i].second) < fewest) {
                        best = int(i);
                        fewest = std::popcount(all | cells[i].second);
                    }
                if (best < 0) break;
                all |= cells[best].second;
                clique.push_back(unsigned(best));
                for (unsigned i : near[best])
                    if (seen[i] + 1 == clique.size()) ++seen[i];
            }
            for (unsigned i : near[start]) seen[i] = 0;
        }
        return {};
    }

    mpz_class count(const Problem &p, const std::vector<int> &orig, const Problem &c, const std::vector<int> &inner,
                    const std::vector<int> &images, std::string &out) {
        const auto cells = crowded(c, inner);
        if (!cells.empty()) {
            Problem few{p.vars, {}};
            std::string line;
            for (size_t i = 0; i < p.rows.size(); ++i)
                if (std::all_of(p.rows[i].begin(), p.rows[i].end(), [&](int l) {
                        return std::binary_search(cells.begin(), cells.end(), names.cell[orig[var_of(l)]]);
                    })) {
                    few.rows.push_back(p.rows[i]);
                    word(line, i);
                }
            if (few.rows.size() < p.rows.size()) {
                out += "n ";
                word(out, few.rows.size());
                out += line;
                out.back() = '\n';
                const auto zero = solve(std::move(few), orig, out);
                if (zero != 0) throw NotCrowded{};
                return zero;
            }
        }
        return branch(p, orig, choose(c, inner), images, out);
    }

    mpz_class connected(const Problem &p, const std::vector<int> &orig, std::string &out) {
        const auto images = order(p, orig);
        const Problem c = Lemmas::canonical(p, images);
        const auto k = key(c);
        budget.charge(k.size() * 4);
        std::vector<int> inner(images.size() + 1);
        for (size_t i = 0; i < images.size(); ++i) inner[i + 1] = orig[images[i]];
        std::vector<int> same(images.size());
        std::iota(same.begin(), same.end(), 1);
        const auto it = known.find(k);
        if (!writing) {
            if (it != known.end()) {
                ++it->second.second;
                return it->second.first;
            }
            out.clear();
            auto z = count(c, inner, c, inner, same, out);
            known.emplace(k, std::pair{z, 1u});
            return z;
        }
        if (it == known.end() || it->second.second < 2) return count(p, orig, c, inner, images, out);
        const auto *e = lemmas.find(c);
        if (!e) {
            std::string tree;
            const auto z = count(c, inner, c, inner, same, tree);
            e = &lemmas.add(c, z, tree);
        }
        Lemmas::use(*e, images, out);
        return e->count;
    }

    // The checker compares renamed constraints with their repeated literals, so
    // clauses with some are replaced. Returns the lines for it.
    static std::string tidy(const Formula &f, Clauses &rows) {
        std::string adds, keep, drops;
        size_t next = f.clauses.size();
        for (size_t i = 0; i < f.clauses.size(); ++i) {
            Clause c = f.clauses[i];
            std::sort(c.begin(), c.end());
            c.erase(std::unique(c.begin(), c.end()), c.end());
            const bool always = std::any_of(c.begin(), c.end(), [&](int l) {
                return l > 0 && std::binary_search(c.begin(), c.end(), -l);
            });
            if (!always && c.size() == f.clauses[i].size()) {
                word(keep, i + 1);
                rows.push_back(f.clauses[i]);
                continue;
            }
            if (!always) {
                if (c.size() > 16) throw OutOfBudget{};
                word(adds += "a ", c.size());
                for (int l : c) literal_form(adds, l);
                for (int l : c) word(adds, var_of(l));
                adds += "0 " + std::to_string(i + 1) + " 0\n";
                word(keep, ++next);
                rows.push_back(c);
            }
            word(drops += "d ", i + 1);
            drops += std::to_string(always ? 0 : next) + "\n";
        }
        return "count 1\n" + adds + "k " + keep + "0\n" + drops;
    }

    bool refuted(Problem p, int lit, const std::vector<int> &orig) {
        std::string ignored;
        p.rows.insert(p.rows.begin(), Clause{lit});
        return !propagate(p, ignored, budget) || !crowded(p, orig).empty();
    }

    // Variables of cells that have a label already, and by the proposed names no second one.
    Lits spare(const Problem &p, const std::vector<int> &orig, int follow) {
        std::vector<char> open(names.single.begin(), names.single.end());
        if (follow >= 0) open[follow] = 1;
        budget.charge(open.size() / 8);
        for (const auto &row : p.rows) {
            budget.charge(1 + row.size());
            const int cell = names.cell[orig[var_of(row[0])]];
            if (!open[cell]) continue;
            if (std::all_of(row.begin(), row.end(), [&](int l) {
                    return names.cell[orig[var_of(l)]] == cell && names.sign[orig[var_of(l)]] * l > 0;
                }))
                open[cell] = 0;
        }
        Lits r;
        for (int v : p.vars)
            if (open[names.cell[orig[v]]]) r.push_back(v);
        return r;
    }

    mpz_class solve(Problem p, const std::vector<int> &orig, std::string &out, int follow = -1) {
        budget.charge(1 + 4 * p.rows.size() + p.vars.size());
        if (!propagate(p, out, budget)) {
            out += "f\n";
            return 0;
        }
        {
            Lits more = spare(p, orig, follow);
            // Without a solution there is nothing to settle.
            if (!more.empty() && !crowded(p, orig).empty()) more.clear();
            for (int v : more) {
                const int lit = names.sign[orig[v]] * v;
                if (!std::binary_search(p.vars.begin(), p.vars.end(), v) || !refuted(p, lit, orig)) continue;
                auto [yes, no] = split(p, lit, out);
                if (solve(std::move(yes), orig, out) != 0) throw NotCrowded{};
                p = std::move(no);
                if (!propagate(p, out, budget)) {
                    out += "f\n";
                    return 0;
                }
            }
        }
        unsigned free = 0;
        const auto parts = components(p, free, budget);
        if (parts.size() == 1 && !free) return connected(parts[0], orig, out);
        mpz_class r = mpz_class(1) << free;
        for (const auto &q : parts) {
            part(q, out);
            r *= connected(q, orig, out);
        }
        out += "t\n";
        return r;
    }

  public:
    Lemmas lemmas;

    Prover(const Names &n, Budget &b, bool narrow) : names(n), budget(b), narrow_first(narrow) {}

    CountProof run(const Formula &f) {
        Problem p{std::vector<int>(f.n), {}};
        const std::string head = tidy(f, p.rows);
        std::iota(p.vars.begin(), p.vars.end(), 1);
        std::vector<int> orig(f.n + 1);
        std::iota(orig.begin(), orig.end(), 0);
        std::string tree;
        solve(p, orig, tree);
        writing = true;
        tree.clear();
        const auto count = solve(p, orig, tree);
        return {count, head + lemmas.text() + tree};
    }
    size_t states() const { return known.size(); }
};
} // namespace

std::optional<CountProof> prove_relations(const Formula &formula, Budget &budget, std::string &detail) {
    detail = "no label system";
    try {
        const Names names(formula.n, formula.clauses, budget);
        // Neither order is good for all inputs.
        for (const bool narrow : {true, false}) {
            Prover prover(names, budget, narrow);
            const auto quota = narrow ? budget.remaining() / 2 : budget.remaining();
            try {
                auto r = budget.limited(quota, [&](Budget &) { return prover.run(formula); });
                detail = "label rows=" + std::to_string(names.rows_named) +
                         " states=" + std::to_string(prover.states()) +
                         " lemmas=" + std::to_string(prover.lemmas.size());
                return r;
            } catch (const OutOfBudget &) {
                if (!narrow) throw;
            }
        }
    } catch (const OutOfBudget &) {
        detail = "label rows, work limit";
    } catch (const NotCrowded &) {
        detail = "label rows, conflicting rows with too few labels are not refuted";
    }
    return {};
}

} // namespace GanakInt::relations
