// SPDX-License-Identifier: MIT

// Finds the one-hot domains, or the graph if it is a coloring, and writes the count proof (rules `D` and `K`). The proof
// only names the domains: lean/Certify/Domains.lean and Color.lean do the search again. Declines all other CNFs.

#include "domains_proof.hpp"

#include "../count_proof/problem.hpp"
#include "count.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>

namespace GanakInt::finite_domain {
namespace {

using circuit::Budget;
using circuit::Clause;
using count_proof::Problem;
// An order of the vertices that gives few states: colorings, up to renamed colors, of the colored
// vertices that still have uncolored neighbors.
class ColoringOrder {
public:
    ColoringOrder(const std::vector<std::vector<size_t>> &graph, size_t colors, Budget &work)
        : near(graph), n(graph.size()), edge(n, std::vector<char>(n)), log_colors(std::log(double(colors))),
          log_differ(std::log(1 - 1 / double(colors))), q(colors), budget(work) {
        for (size_t v = 0; v < n; ++v)
            for (size_t w : near[v]) edge[v][w] = 1;
    }

    std::vector<size_t> best() {
        std::vector<std::pair<double, std::vector<size_t>>> starts;
        for (size_t v = 0; v < std::min<size_t>(n, 64); ++v) {
            auto order = greedy(v);
            const double c = cost(order);
            starts.emplace_back(c, std::move(order));
        }
        std::sort(starts.begin(), starts.end());
        starts.resize(std::min<size_t>(starts.size(), 3));
        for (auto &[c, order] : starts) improve(c, order);
        return std::min_element(starts.begin(), starts.end())->second;
    }

private:
    const std::vector<std::vector<size_t>> &near;
    size_t n;
    std::vector<std::vector<char>> edge;
    double log_colors, log_differ;
    size_t q;
    Budget &budget;

    // About the number of states, summed over the steps.
    double cost(const std::vector<size_t> &order) {
        std::vector<size_t> left(n), open;
        for (size_t v = 0; v < n; ++v) left[v] = near[v].size();
        double total = 0;
        long edges = 0; // between open vertices
        const auto degree = [&](size_t v) {
            long d = 0;
            for (size_t w : open) d += edge[v][w];
            budget.charge(1 + open.size() / 8);
            return d;
        };
        for (size_t v : order) {
            edges += degree(v);
            open.push_back(v);
            for (size_t w : near[v]) --left[w];
            for (size_t i = 0; i < open.size();) {
                if (left[open[i]]) {
                    ++i;
                    continue;
                }
                edges -= degree(open[i]);
                open.erase(open.begin() + ptrdiff_t(i));
            }
            const double log_states = double(open.size()) * log_colors + double(edges) * log_differ -
                                      std::lgamma(double(std::min(q, open.size())) + 1);
            total += 1 + std::exp(std::max(0.0, log_states));
        }
        return total;
    }

    void improve(double &c, std::vector<size_t> &order) {
        for (bool changed = n <= 100; changed;) {
            changed = false;
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j < n; ++j) {
                    if (i == j) continue;
                    auto now = order;
                    const size_t v = now[i];
                    now.erase(now.begin() + ptrdiff_t(i));
                    now.insert(now.begin() + ptrdiff_t(j), v);
                    const double d = cost(now);
                    if (d >= c * (1 - 1e-9)) continue;
                    c = d;
                    order = std::move(now);
                    changed = true;
                }
        }
    }

    std::vector<size_t> greedy(size_t start) {
        std::vector<char> placed(n);
        std::vector<size_t> left(n), order; // left: uncolored neighbors
        for (size_t v = 0; v < n; ++v) left[v] = near[v].size();
        while (order.size() < n) {
            size_t next = n;
            std::pair<long, long> best_rate;
            for (size_t v = 0; v < n; ++v) {
                if (placed[v]) continue;
                long closes = 0, colored = 0;
                for (size_t w : near[v])
                    if (placed[w]) {
                        ++colored;
                        closes += left[w] == 1;
                    }
                budget.charge(1 + near[v].size());
                const std::pair<long, long> rate{(left[v] ? 1 : 0) - closes, -colored};
                if (order.empty() ? v == start : next == n || rate < best_rate) {
                    next = v;
                    best_rate = rate;
                }
            }
            placed[next] = 1;
            order.push_back(next);
            for (size_t w : near[next]) --left[w];
        }
        return order;
    }
};

// Whether the domains are the vertices of a graph, and their i-th values the i-th color. Then `near` is the graph.
bool is_coloring(const std::vector<const Clause *> &domains, const std::set<std::pair<int, int>> &pairs,
                 const std::vector<int> &domain, std::vector<std::vector<size_t>> &near) {
    std::vector<size_t> place(domain.size());
    for (const Clause *d : domains) {
        if (d->size() != domains[0]->size()) return false;
        for (size_t i = 0; i < d->size(); ++i) place[(*d)[i]] = i;
    }
    std::map<std::pair<int, int>, size_t> edges;
    for (const auto &[a, b] : pairs) {
        if (domain[a] == domain[b]) continue;
        if (place[a] != place[b]) return false;
        ++edges[std::minmax({domain[a] - 1, domain[b] - 1})];
    }
    near.assign(domains.size(), {});
    for (const auto &[e, count] : edges) {
        if (count != domains[0]->size()) return false;
        near[e.first].push_back(size_t(e.second));
        near[e.second].push_back(size_t(e.first));
    }
    return domains[0]->size() > 2;
}

// Line `K` or `D`: the clauses without negations. All others must be "not both" of two variables. The
// checker does the search, here only the shape is checked.
bool name_domains(const Problem &p, size_t n, std::string &out, Budget &budget) {
    std::vector<int> domain(n + 1);
    std::vector<const Clause *> domains;
    std::set<std::pair<int, int>> pairs;
    std::vector<size_t> rows;
    for (size_t i = 0; i < p.rows.size(); ++i) {
        const Clause &c = p.rows[i];
        budget.charge(4 + c.size());
        if (c.size() == 2 && c[0] < 0 && c[1] < 0 && c[0] != c[1]) {
            pairs.insert(std::minmax({-c[0], -c[1]}));
            continue;
        }
        if (std::any_of(domains.begin(), domains.end(), [&](const Clause *d) { return *d == c; })) continue;
        domains.push_back(&c);
        for (int l : c) {
            if (l < 0 || domain[l]) return false;
            domain[l] = int(domains.size());
        }
        rows.push_back(i);
    }
    if (std::any_of(p.vars.begin(), p.vars.end(), [&](int v) { return !domain[v]; })) return false;
    for (const Clause *d : domains)
        for (int a : *d)
            for (int b : *d)
                if (a < b && !pairs.contains({a, b})) return false;
    std::vector<std::vector<size_t>> near;
    const bool coloring = is_coloring(domains, pairs, domain, near);
    out += coloring ? "K " : "D ";
    count_proof::word(out, rows.size());
    if (coloring)
        for (size_t v : ColoringOrder(near, domains[0]->size(), budget).best()) count_proof::word(out, rows[v]);
    else
        for (size_t i : rows) count_proof::word(out, i);
    out.back() = '\n';
    return true;
}

// Numbers in binary, two or three variables each, become one variable per value, true if the number has
// it: definitions (line `A`), every row in terms of the new variables (`w`), then the bits go away (`u`).
class Words {
public:
    Words(Problem &problem, std::string &text, int first, Budget &work) : p(problem), out(text), next(first), budget(work) {}

    bool convert() {
        if (!find()) return false;
        std::vector<Clause> old = p.rows;
        for (size_t i = 0; i < old.size(); ++i) ids.push_back(i);
        define();
        for (Word &w : words) one_value(w);
        for (size_t i = 0; i < old.size(); ++i) {
            Clause c;
            std::vector<size_t> help;
            for (size_t w : touched[i]) {
                const Word &word = words[w];
                unsigned value = 0;
                for (int l : old[i])
                    for (size_t j = 0; j < word.bits.size(); ++j)
                        if (l == -word.bits[j]) value |= 1u << j;
                c.push_back(-(word.first + int(value)));
                help.insert(help.end(), word.defs[value].begin(), word.defs[value].end());
            }
            replace({i}, help, {c});
        }
        for (const Word &w : words) remove_bits(w);
        p.vars.clear();
        for (const Word &w : words)
            for (unsigned v = 0; v < 1u << w.bits.size(); ++v) p.vars.push_back(w.first + int(v));
        return true;
    }

private:
    struct Word {
        std::vector<int> bits;
        int first = 0;                         // the variable for value 0
        std::vector<std::vector<size_t>> defs; // ids of the rows that define each value, the long one first
        std::vector<size_t> one;               // and of those that say that there is exactly one value
    };
    Problem &p;
    std::string &out;
    int next;
    Budget &budget;
    std::vector<Word> words;
    std::vector<std::vector<size_t>> touched; // words of each row
    std::vector<size_t> ids;                  // of p.rows, which move
    size_t new_id = size_t(1) << 32;

    // The bits of a number are in the same rows.
    bool find() {
        std::map<int, std::vector<size_t>> in;
        for (size_t i = 0; i < p.rows.size(); ++i) {
            budget.charge(1 + p.rows[i].size());
            for (int l : p.rows[i]) in[std::abs(l)].push_back(i);
        }
        std::map<std::vector<size_t>, std::vector<int>> together;
        for (const auto &[v, rows] : in) together[rows].push_back(v);
        touched.resize(p.rows.size());
        for (const auto &[rows, bits] : together) {
            if (bits.size() < 2 || bits.size() > 3) return false;
            for (size_t i : rows) touched[i].push_back(words.size());
            words.push_back({bits, next, {}, {}});
            next += 1 << bits.size();
        }
        for (size_t i = 0; i < p.rows.size(); ++i) {
            size_t literals = 0;
            for (size_t w : touched[i]) literals += words[w].bits.size();
            if (touched[i].size() > 2 || literals != p.rows[i].size()) return false;
        }
        return true;
    }

    static int literal(const Word &w, unsigned value, size_t j) { return value >> j & 1 ? w.bits[j] : -w.bits[j]; }

    std::vector<size_t> add(const std::vector<Clause> &rows) {
        std::vector<size_t> now(rows.size());
        std::iota(now.begin(), now.end(), new_id);
        new_id += rows.size();
        p.rows.insert(p.rows.begin(), rows.begin(), rows.end());
        ids.insert(ids.begin(), now.begin(), now.end());
        budget.charge(p.rows.size());
        return now;
    }

    void define() {
        size_t count = 0;
        std::string text;
        std::vector<Clause> front;
        for (Word &w : words)
            for (unsigned value = 0; value < 1u << w.bits.size(); ++value) {
                const int x = w.first + int(value);
                ++count;
                count_proof::word(text, size_t(x));
                count_proof::word(text, w.bits.size());
                std::vector<Clause> rows{{x}};
                for (size_t j = 0; j < w.bits.size(); ++j) {
                    const int l = literal(w, value, j);
                    count_proof::literal_form(text, l);
                    rows[0].push_back(-l);
                    rows.push_back({-x, l});
                }
                w.defs.push_back(add(rows));
            }
        out += "A ";
        count_proof::word(out, count);
        out += text;
        out.back() = '\n';
    }

    void write_places(const std::vector<size_t> &which) {
        std::vector<size_t> at;
        for (size_t i = 0; i < ids.size(); ++i)
            if (std::find(which.begin(), which.end(), ids[i]) != which.end()) at.push_back(i);
        budget.charge(ids.size());
        count_proof::word(out, at.size());
        for (size_t i : at) count_proof::word(out, i);
    }

    void take_out(const std::vector<size_t> &which) {
        size_t to = 0;
        for (size_t i = 0; i < ids.size(); ++i) {
            if (std::find(which.begin(), which.end(), ids[i]) != which.end()) continue;
            if (to != i) {
                ids[to] = ids[i];
                p.rows[to] = std::move(p.rows[i]);
            }
            ++to;
        }
        ids.resize(to);
        p.rows.resize(to);
    }

    std::vector<size_t> replace(const std::vector<size_t> &old, const std::vector<size_t> &help, const std::vector<Clause> &rows) {
        out += "w ";
        write_places(old);
        take_out(old);
        write_places(help);
        count_proof::word(out, rows.size());
        for (const Clause &c : rows) {
            count_proof::word(out, c.size());
            for (int l : c) count_proof::literal_form(out, l);
        }
        out.back() = '\n';
        return add(rows);
    }

    void one_value(Word &w) {
        const int n = 1 << w.bits.size();
        std::vector<Clause> rows{{}};
        std::vector<size_t> help;
        for (int v = 0; v < n; ++v) {
            rows[0].push_back(w.first + v);
            for (int u = 0; u < v; ++u) rows.push_back({-(w.first + u), -(w.first + v)});
            help.insert(help.end(), w.defs[v].begin(), w.defs[v].end());
        }
        w.one = replace({}, help, rows);
    }

    void remove_bits(const Word &w) {
        for (size_t j = 0; j < w.bits.size(); ++j) {
            std::vector<size_t> gone, help = w.one;
            for (const auto &def : w.defs) {
                if (!j) gone.push_back(def[0]);
                gone.push_back(def[1 + j]);
                if (!j) help.insert(help.end(), def.begin() + 2, def.end());
            }
            take_out(gone);
            out += "u ";
            count_proof::word(out, size_t(w.bits[j]));
            write_places(help);
            out += "0\n";
        }
    }
};

// The tree of p. False if a part has another shape.
bool write_tree(Problem p, size_t n, std::string &out, Budget &budget, bool binary) {
    if (!count_proof::propagate(p, out, budget)) {
        out += "f\n";
        return true;
    }
    unsigned free = 0;
    for (Problem &part : count_proof::components(p, free, budget)) {
        count_proof::part(part, out);
        if (name_domains(part, n, out, budget)) continue;
        if (!binary) return false;
        Words words(part, out, int(n) + 1, budget);
        if (!words.convert()) return false;
        const size_t largest = size_t(part.vars.back());
        if (!write_tree(std::move(part), largest, out, budget, false)) return false;
    }
    out += "t\n";
    return true;
}

} // namespace

void write_one_hot(unsigned n, const circuit::Clauses &rows, std::string &out) {
    // Match the checker's one-word label masks. Keep original row numbers
    // and signs, including when variables have been permuted or negated.
    if (!n || !within_limits(n, rows)) return;
    std::vector<size_t> domains;
    std::vector<int> literal(n + 1);
    std::vector<unsigned> owner(n + 1), index(n + 1);
    for (size_t i = 0; i < rows.size(); ++i) {
        const auto &row = rows[i];
        if (row.size() == 2) continue;
        if (row.size() < 3 || row.size() > 32 || domains.size() == 64) return;
        domains.push_back(i);
        for (unsigned j = 0; j < row.size(); ++j) {
            const unsigned v = std::abs(row[j]);
            if (!v || v > n || literal[v]) return;
            literal[v] = row[j];
            owner[v] = unsigned(domains.size());
            index[v] = j;
        }
    }
    if (std::find(literal.begin() + 1, literal.end(), 0) != literal.end()) return;
    std::vector<uint32_t> excluded(n + 1);
    for (const auto &row : rows) {
        if (row.size() != 2) continue;
        const unsigned u = std::abs(row[0]), v = std::abs(row[1]);
        if (!u || !v || u > n || v > n || u == v ||
            row[0] != -literal[u] || row[1] != -literal[v]) return;
        if (owner[u] == owner[v]) {
            excluded[u] |= uint32_t{1} << index[v];
            excluded[v] |= uint32_t{1} << index[u];
        }
    }
    for (unsigned v = 1; v <= n; ++v) {
        const auto size = rows[domains[owner[v] - 1]].size();
        if ((excluded[v] | (uint32_t{1} << index[v])) != (uint64_t{1} << size) - 1) return;
    }
    std::string text = "count 2\nDW " + std::to_string(domains.size());
    for (size_t i : domains) text += " " + std::to_string(i);
    out = text + '\n';
}

std::optional<circuit::CountProof> prove_domains(const circuit::Formula &f, Budget &budget, std::string &detail) {
    detail = "not domains";
    Problem p;
    p.vars.resize(f.n);
    std::iota(p.vars.begin(), p.vars.end(), 1);
    p.rows = f.clauses;
    budget.charge(f.n + f.clauses.size());
    circuit::CountProof proof{1, count_proof::keep_all(f.clauses.size())};
    if (!write_tree(std::move(p), f.n, proof.text, budget, true)) return {};
    const auto count = finite_domain::count_cnf(unsigned(f.n), f.clauses, budget, detail);
    if (!count) return {};
    proof.count = *count;
    return proof;
}

} // namespace GanakInt::finite_domain
