// SPDX-License-Identifier: MIT

// Finds rows that exclude each other by their labels, and writes the lines that replace or merge them.

#include "pigeonholes.hpp"
#include "../circuit/binary_clauses.hpp"

#include <algorithm>
#include <set>
#include <unordered_set>
#include <utility>

namespace GanakInt::finite_domain {

using circuit::pair_key;
using count_proof::literal_form;
using count_proof::word;

Pigeonholes::Pigeonholes(const circuit::Formula &f, Budget &work) : budget(work), label(f.n + 1), cell(f.n + 1) {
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

void Pigeonholes::merge(Problem &p, std::string &out) {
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

size_t Pigeonholes::apply(Problem &p, std::string &out) {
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

bool Pigeonholes::exactly_one(const Clause &row) {
    budget.charge(row.size() * row.size());
    for (size_t i = 0; i < row.size(); ++i)
        for (size_t j = 0; j < i; ++j)
            if (!pairs.count(pair_key(row[i], row[j]))) return false;
    return true;
}

size_t Pigeonholes::width(const IDs &of) const {
    IDs all;
    for (int r : of)
        for (const auto &[l, lit] : by_label[r]) all.push_back(l);
    std::sort(all.begin(), all.end());
    return size_t(std::unique(all.begin(), all.end()) - all.begin());
}

void Pigeonholes::read(const Problem &p) {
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

void Pigeonholes::finish(size_t count, const std::string &text, std::string &out) {
    out += "x ";
    word(out, count);
    out += text;
    out.back() = '\n';
}

void Pigeonholes::write(const Problem &p, const Set &s, size_t last, bool full, std::string &out, Clauses &front) {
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

Clause Pigeonholes::in_column(const Set &s, int name) const {
    Clause c;
    for (size_t k = s.rows.size(); k--;) {
        const auto it = by_label[s.rows[k]].find(name);
        if (it != by_label[s.rows[k]].end()) c.push_back(it->second);
    }
    return c;
}

bool Pigeonholes::join(Problem &p, const Clauses &front, const std::vector<size_t> &at, size_t total, std::string &out) {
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

} // namespace GanakInt::finite_domain
