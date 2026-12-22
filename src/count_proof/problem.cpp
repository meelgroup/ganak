// SPDX-License-Identifier: MIT
#include "problem.hpp"

#include <algorithm>
#include <numeric>

namespace GanakInt::count_proof {

using circuit::var_of;

namespace {
// Indexed by variable and all 0 between calls: a map costs too much here, and clearing
// it for every small problem too.
std::vector<int> &scratch(const Problem &p) {
    thread_local std::vector<int> table;
    if (!p.vars.empty() && table.size() <= size_t(p.vars.back()))
        table.resize(size_t(p.vars.back()) + 1);
    return table;
}
// Also when the budget runs out.
struct Reset {
    std::vector<int> &table, &used;
    ~Reset() { for (int v : used) table[v] = 0; }
};
} // namespace

void word(std::string &out, uint64_t x) {
    out += std::to_string(x);
    out += ' ';
}

void literal_form(std::string &out, int lit) {
    out += lit < 0 ? "1 " : "0 ";
    word(out, var_of(lit));
    out += "0 ";
}

bool propagate(Problem &p, std::string &out, Budget &budget) {
    auto &value = scratch(p); // variable -> its true literal
    std::vector<int> set;
    const Reset reset{value, set};
    for (;;) {
        for (int v : set) value[v] = 0;
        set.clear();
        std::vector<char> used(p.rows.size());
        std::string line;
        for (size_t i = 0; i < p.rows.size(); ++i) {
            const Clause &c = p.rows[i];
            if (c.empty())
                return false;
            if (c.size() == 1 && !value[var_of(c[0])]) {
                value[var_of(c[0])] = c[0];
                set.push_back(var_of(c[0]));
                used[i] = 1;
                word(line, var_of(c[0]));
                word(line, i);
            }
        }
        budget.charge(p.rows.size() + p.vars.size());
        if (set.empty())
            return true;
        out += "E " + line + "0\n";
        std::erase_if(p.vars, [&](int v) { return value[v] != 0; });
        std::vector<Clause> rows;
        bool empty = false;
        for (size_t i = 0; i < p.rows.size(); ++i) {
            if (used[i])
                continue;
            budget.charge(p.rows[i].size());
            Clause c;
            bool sat = false;
            // The checker normalizes every constraint, not only the changed ones.
            for (int l : p.rows[i]) {
                if (const int known = value[var_of(l)]) {
                    if (known == l) {
                        sat = true;
                        break;
                    }
                } else if (std::find(c.begin(), c.end(), -l) != c.end()) {
                    sat = true;
                    break;
                } else if (std::find(c.begin(), c.end(), l) == c.end())
                    c.push_back(l);
            }
            if (sat)
                continue;
            empty |= c.empty();
            rows.push_back(std::move(c));
        }
        p.rows = std::move(rows);
        if (empty)
            return false;
    }
}

std::pair<Problem, Problem> split(const Problem &p, int lit, std::string &out) {
    out += "s ";
    literal_form(out, lit);
    out.back() = '\n';
    std::pair<Problem, Problem> r{p, p};
    r.first.rows.insert(r.first.rows.begin(), Clause{lit});
    r.second.rows.insert(r.second.rows.begin(), Clause{-lit});
    return r;
}

std::vector<Problem> components(const Problem &p, unsigned &free, Budget &budget) {
    auto &parent = scratch(p);
    std::vector<int> used;
    const Reset reset{parent, used};
    auto root = [&](int v) {
        while (parent[v] != v)
            v = parent[v] = parent[parent[v]];
        return v;
    };
    for (const Clause &c : p.rows) {
        budget.charge(c.size());
        for (int l : c) {
            for (int v : {var_of(l), var_of(c[0])})
                if (!parent[v]) {
                    parent[v] = v;
                    used.push_back(v);
                }
            const int a = root(var_of(l)), b = root(var_of(c[0]));
            parent[std::max(a, b)] = std::min(a, b);
        }
    }
    free = unsigned(p.vars.size() - used.size());
    std::map<int, Problem> parts;
    for (int v : p.vars)
        if (size_t(v) < parent.size() && parent[v])
            parts[root(v)].vars.push_back(v);
    for (const Clause &c : p.rows)
        parts.at(root(var_of(c.at(0)))).rows.push_back(c);
    std::vector<Problem> r;
    for (auto &[v, part] : parts)
        r.push_back(std::move(part));
    return r;
}

void part(const Problem &component, std::string &out) {
    out += "p ";
    for (int v : component.vars)
        word(out, v);
    out += "0\n";
}

Problem Lemmas::canonical(const Problem &p, const std::vector<int> &order) {
    std::map<int, int> to;
    for (int v : order)
        to.emplace(v, int(to.size()) + 1);
    Problem r;
    r.vars.resize(order.size());
    std::iota(r.vars.begin(), r.vars.end(), 1);
    for (Clause c : p.rows) {
        for (int &l : c)
            l = l < 0 ? -to.at(-l) : to.at(l);
        std::sort(c.begin(), c.end());
        c.erase(std::unique(c.begin(), c.end()), c.end());
        r.rows.push_back(std::move(c));
    }
    std::sort(r.rows.begin(), r.rows.end());
    r.rows.erase(std::unique(r.rows.begin(), r.rows.end()), r.rows.end());
    return r;
}

std::vector<int> Lemmas::key(const Problem &p) {
    std::vector<int> k{int(p.vars.size())};
    for (const Clause &c : p.rows) {
        k.insert(k.end(), c.begin(), c.end());
        k.push_back(0);
    }
    return k;
}

const Lemmas::Entry *Lemmas::find(const Problem &p) const {
    const auto it = entries.find(key(p));
    return it == entries.end() ? nullptr : &it->second;
}

const Lemmas::Entry &Lemmas::add(const Problem &p, const mpz_class &count, const std::string &tree) {
    lines += "l ";
    word(lines, p.vars.size());
    word(lines, p.rows.size());
    for (const Clause &c : p.rows) {
        word(lines, c.size());
        for (int l : c)
            literal_form(lines, l);
    }
    lines.back() = '\n';
    lines += tree;
    return entries.emplace(key(p), Entry{entries.size(), count}).first->second;
}

void Lemmas::use(const Entry &e, const std::vector<int> &images, std::string &out) {
    out += "c ";
    word(out, e.index);
    for (int l : images)
        out += std::to_string(l) + ' ';
    out += "0\n";
}

std::string keep_all(size_t clauses) {
    std::string r = "count 1\nk ";
    for (size_t i = 1; i <= clauses; ++i)
        word(r, i);
    return r + "0\n";
}

} // namespace GanakInt::count_proof
