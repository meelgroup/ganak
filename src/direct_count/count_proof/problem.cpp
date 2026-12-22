// SPDX-License-Identifier: MIT

// Changes to a problem of clauses together with their proof lines: setting literals, splitting into parts, and lemmas
// that are used again with renamed variables. Shared by the provers.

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
    std::vector<int> &table;
    const std::vector<int> &used;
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
    budget.charge(p.rows.size() + p.vars.size());
    bool unit = false;
    size_t total = 0;
    for (const Clause &c : p.rows) {
        if (c.empty())
            return false;
        unit |= c.size() == 1;
        total += c.size();
    }
    if (!unit)
        return true;
    budget.charge(2 * total);
    out += "U\n";

    const std::vector<int> vars = p.vars;
    auto &place = scratch(p); // variable -> 1 + its index in vars
    const Reset reset{place, vars};
    for (size_t k = 0; k < vars.size(); ++k)
        place[vars[k]] = int(k) + 1;
    auto index = [&](int l) { return size_t(place[var_of(l)] - 1); };
    auto code = [&](int l) { return 2 * index(l) + (l < 0); };

    // The checker normalizes every constraint, not only the changed ones.
    std::vector<Clause> rows(p.rows.size());
    std::vector<char> gone(rows.size());
    std::vector<size_t> last(2 * vars.size()); // literal -> 1 + the last row with it
    std::vector<size_t> begin(2 * vars.size() + 1);
    for (size_t i = 0; i < rows.size(); ++i) {
        for (int l : p.rows[i]) {
            const size_t k = code(l);
            if (last[k] == i + 1)
                continue;
            last[k] = i + 1;
            gone[i] |= last[k ^ 1] == i + 1;
            rows[i].push_back(l);
            ++begin[k];
        }
    }
    std::partial_sum(begin.begin(), begin.end(), begin.begin());
    std::vector<size_t> where(begin.back());
    std::vector<size_t> left(rows.size()); // literals that are not in the done part of the trail
    std::vector<int> value(vars.size()), trail;
    auto assign = [&](int l) {
        int &v = value[index(l)];
        if (!v)
            trail.push_back(v = l);
    };
    for (size_t i = 0; i < rows.size(); ++i) {
        left[i] = rows[i].size();
        for (int l : rows[i])
            where[--begin[code(l)]] = i;
        if (left[i] == 1)
            assign(rows[i][0]);
    }
    for (size_t t = 0; t < trail.size(); ++t) {
        const size_t yes = code(trail[t]), no = yes ^ 1;
        for (size_t j = begin[yes]; j < begin[yes + 1]; ++j)
            gone[where[j]] = 1;
        for (size_t j = begin[no]; j < begin[no + 1]; ++j) {
            const size_t i = where[j];
            if (gone[i])
                continue;
            if (--left[i] == 0)
                return false;
            if (left[i] == 1)
                for (int l : rows[i])
                    assign(l); // at most one has no value yet
        }
    }

    std::erase_if(p.vars, [&](int v) { return value[index(v)] != 0; });
    p.rows.clear();
    for (size_t i = 0; i < rows.size(); ++i) {
        if (gone[i])
            continue;
        std::erase_if(rows[i], [&](int l) { return value[index(l)] != 0; });
        p.rows.push_back(std::move(rows[i]));
    }
    return true;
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
