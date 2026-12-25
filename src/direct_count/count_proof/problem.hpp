// SPDX-License-Identifier: MIT

// The checker's view of a problem of clauses, and the proof lines that change it (spec-count-proof.md). Shared by the
// provers. Rows are named by their index, so every function here has to keep the order that the checker has.

#pragma once
#include "../circuit/formula.hpp"

#include <algorithm>
#include <map>
#include <numeric>
#include <string>

namespace GanakInt::count_proof {

using circuit::Budget;
using circuit::Clause;

template <class Row> struct ProblemOf {
    std::vector<int> vars; // ascending
    std::vector<Row> rows;
    bool operator==(const ProblemOf &) const = default;
};
using Problem = ProblemOf<Clause>;

void word(std::string &out, uint64_t x);
void literal_form(std::string &out, int lit);

// What LemmasOf needs of a type of rows. For circuit::Disjunction it is in circuit/form_proof.hpp.
void write_row(std::string &out, const Clause &c);
void rename_row(Clause &c, const std::map<int, int> &to);
void append_key(std::vector<int> &key, const Clause &c);

// Eliminates units until there is none (line `U`, if there is one). False if a row became
// empty: the caller has to write `f`, and p is not changed.
bool propagate(Problem &p, std::string &out, Budget &budget);

// Line `s`: write the tree of the first problem, then of the second.
std::pair<Problem, Problem> split(const Problem &p, int lit, std::string &out);

// The parts that share no variable, those with the smallest variable first. `free` is the
// number of variables in no row. Writes nothing.
std::vector<Problem> components(const Problem &p, unsigned &free, Budget &budget);

// Line `p` for one part: its tree follows, then the tree of the rest. After the last
// part the rest has no rows and is `t`, also if no variable is left.
void part(const Problem &component, std::string &out);

// Counted problems, each over 1..n. To count p: rename it with canonical(), look it up,
// otherwise count the renamed problem, add() it, and in both cases use() it on p.
template <class Row> class LemmasOf {
public:
    using Problem = ProblemOf<Row>;
    struct Entry {
        size_t index;
        mpz_class count;
    };
    // `order` has the variables of p; the i-th becomes i. Rows are sorted, repetitions dropped.
    static Problem canonical(const Problem &p, const std::vector<int> &order) {
        std::map<int, int> to;
        for (int v : order) to.emplace(v, int(to.size()) + 1);
        Problem r;
        r.vars.resize(order.size());
        std::iota(r.vars.begin(), r.vars.end(), 1);
        for (Row row : p.rows) {
            rename_row(row, to);
            sort_unique(row);
            r.rows.push_back(std::move(row));
        }
        sort_unique(r.rows);
        return r;
    }
    static std::vector<int> key(const Problem &canonical) {
        std::vector<int> k{int(canonical.vars.size())};
        for (const Row &row : canonical.rows) append_key(k, row);
        return k;
    }
    const Entry *find(const Problem &canonical) const {
        const auto it = entries.find(key(canonical));
        return it == entries.end() ? nullptr : &it->second;
    }
    const Entry &add(const Problem &canonical, const mpz_class &count, const std::string &tree) {
        lines += "l ";
        word(lines, canonical.vars.size());
        word(lines, canonical.rows.size());
        for (const Row &row : canonical.rows) write_row(lines, row);
        lines.back() = '\n';
        lines += tree;
        return entries.emplace(key(canonical), Entry{entries.size(), count}).first->second;
    }
    // Variable i of the lemma becomes images[i - 1].
    static void use(const Entry &e, const std::vector<int> &images, std::string &out) {
        out += "c ";
        word(out, e.index);
        for (int l : images) out += std::to_string(l) + ' ';
        out += "0\n";
    }
    const std::string &text() const { return lines; }
    size_t size() const { return entries.size(); }

private:
    template <class T> static void sort_unique(std::vector<T> &v) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
    }
    std::map<std::vector<int>, Entry> entries;
    std::string lines;
};
using Lemmas = LemmasOf<Clause>;

// `count 1` and a `k` line that keeps all clauses.
std::string keep_all(size_t clauses);

} // namespace GanakInt::count_proof
