// SPDX-License-Identifier: MIT
// The checker's view of a problem that has only clauses, and the proof lines that change it (spec-count-proof.md).
// Shared by the provers. Rows are named by their index, so every function here has to keep the order
// that the checker has.
#pragma once
#include "../circuit/formula.hpp"

#include <map>
#include <string>

namespace GanakInt::count_proof {

using circuit::Budget;
using circuit::Clause;

struct Problem {
    std::vector<int> vars; // ascending
    std::vector<Clause> rows;
    bool operator==(const Problem &) const = default;
};

void word(std::string &out, uint64_t x);
void literal_form(std::string &out, int lit);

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
class Lemmas {
public:
    struct Entry {
        size_t index;
        mpz_class count;
    };
    // `order` has the variables of p; the i-th becomes i. Rows are sorted, repetitions dropped.
    static Problem canonical(const Problem &p, const std::vector<int> &order);
    const Entry *find(const Problem &canonical) const;
    const Entry &add(const Problem &canonical, const mpz_class &count, const std::string &tree);
    // Variable i of the lemma becomes images[i - 1].
    static void use(const Entry &e, const std::vector<int> &images, std::string &out);
    const std::string &text() const { return lines; }
    size_t size() const { return entries.size(); }
    static std::vector<int> key(const Problem &canonical);

private:
    std::map<std::vector<int>, Entry> entries;
    std::string lines;
};

// `count 1` and a `k` line that keeps all clauses.
std::string keep_all(size_t clauses);

} // namespace GanakInt::count_proof
