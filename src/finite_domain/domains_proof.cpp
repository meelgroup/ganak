// SPDX-License-Identifier: MIT
#include "domains_proof.hpp"

#include "../count_proof/problem.hpp"
#include "count.hpp"

#include <algorithm>
#include <numeric>
#include <set>

namespace GanakInt::finite_domain {
namespace {

using circuit::Budget;
using circuit::Clause;
using count_proof::Problem;
// Line `D`: the clauses without negations. All others must be "not both" of two variables. The
// checker does the search, here only the shape is checked.
bool name_domains(const Problem &p, size_t n, std::string &out, Budget &budget) {
    std::vector<int> domain(n + 1);
    std::vector<const Clause *> domains;
    std::set<std::pair<int, int>> pairs;
    std::string list;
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
        count_proof::word(list, i);
    }
    if (std::any_of(p.vars.begin(), p.vars.end(), [&](int v) { return !domain[v]; })) return false;
    for (const Clause *d : domains)
        for (int a : *d)
            for (int b : *d)
                if (a < b && !pairs.contains({a, b})) return false;
    out += "D ";
    count_proof::word(out, domains.size());
    out += list;
    out.back() = '\n';
    return true;
}

} // namespace

std::optional<circuit::CountProof> prove_domains(const circuit::Formula &f, Budget &budget, std::string &detail) {
    detail = "not one-hot domains";
    Problem p;
    p.vars.resize(f.n);
    std::iota(p.vars.begin(), p.vars.end(), 1);
    p.rows = f.clauses;
    budget.charge(f.n + f.clauses.size());
    circuit::CountProof proof{1, count_proof::keep_all(f.clauses.size())};
    if (!count_proof::propagate(p, proof.text, budget)) return {};
    unsigned free = 0;
    for (const Problem &part : count_proof::components(p, free, budget)) {
        count_proof::part(part, proof.text);
        if (!name_domains(part, f.n, proof.text, budget)) return {};
    }
    proof.text += "t\n";
    const auto count = finite_domain::count_cnf(unsigned(f.n), f.clauses, budget, detail);
    if (!count) return {};
    proof.count = *count;
    return proof;
}

} // namespace GanakInt::finite_domain
