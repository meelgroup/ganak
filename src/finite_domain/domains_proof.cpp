// SPDX-License-Identifier: MIT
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
// An order of the vertices in which few colored ones have uncolored neighbors at any time.
std::vector<size_t> narrow_order(const std::vector<std::vector<size_t>> &near, Budget &budget) {
    const size_t n = near.size();
    std::vector<size_t> best;
    double best_cost = 0;
    for (size_t start = 0; start < std::min<size_t>(n, 64); ++start) {
        std::vector<char> placed(n);
        std::vector<size_t> left(n), order; // left: uncolored neighbors
        for (size_t v = 0; v < n; ++v) left[v] = near[v].size();
        size_t open = 0;
        double cost = 0;
        while (order.size() < n) {
            budget.charge(n);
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
                budget.charge(near[v].size());
                const std::pair<long, long> rate{(left[v] ? 1 : 0) - closes, -colored};
                if (order.empty() ? v == start : next == n || rate < best_rate) {
                    next = v;
                    best_rate = rate;
                }
            }
            placed[next] = 1;
            order.push_back(next);
            open += left[next] > 0;
            for (size_t w : near[next]) open -= !--left[w] && placed[w];
            cost += std::pow(3.0, double(open));
        }
        if (best.empty() || cost < best_cost) {
            best = std::move(order);
            best_cost = cost;
        }
    }
    return best;
}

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
        for (size_t v : narrow_order(near, budget)) count_proof::word(out, rows[v]);
    else
        for (size_t i : rows) count_proof::word(out, i);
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
