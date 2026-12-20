// SPDX-License-Identifier: MIT
// Model counting for parity equations with few other clauses.
//
// A complete parity family is the set of 2^(k-1) clauses over k variables
// that forbid exactly the assignments of one parity. It is equivalent to
// one equation over GF(2). Gaussian elimination gives 2^(n - rank) solutions
// of these equations, or none. Every other clause is a disjunction of
// literals, and each literal is an affine form in the free coordinates of
// the solution space. The count of the clauses over that space follows
// from elimination, decomposition into independent parts, inclusion and
// exclusion over a few clauses, and case splits on an affine form.
#include "methods.hpp"
#include "affine_forms.hpp"
#include "affine_recovery.hpp"

#include <algorithm>
#include <iterator>
#include <limits>
#include <map>

namespace GanakInt::circuit {
namespace {

using Variables = std::vector<int>; // ascending, without repetitions

struct Contradiction {};
struct Decline {};

// Debit the parent immediately, including unsuccessful trials. When a
// larger residual is admitted, cap search separately from extraction.
struct SearchBudget {
    Budget &parent;
    uint64_t left = std::numeric_limits<uint64_t>::max();

    void charge(uint64_t units = 1) {
        if (units > left)
            throw Decline{};
        parent.charge(units);
        left -= units;
    }
};

// Equations "form = 0" in echelon form. The row of pivot v has v as its
// highest variable. Rows are only added and later removed in reverse
// order, so a search branch undoes its equations by truncating the trail.
class Basis {
    std::vector<Form> row;
    std::vector<int> trail;
    size_t entries = 0;
    SearchBudget &budget;

    void eliminate(Form &f, const Form &pivot_row) {
        budget.charge(f.vars.size() + pivot_row.vars.size());
        Variables sum;
        std::set_symmetric_difference(f.vars.begin(), f.vars.end(), pivot_row.vars.begin(),
                                      pivot_row.vars.end(), std::back_inserter(sum));
        f.vars.swap(sum);
        f.constant ^= pivot_row.constant;
    }

public:
    Basis(unsigned n, SearchBudget &b) : row(n + 1), budget(b) {}

    size_t rank() const { return trail.size(); }

    // The same function of the free (non-pivot) variables.
    Form reduce(Form f) {
        Variables free;
        while (!f.vars.empty()) {
            const int v = f.vars.back();
            if (row[v].vars.empty()) {
                free.push_back(v);
                f.vars.pop_back();
            } else
                eliminate(f, row[v]);
        }
        f.vars.assign(free.rbegin(), free.rend());
        return f;
    }
    // Adds "f = 0". Returns whether the rank grew.
    bool add(Form f) {
        while (!f.vars.empty() && !row[f.vars.back()].vars.empty())
            eliminate(f, row[f.vars.back()]);
        if (f.vars.empty()) {
            if (f.constant)
                throw Contradiction{};
            return false;
        }
        entries += f.vars.size();
        if (entries > 4000000)
            throw Decline{};
        trail.push_back(f.vars.back());
        row[f.vars.back()] = std::move(f);
        return true;
    }
    void undo(size_t rank) {
        for (; trail.size() > rank; trail.pop_back()) {
            entries -= row[trail.back()].vars.size();
            row[trail.back()] = {};
        }
    }
};

class Counter {
    Basis basis;
    SearchBudget &budget;
    // Bounds the recursion, which holds a copy of the residual per level,
    // and the search, beyond which the remainder is not few clauses.
    static constexpr unsigned max_depth = 4096;
    static constexpr uint64_t max_nodes = 100000;
    // Substituting a dense system can make the side clauses much wider.
    // Count slots in all retained search levels, including the copy in the
    // form-frequency map. Enforce the bound while building each residual.
    static constexpr size_t max_slots = 16000000;
    size_t live_slots = 0;

public:
    uint64_t nodes = 0;
    Counter(unsigned n, SearchBudget &b) : basis(n, b), budget(b) {}
    Basis &equations() { return basis; }

    // Models of the disjunctions within the current solution space, which
    // has the given number of free coordinates.
    mpz_class count(const std::vector<Disjunction> &in, unsigned dimensions, unsigned depth) {
        const size_t rank = basis.rank();
        const size_t saved_slots = live_slots;
        mpz_class result;
        try {
            result = visit(in, dimensions, depth);
        } catch (const Contradiction &) {
            result = 0;
        }
        basis.undo(rank);
        live_slots = saved_slots;
        return result;
    }

private:
    // Rewrites a disjunction over free coordinates. Returns false if it is
    // satisfied by every point: a form reduces to the constant 1, or two
    // forms are complementary.
    bool restrict(const Disjunction &in, Disjunction &out, size_t &slots) {
        for (const Form &f : in) {
            Form r = basis.reduce(f);
            if (r.vars.empty()) {
                if (r.constant)
                    return false;
                continue;
            }
            slots += 32 + 3 * r.vars.size();
            if (slots > max_slots)
                throw Decline{};
            out.push_back(std::move(r));
        }
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        for (size_t j = 1; j < out.size(); ++j)
            if (out[j - 1].vars == out[j].vars)
                return false;
        return true;
    }

    // Unit disjunctions become equations, repeatedly.
    std::vector<Disjunction> propagate(const std::vector<Disjunction> &in, unsigned &dimensions) {
        std::vector<Disjunction> current = in;
        for (bool added = true; added;) {
            added = false;
            std::vector<Disjunction> next;
            size_t slots = live_slots;
            for (const auto &d : current) {
                budget.charge(d.size() + 1);
                Disjunction r;
                if (!restrict(d, r, slots))
                    continue;
                if (r.empty())
                    throw Contradiction{};
                if (r.size() == 1) {
                    r[0].constant = !r[0].constant;
                    if (basis.add(std::move(r[0]))) {
                        --dimensions;
                        added = true;
                    }
                } else
                    next.push_back(std::move(r));
            }
            current.swap(next);
            if (!added)
                live_slots = slots;
        }
        return current;
    }

    mpz_class visit(const std::vector<Disjunction> &in, unsigned dimensions, unsigned depth) {
        if (depth > max_depth || ++nodes > max_nodes)
            throw Decline{};
        auto residual = propagate(in, dimensions);
        if (residual.empty())
            return mpz_class(1) << dimensions;

        // Disjunctions over disjoint sets of free coordinates are independent.
        std::map<int, int> parent;
        auto root = [&](int v) {
            while (parent.at(v) != v)
                v = parent[v] = parent.at(parent.at(v));
            return v;
        };
        for (const auto &d : residual) {
            const int first = d.front().vars.front();
            parent.emplace(first, first);
            for (const auto &f : d)
                for (int v : f.vars) {
                    budget.charge();
                    parent.emplace(v, v);
                    parent[root(v)] = root(first);
                }
        }
        std::map<int, std::vector<Disjunction>> parts;
        for (auto &d : residual)
            parts[root(d.front().vars.front())].push_back(std::move(d));
        if (parts.size() > 1) {
            std::map<int, unsigned> sizes;
            for (const auto &[v, p] : parent)
                ++sizes[root(v)];
            mpz_class result = mpz_class(1) << (dimensions - parent.size());
            for (const auto &[id, part] : parts) {
                result *= count(part, sizes.at(id), depth + 1);
                if (result == 0)
                    break;
            }
            return result;
        }
        residual = std::move(parts.begin()->second);

        // Few disjunctions: the models of the others minus those where the
        // last one fails, which is an affine subspace.
        constexpr size_t inclusion_exclusion = 14;
        if (residual.size() <= inclusion_exclusion) {
            const Disjunction last = std::move(residual.back());
            residual.pop_back();
            mpz_class all = count(residual, dimensions, depth + 1);
            if (all == 0)
                return 0;
            const size_t rank = basis.rank();
            unsigned fixed = 0;
            try {
                for (const Form &f : last)
                    fixed += basis.add(f);
            } catch (const Contradiction &) {
                basis.undo(rank);
                return all;
            }
            mpz_class failing = count(residual, dimensions - fixed, depth + 1);
            basis.undo(rank);
            return all - failing;
        }

        // Otherwise split on the most frequent form, weighting short
        // disjunctions higher. Each value removes one dimension.
        std::map<Variables, size_t> frequency;
        // Residual disjunctions are nonempty (propagation leaves none empty).
        const Variables *best = &residual.front().front().vars;
        size_t score = 0;
        for (const auto &d : residual)
            for (const auto &f : d) {
                const size_t s = frequency[f.vars] += 1 + 32 / d.size();
                if (s > score) {
                    score = s;
                    best = &f.vars;
                }
            }
        const Variables split = *best;
        mpz_class total = 0;
        for (bool value : {false, true}) {
            const size_t rank = basis.rank();
            basis.add({split, value});
            total += count(residual, dimensions - 1, depth + 1);
            basis.undo(rank);
        }
        return total;
    }
};

} // namespace

std::optional<mpz_class> count_affine_forms(unsigned n, const std::vector<Form> &equations,
                                            const std::vector<Disjunction> &clauses,
                                            Budget &budget) {
    SearchBudget work{budget};
    Counter counter(n, work);
    try {
        for (const Form &f : equations)
            counter.equations().add(f);
        return counter.count(clauses, n - unsigned(counter.equations().rank()), 0);
    } catch (const Contradiction &) {
        return mpz_class(0);
    } catch (const Decline &) {
        return {};
    }
}

std::optional<mpz_class> count_affine(const Formula &formula, Budget &budget,
                                      std::string &detail) {
    auto recovered = affine_recovery::recover(formula, budget);
    if (recovered.inconsistent) {
        detail = "inconsistent affine table";
        return mpz_class(0);
    }
    const size_t equations = recovered.equations.size();
    const size_t others = recovered.residual.size();
    detail = "parity equations " + std::to_string(equations);
    const auto summary = " other clauses " + std::to_string(others) +
                         " hulls " + std::to_string(recovered.hulls) +
                         " shortened " + std::to_string(recovered.shortened);

    // Keep the original route for a small residual. For larger residuals
    // try only a bounded search when equations account for a substantial
    // part of the formula. Leave the remaining allowance for other methods.
    const bool extended = others > 64;
    if (!equations || others > 1024 || (extended && 4 * equations < others)) {
        detail += summary;
        return {};
    }
    size_t literals = 0;
    for (const auto &cl : recovered.residual)
        literals += cl.size();
    if (literals > (extended ? 16384u : 250000u)) {
        detail += summary;
        return {};
    }

    SearchBudget work{budget};
    if (extended)
        work.left = 4000000;
    try {
        work.charge(formula.n + equations + literals);
        Counter counter(formula.n, work);
        for (auto &eq : recovered.equations)
            counter.equations().add(std::move(eq));
        const auto rank = unsigned(counter.equations().rank());
        detail += " rank " + std::to_string(rank) + summary;
        std::vector<Disjunction> residual;
        for (const auto &clause : recovered.residual) {
            auto &d = residual.emplace_back();
            d.reserve(clause.size());
            for (int l : clause)
                d.push_back({{var_of(l)}, l < 0});
        }
        auto result = counter.count(residual, formula.n - rank, 0);
        detail += " nodes " + std::to_string(counter.nodes);
        return result;
    } catch (const Contradiction &) {
        detail += " inconsistent";
        return mpz_class(0);
    } catch (const Decline &) {
        return {};
    }
}

} // namespace GanakInt::circuit
