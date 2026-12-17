// SPDX-License-Identifier: MIT
#include "quadratic.hpp"
#include "affine_forms.hpp"
#include "disjoint_sets.hpp"

#include <algorithm>
#include <bit>
#include <iterator>
#include <map>
#include <set>
#include <type_traits>
#include <utility>

namespace GanakInt::circuit {
namespace {

// Bound materialized monomials, expanded clauses and rank-factor products.
// Unsupported structure and exhausted limits always decline.
constexpr size_t max_lift_work = 750000, max_rank_work = 1500000;
// A signed signal index costs less than a materialized affine form.
constexpr size_t max_indicator_work = 4000000;
constexpr size_t max_affine_volume = 12000;

struct Decline {};
void require(bool ok) {
    if (!ok)
        throw Decline{};
}

using Pair = std::pair<int, int>;
// Zero represents 1, all other indices are variables. Keep i <= j,
// replacing x*x by x. A polynomial is a set of monomials with coefficient 1.
struct Poly {
    std::set<Pair> terms;
    void flip(int i = 0, int j = 0) {
        if (i > j)
            std::swap(i, j);
        if (i == j)
            i = 0;
        if (!terms.emplace(i, j).second)
            terms.erase({i, j});
    }
    void add(const Poly &p) {
        for (auto [i, j] : p.terms)
            flip(i, j);
    }
    bool affine() const { return terms.empty() || !terms.rbegin()->first; }
};

using Test = std::vector<Poly>;
struct System {
    Test eq;
    std::vector<Test> residual;
};

// Compute the degree-at-most-two polynomial of each available signal.
// Unavailable signals stay in the circuit until expanding a constraint
// through their gates. This also handles wide OR trees without ever
// writing the product of all their input polynomials.
struct Lift {
    const Circuit &c;
    Budget &budget;
    std::vector<std::optional<Poly>> val;
    std::map<Clause, std::set<Clause>> groups;
    size_t work = 0;
    Lift(const Circuit &g, Budget &b) : c(g), budget(b), val(c.gate_of.size()) {}
    void charge(size_t steps = 1) {
        require((work += steps) <= max_lift_work);
        budget.charge(steps);
    }
    Poly literal(int l) const {
        auto p = *val[var_of(l)];
        if (l < 0)
            p.flip();
        return p;
    }

    // A two-level AND circuit with complementary pairs of leaves
    // implements XOR or its negation.
    bool xor_pair(const Gate &g, Poly &p) {
        if (g.literals.size() != 2)
            return false;
        int a = g.literals[0], b = g.literals[1];
        int i = c.gate_of[var_of(a)], j = c.gate_of[var_of(b)];
        if (i < 0 || j < 0)
            return false;
        const Gate &u = c.gates[i], &v = c.gates[j];
        if (!u.is_and || !v.is_and || u.literals.size() != 2 || v.literals.size() != 2 ||
            (a < 0) == u.negated || (b < 0) == v.negated)
            return false;
        int x = u.literals[0], y = u.literals[1];
        if (std::find(v.literals.begin(), v.literals.end(), -x) == v.literals.end() ||
            std::find(v.literals.begin(), v.literals.end(), -y) == v.literals.end() ||
            !val[var_of(x)] || !val[var_of(y)])
            return false;
        charge(1 + val[var_of(x)]->terms.size() + val[var_of(y)]->terms.size());
        p = literal(x);
        p.add(literal(y));
        return true;
    }

    void run_gates() {
        for (int v : c.leaves)
            val[v].emplace().flip(0, v);
        for (const auto &g : c.gates) {
            charge(1 + g.inputs.size() + (g.is_and ? 0 : (1u << g.inputs.size())));
            Poly p;
            if (g.is_and) {
                if (!xor_pair(g, p)) {
                    if (g.literals.size() != 2)
                        continue;
                    int x = g.literals[0], y = g.literals[1];
                    auto &s = val[var_of(x)], &t = val[var_of(y)];
                    if (!s || !t || !s->affine() || !t->affine())
                        continue;
                    charge((s->terms.size() + 1) * (t->terms.size() + 1));
                    auto a = literal(x), b = literal(y);
                    for (auto i : a.terms)
                        for (auto j : b.terms)
                            p.flip(i.second, j.second);
                }
                if (g.negated)
                    p.flip();
            } else {
                if (!g.is_parity() ||
                    std::any_of(g.inputs.begin(), g.inputs.end(), [&](int x) { return !val[x]; }))
                    continue;
                if (table_bit(g.table, 0))
                    p.flip();
                for (int x : g.inputs) {
                    charge(val[x]->terms.size());
                    p.add(*val[x]);
                }
            }
            val[g.output] = std::move(p);
        }
    }

    // A table literal can fail on an affine space. Enumerate the parity
    // equations valid on its failing rows, preferring short equations.
    // Once their rank proves equality of the two cardinalities, their
    // violations replace the literal in the disjunction.
    bool affine_failure(const Gate &g, bool negative, Clause &line) {
        const unsigned n = g.inputs.size(), limit = 1u << n;
        std::vector<unsigned> rows;
        for (unsigned j = 0; j < limit; ++j)
            if (table_bit(g.table, j) == negative)
                rows.push_back(j);
        if (!std::has_single_bit(rows.size()))
            return false;
        unsigned rank = 0;
        std::vector<unsigned> pivots(n);
        Clause add;
        for (unsigned width = 1; width <= n; ++width)
            for (unsigned mask = 1; mask < limit; ++mask) {
                if (std::popcount(mask) != int(width))
                    continue;
                charge(rows.size() + 1);
                int rhs = std::popcount(mask & rows.front()) & 1;
                if (std::any_of(rows.begin(), rows.end(),
                                [&](unsigned r) { return (std::popcount(mask & r) & 1) != rhs; }))
                    continue;
                unsigned q = mask;
                while (q && pivots[std::countr_zero(q)])
                    q ^= pivots[std::countr_zero(q)];
                if (!q)
                    continue;
                if (width == 1) {
                    int x = g.inputs[std::countr_zero(mask)];
                    add.push_back(rhs ? -x : x);
                } else {
                    Poly p;
                    bool ok = true;
                    for (unsigned j = 0; j < n; ++j)
                        if (mask & (1u << j)) {
                            const auto &v = val[g.inputs[j]];
                            if (!v) {
                                ok = false;
                                break;
                            }
                            charge(v->terms.size());
                            p.add(*v);
                        }
                    if (!ok)
                        continue;
                    if (rhs)
                        p.flip();
                    add.push_back(int(val.size()));
                    val.emplace_back(std::move(p));
                }
                pivots[std::countr_zero(q)] = q;
                ++rank;
                if (rows.size() == (1u << (n - rank))) {
                    line.insert(line.end(), add.begin(), add.end());
                    return true;
                }
            }
        return false;
    }

    // Distribute positive ANDs and substitute negative ANDs. A table
    // literal that cannot be compressed contributes one clause for each
    // failing row. Group results by scope to recover full parity families.
    void expand(Clause line, unsigned depth = 0) {
        require(depth < 512);
        Clause done;
        while (!line.empty()) {
            charge();
            int l = line.back();
            line.pop_back();
            int v = var_of(l);
            if (val[v]) {
                done.push_back(l);
                continue;
            }
            auto &g = c.gates[c.gate_of[v]];
            if (!g.is_and) {
                if (affine_failure(g, l < 0, line))
                    continue;
                line.insert(line.end(), done.begin(), done.end());
                size_t base = line.size();
                for (unsigned i = 0; i < (1u << g.inputs.size()); ++i)
                    if (table_bit(g.table, i) == (l < 0)) {
                        charge(base + g.inputs.size());
                        line.resize(base);
                        for (unsigned j = 0; j < g.inputs.size(); ++j)
                            line.push_back((i >> j) & 1 ? -g.inputs[j] : g.inputs[j]);
                        expand(line, depth + 1);
                    }
                return;
            }
            charge(g.literals.size());
            if ((l < 0) != g.negated) {
                for (int x : g.literals)
                    line.push_back(-x);
            } else {
                line.insert(line.end(), done.begin(), done.end());
                line.push_back(0);
                for (int x : g.literals) {
                    charge(line.size());
                    line.back() = x;
                    expand(line, depth + 1);
                }
                return;
            }
        }
        std::sort(done.begin(), done.end(), [](int a, int b) { return var_of(a) < var_of(b); });
        Clause vars, sign;
        for (int x : done) {
            if (!vars.empty() && vars.back() == var_of(x)) {
                if (sign.back() != (x < 0))
                    return;
                continue;
            }
            vars.push_back(var_of(x));
            sign.push_back(x < 0);
        }
        groups[vars].insert(sign);
        require(groups.size() <= 4096);
    }

    // Preserve products inside recovered parity equations. In other
    // clauses, split products of affine signals into affine literals.
    void emit(System &r, const Clause &xs, unsigned i, Test &t) {
        while (i < xs.size()) {
            int l = xs[i++], v = var_of(l);
            const Poly &p = *val[v];
            charge(1 + p.terms.size());
            if (!p.affine() && unsigned(v) < c.gate_of.size()) {
                const Gate &g = c.gates[c.gate_of[v]];
                if (g.is_and && g.inputs.size() == 2 && val[g.inputs[0]] &&
                    val[g.inputs[0]]->affine() && val[g.inputs[1]] && val[g.inputs[1]]->affine()) {
                    if ((l < 0) != g.negated) {
                        for (int x : g.literals) {
                            charge(1 + val[var_of(x)]->terms.size());
                            t.push_back(literal(-x));
                        }
                        continue;
                    }
                    // (a AND b) OR rest
                    require(xs.size() <= 256);
                    for (int x : g.literals) {
                        for (auto &q : t)
                            charge(1 + q.terms.size());
                        charge(1 + val[var_of(x)]->terms.size());
                        Test next = t;
                        next.push_back(literal(x));
                        emit(r, xs, i, next);
                    }
                    return;
                }
            }
            t.push_back(literal(l));
        }
        charge(1 + t.size());
        r.residual.push_back(std::move(t));
        require(r.residual.size() <= 384);
    }

    System run() {
        for (unsigned j : c.constraints)
            expand(c.formula->clauses[j]);
        System r;
        for (auto &[vars, signs] : groups) {
            for (int bit = 0; bit < 2; ++bit) {
                int n = 0;
                auto parity = [](const Clause &sign) {
                    int p = 0;
                    for (int a : sign)
                        p ^= a;
                    return p;
                };
                for (auto &s : signs)
                    if (parity(s) == bit)
                        ++n;
                if (!n)
                    continue;
                if (!vars.empty() && vars.size() <= 30 && n == (1 << (vars.size() - 1))) {
                    auto &p = r.eq.emplace_back();
                    if (!bit)
                        p.flip();
                    for (int v : vars) {
                        charge(1 + val[v]->terms.size());
                        p.add(*val[v]);
                    }
                } else
                    for (auto &s : signs)
                        if (parity(s) == bit) {
                            Test t;
                            Clause xs;
                            for (unsigned j = 0; j < s.size(); ++j)
                                xs.push_back(s[j] ? -vars[j] : vars[j]);
                            emit(r, xs, 0, t);
                        }
            }
        }
        return r;
    }
};

using Intersection = std::vector<Form>;
template <class T> using IndicatorSum = std::map<std::vector<T>, mpz_class>;
using Expression = IndicatorSum<Form>;

// Solve a conjunction of bilinear equations plus affine side conditions.
// The graph of quadratic terms is bipartite, with parts X and Y. Fixing
// Y makes the equations A(Y) X = b(Y) linear. Independent blocks share
// only Y, so their counts multiply before summing over Y.
struct RankCounter {
    const Circuit &c;
    Budget &budget;
    std::vector<int> side;
    unsigned nx = 0, ny = 0, branches = 0, calls = 0;
    std::vector<Disjunction> guards;
    std::vector<const Poly *> equations;
    std::vector<const Test *> exclude;
    size_t work = 0, max_work;
    RankCounter(const Circuit &g, Budget &b, size_t limit = max_rank_work)
        : c(g), budget(b), side(c.gate_of.size()), max_work(limit) {}
    void charge(size_t steps = 1) {
        require((work += steps) <= max_work);
        budget.charge(steps);
    }
    void partition(const System &r) {
        std::vector<std::vector<int>> adj(side.size());
        auto visit = [&](const Poly &p) {
            charge(1 + p.terms.size());
            for (auto [i, j] : p.terms)
                if (i) {
                    adj[i].push_back(j);
                    adj[j].push_back(i);
                }
        };
        for (auto &p : r.eq)
            visit(p);
        for (auto &t : r.residual)
            for (auto &p : t)
                visit(p);
        for (int v : c.leaves)
            if (!side[v]) {
                std::vector<int> queue{v};
                side[v] = 1;
                int balance = 0;
                for (size_t k = 0; k < queue.size(); ++k) {
                    int i = queue[k];
                    balance += side[i];
                    charge(1 + adj[i].size());
                    for (int j : adj[i]) {
                        if (!side[j]) {
                            side[j] = -side[i];
                            queue.push_back(j);
                        }
                        require(side[i] * side[j] < 0);
                    }
                }
                // Negative indices are eliminated X, positive ones kept Y.
                for (int i : queue)
                    side[i] = queue.size() > 1 && side[i] * (balance < 0 ? -1 : 1) > 0 ? -int(++nx)
                                                                                       : int(++ny);
            }
        require(nx > 0);
        for (const auto &p : r.eq)
            equations.push_back(&p);
        for (const auto &t : r.residual) {
            bool touch = false;
            for (const auto &p : t)
                for (auto [i, j] : p.terms)
                    if (i || side[j] < 0)
                        touch = true;
            if (touch)
                exclude.push_back(&t);
            else {
                auto &d = guards.emplace_back();
                for (const auto &p : t) {
                    auto &f = d.emplace_back();
                    for (auto [i, j] : p.terms) {
                        if (j)
                            f.vars.push_back(side[j]);
                        else
                            f.constant = true;
                    }
                    std::sort(f.vars.begin(), f.vars.end());
                }
            }
        }
        require(exclude.size() <= 128 && guards.size() <= 256);
    }

    static Form make(const std::set<int> &s) {
        Form f;
        for (int v : s)
            if (v)
                f.vars.push_back(v);
            else
                f.constant = true;
        return f;
    }

    // A block row is sum_j X_j * coeff[j](Y) + coeff[0](Y) = 0.
    using Row = std::map<int, std::set<int>>;
    static void flip(std::set<int> &s, int k) {
        if (!s.insert(k).second)
            s.erase(k);
    }
    static void canonical(Intersection &a) {
        std::sort(a.begin(), a.end());
        a.erase(std::unique(a.begin(), a.end()), a.end());
    }

    // For every subset S of a block's rows let P_S mean the rows'
    // coefficients sum to zero. Consistency requires P_S => sum b_S=0.
    // If consistent, the number of such subsets is 2^(m-rank A).
    // Store this number as a sum of indicators of affine intersections.
    Expression factor(const std::vector<Row> &rows, std::set<Disjunction> &consistency) {
        require(rows.size() <= 12);
        Expression out;
        Row sum;
        for (unsigned t = 0; t < (1u << rows.size()); ++t) {
            // Gray traversal changes one row.
            if (t)
                for (auto &[v, a] : rows[std::countr_zero(t)]) {
                    charge(1 + a.size());
                    for (int j : a)
                        flip(sum[v], j);
                }
            Intersection vanishing;
            bool impossible = false;
            for (auto &[v, a] : sum)
                if (v && !a.empty()) {
                    charge(1 + a.size());
                    if (*a.rbegin() == 0) {
                        impossible = true;
                        break;
                    }
                    vanishing.push_back(make(a));
                }
            if (impossible)
                continue;
            canonical(vanishing);
            if (!sum[0].empty()) {
                auto test = vanishing;
                auto offset = make(sum[0]);
                offset.constant = !offset.constant;
                if (offset.constant || !offset.vars.empty())
                    test.push_back(std::move(offset));
                canonical(test);
                consistency.insert(std::move(test));
                require(consistency.size() <= 256);
            }
            ++out[std::move(vanishing)];
        }
        return out;
    }

    // Multiplication intersects two sets of affine conditions. Repeated
    // conditions are idempotent and equal intersections collect weights.
    template <class T>
    IndicatorSum<T> multiply(const IndicatorSum<T> &lhs, const IndicatorSum<T> &rhs) {
        IndicatorSum<T> out;
        for (const auto &[a, u] : lhs)
            for (const auto &[b, v] : rhs) {
                charge(1 + a.size() + b.size());
                if constexpr (std::is_same_v<T, Form>) {
                    for (const auto &f : a)
                        charge(f.vars.size());
                    for (const auto &f : b)
                        charge(f.vars.size());
                }
                std::vector<T> merged;
                std::set_union(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(merged));
                out[std::move(merged)] += u * v;
                require(out.size() <= 2048);
            }
        return out;
    }

    // Above an affine frontier, signed ANDs and disjunctions form a
    // Boolean expression over tests of affine forms. Use signal IDs as
    // compact references until the final sum. A conjunction multiplies
    // indicators, and negation replaces an indicator P by 1 - P.
    mpz_class affine_cones(const Lift &lift) {
        using Sum = IndicatorSum<int>;
        const Sum one{{{}, 1}};
        std::vector<Sum> products(side.size());
        for (int v : c.leaves)
            side[v] = int(++ny);
        auto complement = [](Sum p) {
            for (auto &[term, w] : p)
                w = -w;
            if (++p[{}] == 0)
                p.erase(Clause{});
            return p;
        };
        auto signal = [&](int l) -> Sum {
            int v = var_of(l);
            const auto &p = lift.val[v];
            if (p && p->affine())
                return {{{l}, 1}};
            const auto &g = c.gates[c.gate_of[v]];
            require(g.is_and);
            const auto &a = products[v];
            for (const auto &entry : a)
                charge(1 + entry.first.size());
            return (l < 0) != g.negated ? complement(a) : a;
        };
        for (const auto &g : c.gates) {
            const auto &p = lift.val[g.output];
            if (p && p->affine())
                continue;
            require(g.is_and);
            auto acc = one;
            for (int x : g.literals)
                acc = multiply(acc, signal(x));
            products[g.output] = std::move(acc);
        }
        auto acc = one;
        for (auto j : c.constraints) {
            auto bad = one;
            for (int x : c.formula->clauses[j])
                bad = multiply(bad, signal(-x));
            acc = multiply(acc, complement(std::move(bad)));
        }
        mpz_class result = 0;
        for (const auto &[term, w] : acc)
            if (w != 0) {
                Intersection fixed;
                for (int l : term) {
                    const auto &p = *lift.val[var_of(l)];
                    charge(1 + p.terms.size());
                    Form &f = fixed.emplace_back();
                    f.constant = l > 0;
                    for (auto [i, j] : p.terms)
                        if (j)
                            f.vars.push_back(side[j]);
                        else
                            f.constant = !f.constant;
                    std::sort(f.vars.begin(), f.vars.end());
                }
                auto count = count_affine_forms(ny, fixed, {}, budget);
                require(bool(count));
                result += w * (*count);
                ++calls;
            }
        return result;
    }

    mpz_class conjunction() {
        require(++branches <= 1024);
        std::vector<int> pin(nx + 1, -1);
        unsigned free = nx;
        // Fix singleton X equations before forming blocks. This handles
        // exclusions of points without coupling otherwise separate rows.
        for (auto p : equations) {
            if (!p->affine() || p->terms.empty())
                continue;
            auto [i, j] = *p->terms.rbegin();
            bool b = p->terms.count({0, 0});
            if (side[j] >= 0 || p->terms.size() != 1 + unsigned(b))
                continue;
            int &x = pin[-side[j]];
            if (x < 0) {
                x = b;
                --free;
            } else if (x != int(b))
                return 0;
        }
        Intersection fixed;
        DisjointSets groups(nx + 1);
        std::vector<Row> active;
        for (auto p : equations) {
            charge(1 + p->terms.size());
            Row row;
            for (auto [i, j] : p->terms) {
                int x = side[i], y = side[j];
                if (y < 0)
                    std::swap(x, y);
                require(x <= 0 && y >= 0);
                x = -x;
                if (pin[x] == 0)
                    continue;
                if (pin[x] == 1)
                    x = 0;
                flip(row[x], y);
            }
            std::erase_if(row, [](auto &kv) { return kv.second.empty(); });
            if (row.empty())
                continue;
            int root = row.rbegin()->first;
            if (!root) {
                if (*row[0].rbegin() == 0)
                    return 0;
                fixed.push_back(make(row[0]));
            } else {
                for (auto &[v, a] : row)
                    if (v)
                        groups.join(v, root);
                active.push_back(std::move(row));
            }
        }
        std::map<unsigned, std::vector<Row>> blocks;
        for (auto &row : active)
            blocks[groups.find(row.rbegin()->first)].push_back(std::move(row));
        std::set<Disjunction> conditions;
        Expression weight{{Intersection{}, 1}};
        for (auto &[key, rows] : blocks)
            weight = multiply(weight, factor(rows, conditions));
        if (conditions.count({}))
            return 0;
        auto clauses = guards;
        clauses.insert(clauses.end(), conditions.begin(), conditions.end());
        // The affine search copies the remaining clauses at recursive
        // levels. Bound the total number of forms and variable entries.
        size_t volume = 0;
        for (const auto &d : clauses)
            for (const auto &f : d)
                volume += 8 + f.vars.size();
        require(volume <= max_affine_volume);
        mpz_class total = 0;
        for (auto &[support, multiplicity] : weight) {
            require(++calls <= 2048);
            charge(volume + fixed.size());
            size_t k = fixed.size();
            fixed.insert(fixed.end(), support.begin(), support.end());
            auto count = count_affine_forms(ny, fixed, clauses, budget);
            require(bool(count));
            total += *count * multiplicity;
            fixed.resize(k);
        }
        // Each solution multiplicity is 2^(#unfixed X - rank A).
        // Our factors supply 2^(#active rows - rank A). Correct the
        // common power of two only after summing exact integer weights.
        total <<= free;
        require(mpz_divisible_2exp_p(total.get_mpz_t(), active.size()));
        return total >> active.size();
    }

    // A failed disjunction contributes the equations forcing every
    // literal to zero. Inclusion-exclusion is over these events only.
    mpz_class visit(size_t start) {
        mpz_class total = conjunction();
        if (total == 0)
            return 0;
        for (size_t j = start; j < exclude.size(); ++j) {
            const size_t size = equations.size();
            for (auto &p : *exclude[j])
                equations.push_back(&p);
            total -= visit(j + 1);
            equations.resize(size);
            if (total == 0)
                break;
        }
        return total;
    }
};

} // namespace

std::optional<mpz_class> count_quadratic(const Circuit &c, Budget &budget, std::string &detail) {
    try {
        require(c.leaves.size() <= 1024 && c.constraints.size() <= 4096);
        Lift lift(c, budget);
        lift.run_gates();
        // Intersections are useful when the non-affine part of the circuit
        // consists only of conjunctions and negations of affine signals.
        if (std::any_of(c.gates.begin(), c.gates.end(), [](const Gate &g) { return g.is_parity(); }) &&
            std::all_of(c.gates.begin(), c.gates.end(), [&](const Gate &g) {
                const auto &p = lift.val[g.output];
                return g.is_and || (p && p->affine());
            })) {
            try {
                RankCounter counter(c, budget, max_indicator_work);
                auto result = counter.affine_cones(lift);
                require(result >= 0 && result <= (mpz_class(1) << c.leaves.size()));
                detail += ", affine intersections " + std::to_string(counter.calls);
                return result;
            } catch (const Decline &) {
                // A direct expansion may be too large even when factoring
                // the bilinear constraints into blocks is cheap.
            }
        }
        auto r = lift.run();
        RankCounter counter(c, budget);
        counter.partition(r);
        auto count = counter.visit(0);
        require(count >= 0 && count <= (mpz_class(1) << c.leaves.size()));
        detail += ", bilinear blocks X=" + std::to_string(counter.nx) +
                  " Y=" + std::to_string(counter.ny) + " branches=" + std::to_string(counter.branches) +
                  " affine counts=" + std::to_string(counter.calls);
        return count;
    } catch (const Decline &) {
        return {};
    }
}

} // namespace GanakInt::circuit
