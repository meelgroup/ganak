// SPDX-License-Identifier: MIT
#include "guarded.hpp"
#include "guarded/certificate.hpp"

namespace GanakInt::guarded {
namespace {
using namespace detail;

std::optional<uint64_t> schedule_count(const CSP &p, int n, bool reverse, std::string &detail) try {
    using namespace detail::schedule;
    Layout layout(p);
    Circuit c(layout,p,n);
    std::vector<Op> ops;
    Op target;
    unsigned width = 0;
    uint64_t work = 0;
    for (int k = 0; k < layout.count(); ++k) if (layout.ports[k].empty()) try {
        Wiring r(c,k,work);
        Certificate check(r);
        ops.clear();
        for (int i = 0; i < layout.count(); ++i)
            ops.push_back(check.infer(r.output[i],layout.ports[i]));
        target = check.infer(r.goal,{});
        check.check_links();
        width = r.w;
        break;
    } catch (const Decline &) {}
    require(width > 0);
    if (reverse) std::reverse(ops.begin(),ops.end());
    Moments m(ops,target,width);
    auto result = m.run();
    std::ostringstream s;
    s << "schedule " << ops.size() << " width " << width << " candidates " << m.candidates
      << " peak " << m.peak << " functions " << m.fn.size() << " transitions " << m.work;
    detail = s.str();
    return result;
} catch (const Decline &) { return {}; }

// A model witnesses every subset of the assumptions it satisfies. An
// assumption conflict rules out every superset. Store full masks, never
// hashes. The inverted index tests 64 witnesses per intersection.
struct Oracle {
    CMSat::SATSolver solver;
    Row assumptions, opposite;
    std::vector<Clauses> conditions;
    std::vector<Mask> models, cores;
    std::vector<std::array<uint64_t, 256>> index;
    std::array<Mask, 16> recent{};
    size_t cursor = 0;
    uint64_t probes = 0, calls = 0, model_cost = 0;
    Oracle(const CSP &c, int n) : conditions(c.assumptions.size()) {
        for (int h : c.assumptions) {
            auto it = std::find(c.assumptions.begin(), c.assumptions.end(), -h);
            opposite.push_back(it == c.assumptions.end() ? -1 : int(it - c.assumptions.begin()));
        }
        solver.set_no_simplify();
        solver.set_default_polarity(false);
        Residual f(c, n);
        Row id(n + 1);
        int count = 0;
        for (const auto &cl : f.pool)
            for (int x : cl) if (abs(x) <= n) id[abs(x)] = 1;
        for (int &v : id) if (v) v = ++count;
        for (size_t j = 0; j < conditions.size(); ++j) assumptions.push_back(++count);
        solver.new_vars(count);
        std::vector<CMSat::Lit> tmp;
        for (const auto &cl : f.pool) {
            if (cl.empty()) continue;
            tmp.clear();
            Row rest;
            int idx = -1;
            for (int x : cl) {
                if (x < -n) {
                    idx = -x - n - 1;
                    tmp.push_back(lit(-assumptions[idx]));
                } else {
                    int y = sign(x) * id[abs(x)];
                    tmp.push_back(lit(y));
                    rest.push_back(y);
                }
            }
            if (idx >= 0) {
                model_cost += 1 + rest.size();
                conditions[idx].push_back(std::move(rest));
            }
            solver.add_clause(tmp);
        }
    }
    bool check(Mask a) {
        if (!models.empty()) {
            for (const auto &m : recent) if ((a & ~m).none()) return true;
        }
        std::array<int, 256> active;
        int len = 0;
        for (int i = 0; i < int(assumptions.size()); ++i)
            if (a[i]) {
                if (opposite[i] >= 0 && a[opposite[i]]) return false;
                active[len++] = i;
            }
        require(probes < 80'000'000'000ULL);
        for (size_t j = 0; j < index.size(); ++j) {
            const auto &block = index[j];
            uint64_t hits = ~uint64_t(0);
            int i = 0;
            while (hits && i < len) hits &= block[active[i++]];
            probes += i + 1;
            if (hits) {
                recent[cursor++ % recent.size()] = models[j * 64 + std::countr_zero(hits)];
                return true;
            }
        }
        for (const auto &core : cores) {
            ++probes;
            if ((core & ~a).none()) return false;
        }
        require(++calls <= 200'000 && solver.get_sum_conflicts() < 5'000'000 &&
                solver.get_sum_propagations() < 10'000'000'000ULL);
        std::vector<CMSat::Lit> query;
        for (int i = 0; i < len; ++i) query.push_back(lit(assumptions[active[i]]));
        solver.set_max_confl(50'000);
        auto result = solver.solve(&query);
        if (result == CMSat::l_False) {
            Mask core;
            for (auto x : solver.get_conflict()) {
                auto p = std::find(query.begin(), query.end(), ~x);
                require(p != query.end());
                core.set(active[p - query.begin()]);
            }
            cores.push_back(core);
            return false;
        }
        require(result == CMSat::l_True);
        const auto &model = solver.get_model();
        if (models.size() % 64 == 0) index.emplace_back();
        Mask witness;
        probes += model_cost + assumptions.size();
        for (int i = 0; i < int(assumptions.size()); ++i) {
            if (!a[i] && !std::all_of(conditions[i].begin(), conditions[i].end(), [&](const Row &cl) {
                    return std::any_of(cl.begin(), cl.end(), [&](int x) {
                        return size_t(abs(x)) <= model.size() &&
                               model[abs(x) - 1] == (x > 0 ? CMSat::l_True : CMSat::l_False);
                    });
                })) continue;
            witness.set(i);
            index.back()[i] |= uint64_t(1) << (models.size() % 64);
        }
        require((a & ~witness).none());
        models.push_back(witness);
        recent[cursor++ % recent.size()] = witness;
        return true;
    }
};

struct Search {
    CSP &c;
    int pivot;
    Row order, chosen;
    std::vector<Row> earlier;
    std::vector<std::vector<Mask>> effects;
    uint64_t nodes = 0, candidates = 0, total = 0;
    bool reverse;
    std::unique_ptr<Oracle> oracle;

    // Greedy vertex cover of the hard binary constraints. Beyond it,
    // the domains form a Cartesian product; count it *before* search.
    Search(CSP &problem, bool backwards) : c(problem), chosen(c.n()), earlier(c.n()),
                                            effects(c.unary), reverse(backwards) {
        Row left(c.n());
        std::iota(left.begin(), left.end(), 0);
        if (reverse) std::reverse(left.begin(), left.end());
        for (;;) {
            int degree = 0;
            auto best = left.end();
            for (auto it = left.begin(); it != left.end(); ++it) {
                int d = 0;
                for (int j : left) d += c.pairs[*it][j].constrained;
                if (d > degree) { degree = d; best = it; }
            }
            if (!degree) break;
            order.push_back(*best);
            left.erase(best);
        }
        pivot = int(order.size());
        for (int i : left) {
            for (int j = pivot; j < int(order.size()); ++j)
                if (c.pairs[i][order[j]].guarded) earlier[i].push_back(order[j]);
            order.push_back(i);
        }
    }
    int take(Domain &d) const {
        int a = reverse ? 31 - std::countl_zero(d) : std::countr_zero(d);
        d &= ~(Domain(1) << a);
        return a;
    }
    void suffix(int depth, Mask m) {
        if (depth == c.n()) { total += oracle->check(m); return; }
        int i = order[depth];
        for (Domain d = c.domain[i]; d;) {
            int a = chosen[i] = take(d);
            Mask next = m | effects[i][a];
            for (int j : earlier[i]) next |= c.pairs[i][j].guards[a][chosen[j]];
            suffix(depth + 1, next);
        }
    }
    // A second pass uses exactly the same cover and domains. The
    // preflight gives a small bound on every count accumulated below.
    void prefix(int depth) {
        require(++nodes <= 2'000'000);
        if (depth == pivot) {
            uint64_t product = 1;
            for (int j = pivot; j < c.n(); ++j) {
                product *= std::popcount(c.domain[order[j]]);
                require(product <= 500'000'000);
            }
            if (!oracle) {
                candidates += product;
                require(candidates <= 500'000'000);
                return;
            }
            Mask base;
            for (int j = 0; j < c.n(); ++j) {
                int i = order[j];
                for (Domain d = c.domain[i]; d;) {
                    int a = take(d);
                    if (j < pivot && chosen[i] != a) continue;
                    Mask next = c.unary[i][a];
                    for (int k = 0; k < std::min(pivot, j); ++k) {
                        int v = order[k];
                        if (c.pairs[i][v].guarded)
                            next |= c.pairs[i][v].guards[a][chosen[v]];
                    }
                    if (j < pivot) base |= next;
                    else effects[i][a] = next;
                }
            }
            suffix(pivot, base);
            return;
        }
        int i = order[depth];
        for (Domain d = c.domain[i]; d;) {
            int a = chosen[i] = take(d);
            std::array<Domain, 24> saved;
            bool ok = true;
            for (int j = depth + 1; j < c.n(); ++j) {
                int k = order[j];
                saved[k] = c.domain[k];
                c.domain[k] &= c.pairs[i][k].allow[a];
                ok &= c.domain[k] != 0;
            }
            if (ok) prefix(depth + 1);
            for (int j = depth + 1; j < c.n(); ++j) c.domain[order[j]] = saved[order[j]];
        }
    }
};
} // namespace

std::optional<uint64_t> count(const ArjunNS::SimplifiedCNF &f, bool reverse, std::string &detail) try {
    if (f.get_sampl_vars().empty() || f.get_sampl_vars().size() > 192 ||
        f.nVars() > 16'384 || f.get_clauses().size() > 65'536 || !f.get_weights().empty()) return {};
    Formula formula(f);
    Cut cut(formula);
    CSP problem(cut);
    if (std::any_of(problem.domain.begin(), problem.domain.end(), [](Domain d) { return !d; })) {
        detail = "empty domain";
        return 0;
    }
    if (problem.n() >= 4) {
        if (auto result = schedule_count(problem, formula.n, reverse, detail)) return result;
    }
    Search search(problem, reverse);
    search.prefix(0);
    search.nodes = 0;
    search.oracle = std::make_unique<Oracle>(problem, formula.n);
    search.prefix(0);
    auto &sat = *search.oracle;
    std::ostringstream s;
    s << "words " << problem.n() << " guards " << problem.assumptions.size()
      << " candidates " << search.candidates << " calls " << sat.calls
      << " decisions " << sat.solver.get_sum_decisions() << " conflicts " << sat.solver.get_sum_conflicts();
    detail = s.str();
    return search.total;
} catch (const Decline &) {
    return {};
} catch (const std::bad_alloc &) {
    return {};
}
} // namespace GanakInt::guarded
