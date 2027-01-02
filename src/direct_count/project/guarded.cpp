// SPDX-License-Identifier: MIT
#include "guarded.hpp"
#include "guarded/controls.hpp"
#include "guarded/certificate.hpp"

namespace GanakInt::guarded {
namespace {
using namespace detail;

mpz_class schedule_count(const CSP &p, const std::vector<CSP> &peers, int n, bool reverse,
                         std::string &detail, Metrics &metrics) {
    using namespace detail::schedule;
    Layout layout(p);
    Circuit c(layout,p,n,metrics);
    std::vector<Op> ops;
    std::vector<std::pair<uint64_t,uint64_t>> examples;
    const char *failure = "unproved-wiring";
    // Resolve the symbolic source first. Once certified, its zero
    // reference fixes the orientation of every constant example. Never
    // rebuild peer circuits or certificates for another source guess.
    std::unique_ptr<Wiring> main;
    std::unique_ptr<Certificate> proof;
    int zero = -1;
    for (int k = 0; k < layout.count(); ++k) if (layout.ports[k].empty()) try {
        auto candidate = std::make_unique<Wiring>(c, k, metrics);
        require(!candidate->latent.empty());
        auto check = std::make_unique<Certificate>(*candidate, metrics);
        ops.clear();
        for (int i = 0; i < layout.count(); ++i) {
            ops.push_back(check->infer(candidate->output[i], layout.ports[i]));
            ops.back().final_allowed = layout.output[i] != Layout::forbidden;
        }
        check->check_links();
        main = std::move(candidate);
        proof = std::move(check);
        zero = k;
        break;
    } catch (const Decline &e) {
        if (e.reason) failure = e.reason;
    }
    require(zero >= 0, failure);
    const auto &r = *main;
    auto &check = *proof;
    // A separate hidden component can bind the shared program to a
    // fixed input and output. It must use exactly the same selector
    // interpretation, operand order, and instruction semantics.
    std::vector<uint64_t> dependencies;
    if (!peers.empty()) dependencies = check.lane_dependencies();
    for (const auto &other : peers) {
        Layout copy(other);
        require(layout.aligned(copy));
        Circuit circuit(copy,other,n,metrics);
        Wiring fixed(circuit,zero,metrics);
        require(fixed.latent.empty() && fixed.w == r.w);
        require(r.ordered && fixed.ordered && fixed.order == r.order, "peer-bit-order");
        Certificate verify(fixed,metrics);
        require(verify.lane_dependencies() == dependencies, "peer-bit-order");
        verify.check_links();
        uint64_t input = verify.constant(fixed.output[r.source]);
        for (int i = 0; i < copy.count(); ++i) {
            if (copy.ports[i].empty()) {
                require(verify.constant(fixed.output[i]) == ops[i].generate(input, r.w));
            } else {
                auto op = verify.infer(fixed.output[i],copy.ports[i]);
                require(ops[i].same_steps(op));
            }
            require(ops[i].final_allowed == (copy.output[i] != Layout::forbidden));
        }
        examples.emplace_back(input,verify.constant(fixed.goal));
    }
    // An ordinary count still depends on the number of latent
    // witnesses, even if a fixed example supplies one of them.
    bool concrete = !metrics.count_all && examples.size() * r.w <= 8 * Function{}.size() &&
        std::any_of(examples.begin(), examples.end(), [&](auto sample) {
            return check.witnesses(sample.first, sample.second);
        });
    Goal target = concrete ? Goal{} : check.goal_relation();
    target.examples = examples;
    target.concrete_only = concrete;
    const auto width = r.w;
    if (reverse) std::reverse(ops.begin(),ops.end());
    Moments m(ops,target,width,metrics);
    auto result = m.run();
    std::ostringstream s;
    s << "schedule " << ops.size() << " width " << width << " candidates " << m.candidates
      << " examples " << examples.size() << " concrete " << target.concrete_only << " peak " << m.peak << " functions " << m.fn.size() << " transitions " << m.work;
    detail = s.str();
    return result;
}

// A model witnesses every subset of the assumptions it satisfies. An
// assumption conflict rules out every superset. Store full masks, never
// hashes. The inverted index tests 64 witnesses per intersection.
struct Oracle {
    CMSat::SATSolver solver;
    Row assumptions, opposite;
    std::vector<Clauses> conditions;
    std::vector<Mask> models, cores;
    std::vector<std::array<uint64_t, Mask{}.size()>> index;
    std::array<Mask, 16> recent{};
    size_t cursor = 0;
    uint64_t model_cost = 0;
    Metrics &metrics;
    Oracle(const CSP &c, int n, Metrics &m) : conditions(c.assumptions.size()), metrics(m) {
        for (int h : c.assumptions) {
            auto it = std::find(c.assumptions.begin(), c.assumptions.end(), -h);
            opposite.push_back(it == c.assumptions.end() ? -1 : int(it - c.assumptions.begin()));
        }
        solver.set_no_simplify();
        solver.set_default_polarity(false);
        Residual f(c, n, metrics);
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
        std::array<int, Mask{}.size()> active;
        int len = 0;
        for (int i = 0; i < int(assumptions.size()); ++i)
            if (a[i]) {
                if (opposite[i] >= 0 && a[opposite[i]]) return false;
                active[len++] = i;
            }
        require(metrics.probes < 80'000'000'000ULL, "probe-limit");
        for (size_t j = 0; j < index.size(); ++j) {
            const auto &block = index[j];
            uint64_t hits = ~uint64_t(0);
            int i = 0;
            while (hits && i < len) hits &= block[active[i++]];
            metrics.charge<64>(metrics.probes, i + 1);
            if (hits) {
                recent[cursor++ % recent.size()] = models[j * 64 + std::countr_zero(hits)];
                return true;
            }
        }
        for (const auto &core : cores) {
            metrics.charge<64>(metrics.probes);
            if ((core & ~a).none()) return false;
        }
        metrics.charge(metrics.queries);
        require(metrics.queries <= 200'000 && solver.get_sum_conflicts() < 5'000'000 &&
                solver.get_sum_propagations() < 10'000'000'000ULL, "sat-work-limit");
        std::vector<CMSat::Lit> query;
        for (int i = 0; i < len; ++i) query.push_back(lit(assumptions[active[i]]));
        solver.set_max_confl(50'000);
        auto result = solver.solve(&query);
        metrics.charge(metrics.propagations, solver.get_sum_propagations() - metrics.propagations);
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
        require(result == CMSat::l_True, "sat-inconclusive");
        const auto &model = solver.get_model();
        if (models.size() % 64 == 0) index.emplace_back();
        Mask witness;
        metrics.charge<64>(metrics.probes, model_cost + assumptions.size());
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
    Metrics &metrics;
    Search(CSP &problem, bool backwards, Metrics &m)
        : c(problem), chosen(c.n()), earlier(c.n()), effects(c.unary), reverse(backwards), metrics(m) {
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
        metrics.charge<4>(metrics.suffix);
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
        metrics.charge(metrics.prefix);
        require(++nodes <= 2'000'000, "prefix-limit");
        if (depth == pivot) {
            uint64_t product = 1;
            for (int j = pivot; j < c.n(); ++j) {
                product *= std::popcount(c.domain[order[j]]);
                require(product <= 500'000'000, "candidate-limit");
            }
            if (!oracle) {
                candidates += product;
                require(candidates <= 500'000'000, "candidate-limit");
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
            std::array<Domain, max_words> saved;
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

mpz_class active_count(Formula &formula, bool reverse, std::string &detail, Metrics &m) {
    if (m.count_all) guess_controls(formula,m);
    Cut cut(formula, m);
    std::vector<CSP> peers;
    CSP problem(cut, m, peers);
    if (std::any_of(problem.domain.begin(), problem.domain.end(), [](Domain d) { return !d; })) {
        detail = "empty domain";
        return 0;
    }
    if (problem.n() >= 4) try {
        return schedule_count(problem, peers, formula.n, reverse, detail, m);
    } catch (const Decline &e) {
        // Only a single projected residual can use the SAT fallback.
        if (m.count_all || !peers.empty())
            throw Decline{e.reason ? e.reason : "unproved-schedule"};
    }
    require(!m.count_all && peers.empty(), "no-schedule");
    Search search(problem, reverse, m);
    search.prefix(0);
    search.nodes = 0;
    search.oracle = std::make_unique<Oracle>(problem, formula.n, m);
    search.prefix(0);
    auto &sat = *search.oracle;
    std::ostringstream s;
    s << "words " << problem.n() << " guards " << problem.assumptions.size()
      << " candidates " << search.candidates << " calls " << m.queries
      << " decisions " << sat.solver.get_sum_decisions() << " conflicts " << sat.solver.get_sum_conflicts();
    detail = s.str();
    return mpz_class(std::to_string(search.total));
}
} // namespace

std::optional<mpz_class> count(const ArjunNS::SimplifiedCNF &f, bool projected, bool reverse, std::string &detail) {
    Metrics m;
    m.count_all = !projected;
    try {
        if (!projected) {
            require(f.get_sampl_vars().size() == f.nVars(), "incomplete-counting-set");
            require(f.get_clauses().size() >= 96, "mc-size");
        }
        require(!f.get_sampl_vars().empty(), "empty-projection");
        require(f.get_weights().empty(), "weights");
        require(f.get_clauses().size() <= 524'288, "clause-limit");
        Formula formula(f, m);
        auto result = active_count(formula, reverse, detail, m);
        detail += " work=" + std::to_string(m.spent);
        if (formula.free_shown)
            detail += " free " + std::to_string(formula.free_shown);
        // Only variables still present in the incoming show set contribute.
        // Ganak applies any existing multiplier outside this route.
        result <<= formula.free_shown;
        return result;
    } catch (const Exhausted &) {
        detail = m.decline("route-work-limit");
    } catch (const Decline &e) {
        detail = m.decline(e.reason);
    } catch (const std::bad_alloc &) {
        detail = m.decline("allocation");
    }
    return {};
}
} // namespace GanakInt::guarded
