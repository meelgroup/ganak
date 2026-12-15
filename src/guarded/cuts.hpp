#pragma once
#include "moments.hpp"
// Exact counting by cutting a small set of arbitrary global clauses.
// Local satisfaction masks are fixed outcomes, not optional selectors.
namespace GanakInt::guarded::cut {
using namespace generic;
using Z = mpz_class;
struct Trial {
    Partition d;
    std::vector<unsigned> deleted;
    explicit Trial(unsigned n) : d(n) {}
};
inline Trial partition(const CNF &cnf, unsigned width, unsigned mode) {
    need(width >= 1 && width <= 22, "component width");
    Trial trial(cnf.n);
    auto &d = trial.d;
    std::vector<unsigned> weights(cnf.n + 1, 1);
    std::vector<unsigned> order(cnf.cls.size());
    std::iota(order.begin(), order.end(), 0);
    if (mode == 0)
        std::stable_sort(order.begin(), order.end(),
                         [&](unsigned i, unsigned j) { return cnf.cls[i].size() < cnf.cls[j].size(); });
    if (mode == 2)
        std::reverse(order.begin(), order.end());
    std::vector<unsigned> roots;
    for (unsigned i : order) {
        roots.clear();
        for (int t : cnf.cls[i])
            roots.push_back(d.root(std::abs(t)));
        std::sort(roots.begin(), roots.end());
        roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
        unsigned combined = 0;
        for (auto g : roots)
            combined += weights[g];
        if (combined > width) {
            trial.deleted.push_back(i);
            need(trial.deleted.size() <= 60, "separator width");
        } else {
            for (unsigned j = 1; j < roots.size(); j++)
                d.link(roots[j], roots.front());
            weights[roots.front()] = combined;
        }
    }
    return trial;
}
inline System build(const CNF &cnf, Trial &trial, const Clock &timer) {
    auto &d = trial.d;
    std::vector<int> row(cnf.cls.size(), -1);
    for (unsigned i = 0; i < trial.deleted.size(); ++i)
        row[trial.deleted[i]] = i;
    std::vector<int> slot(cnf.n + 1);
    std::map<unsigned, Part> parts;
    for (unsigned x = 1; x <= cnf.n; x++) {
        auto &g = parts[d.root(x)];
        slot[x] = g.local.size() + 1;
        g.local.push_back(x);
    }
    for (unsigned i = 0; i < cnf.cls.size(); i++) {
        auto &c = cnf.cls[i];
        std::map<unsigned, Clause> fragments;
        for (int lit : c) {
            auto x = std::abs(lit);
            fragments[d.root(x)].push_back(lit > 0 ? slot[x] : -slot[x]);
        }
        need(row[i] >= 0 || fragments.size() == 1, "uncut clause spans components");
        for (auto &[id, cl] : fragments) {
            auto &p = parts.at(id);
            int which = -1;
            if (row[i] >= 0) {
                which = p.rows.size();
                p.rows.push_back(row[i]);
            }
            p.guards.push_back({which, std::move(cl)});
        }
    }
    System sys;
    sys.rows = trial.deleted.size();
    U budget = 100000000;
    for (auto &[_, p] : parts) {
        auto h = generic::enumerate(p, timer, budget);
        if (p.rows.empty())
            sys.independent *= as_mpz(h[0]);
        else if (h.empty())
            sys.independent = 0;
        else
            ++sys.types[std::move(h)];
        if (!sys.independent)
            return sys;
    }
    return sys;
}
// Independent dense method, also used when the joint moment dimension
// would be large. Each fixed local mask contributes exactly once.
inline Z direct(const System &sys, unsigned vars, const Clock &timer) {
    if (!sys.independent || !sys.rows)
        return sys.independent;
    need(sys.rows <= 20, "dense separator rows");
    unsigned n = 1u << sys.rows;
    need(U(n) * (64 + vars / 8) <= (128u << 20) && U(n) * (sys.rows + 1) * sys.types.size() <= 150000000,
         "dense separator budget");
    std::vector<Z> prod(n, 1);
    std::vector<U> v(n);
    for (auto &[h, k] : sys.types) {
        timer.check();
        std::fill(v.begin(), v.end(), 0);
        for (auto [s, w] : h) {
            need(s < n, "invalid satisfaction mask");
            v[I(s)] += w;
        }
        for (unsigned j = 1; j < n; j *= 2) {
            for (unsigned base = 0; base < n; base += 2 * j)
                for (unsigned i = base; i < base + j; i++)
                    v[i + j] += v[i];
        }
        for (unsigned i = 0; i < n; i++)
            prod[i] *= split::power(v[i], k);
    }
    Z result = 0;
    for (unsigned i = 0; i < n; i++) {
        if ((sys.rows - std::popcount(i)) & 1)
            result -= prod[i];
        else
            result += prod[i];
    }
    timer.check();
    return result * sys.independent;
}
inline Z solve(const CNF &cnf, const Clock &timer, bool verbose = false) {
    need(cnf.n >= 1 && cnf.n <= 4096 && !cnf.cls.empty() && cnf.cls.size() <= 20000, "cut input size");
    for (auto &c : cnf.cls) {
        need(!c.empty() && c.size() <= 128, "invalid clause");
        for (int t : c)
            need(t && t >= -int(cnf.n) && t <= int(cnf.n), "invalid literal");
    }
    std::optional<Trial> best;
    U score = ~U(0);
    for (unsigned w : {12u, 16u, 20u})
        for (unsigned mode = 0; mode < 3; mode++) {
            timer.check();
            try {
                auto t = partition(cnf, w, mode);
                unsigned r = t.deleted.size();
                U cost = (U(1) << std::min(r, 59u)) + (U(1) << w);
                if (cost < score) {
                    best = std::move(t);
                    score = cost;
                }
            } catch (const Unsupported &) {
            }
        }
    need(bool(best), "no bounded clause partition");
    auto sys = build(cnf, *best, timer);
    if (verbose)
        std::cerr << "cut_rows " << sys.rows << " types " << sys.types.size() << '\n';
    if (!sys.independent || !sys.rows)
        return sys.independent;
    try {
        return direct(sys, cnf.n, timer);
    } catch (const Unsupported &) {
        timer.check();
        return mixed::solve(sys, timer, verbose, true);
    }
}
} // namespace GanakInt::guarded::cut
