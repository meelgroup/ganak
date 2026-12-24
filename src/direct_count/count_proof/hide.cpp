// SPDX-License-Identifier: MIT

// Removes the projection of a CNF, with proof steps for the checker (lean/Certify/Hide.lean). A hidden variable that
// clauses over shown ones determine is just shown, the others are resolved away or get a definition.

#include "hide.hpp"
#include "problem.hpp"

#include <algorithm>
#include <map>
#include <set>

namespace GanakInt::count_proof {

using circuit::Clauses;
using circuit::var_of;

namespace {
bool contains(const Clause &c, int l) { return std::find(c.begin(), c.end(), l) != c.end(); }

// The checker's search, in the same order: a prover that finds a shorter way does not help.
bool refute(const Clauses &rows, unsigned &nodes, Budget &budget) {
    if (!nodes) return false;
    --nodes;
    int next = 0;
    for (const Clause &c : rows) {
        budget.charge(1 + c.size());
        if (c.empty()) return true;
    }
    for (const Clause &c : rows)
        if (c.size() == 1) {
            next = c[0];
            break;
        }
    if (!next) {
        if (rows.empty()) return false;
        next = rows[0][0];
    }
    for (const int l : {next, -next}) {
        Clauses rest;
        for (const Clause &c : rows) {
            if (contains(c, l)) continue;
            rest.push_back(c);
            std::erase(rest.back(), -l);
        }
        if (!refute(rest, nodes, budget)) return false;
    }
    return true;
}

class Remover {
    static constexpr size_t max_resolvents = 2000, max_length = 60, max_definition = 256;
    static constexpr unsigned max_nodes = 4000;

    Budget &budget;
    std::string &out;
    const bool define_first;
    std::vector<uint8_t> hidden;
    Clauses rows{{}}; // by the checker's numbers, from 1
    std::vector<uint8_t> alive{0};
    std::vector<std::vector<size_t>> occ; // ascending, the checker goes through it from the back
    std::map<Clause, size_t> numbers; // sorted clause -> an alive one with these literals
    std::set<std::pair<size_t, int>> queue; // of hidden variables, by the cost of resolving them away
    std::vector<size_t> cost;
    std::set<int> changed;

    static Clause sorted(Clause c) {
        std::sort(c.begin(), c.end());
        c.erase(std::unique(c.begin(), c.end()), c.end());
        return c;
    }
    void touch(const Clause &c) {
        for (int l : c)
            if (hidden[var_of(l)]) changed.insert(var_of(l));
    }
    size_t push(Clause c) {
        const size_t id = rows.size();
        budget.charge(4 * (c.size() + 1));
        for (int l : c) {
            auto &list = occ[var_of(l)];
            if (list.empty() || list.back() != id) list.push_back(id);
        }
        touch(c);
        numbers.emplace(sorted(c), id);
        rows.push_back(std::move(c));
        alive.push_back(1);
        return id;
    }
    std::vector<size_t> with(int l) {
        std::vector<size_t> r;
        auto &list = occ[var_of(l)];
        std::erase_if(list, [&](size_t i) { return !alive[i]; });
        for (size_t i : list) {
            budget.charge(rows[i].size());
            if (contains(rows[i], l)) r.push_back(i);
        }
        return r;
    }
    // The resolvent on the variable of p is always true.
    bool clash(const Clause &c, const Clause &d, int p) {
        budget.charge(c.size() * d.size());
        return std::any_of(c.begin(), c.end(), [&](int l) { return var_of(l) != var_of(p) && contains(d, -l); });
    }
    // Every clause with -p has to clash with it, or have its hint.
    void erase(size_t id, int p, const std::vector<size_t> &hints) {
        out += "X ";
        word(out, id);
        out += std::to_string(p) + ' ';
        for (size_t h : hints) word(out, h);
        out += "0\n";
        alive[id] = 0;
        const auto it = numbers.find(sorted(rows[id]));
        if (it != numbers.end() && it->second == id) numbers.erase(it);
        touch(rows[id]);
    }
    void add(const Clause &c) {
        out += "B ";
        for (int l : c) out += std::to_string(l) + ' ';
        out += "0 0\n";
        push(c);
    }
    void reveal(int x) {
        out += "V " + std::to_string(x) + " 0\n";
        for (size_t i : occ[x])
            if (alive[i]) touch(rows[i]);
        hidden[x] = 0;
        changed.erase(x);
        queue.erase({cost[x], x});
    }

    // Clauses over x and shown variables, as what they say of the others.
    Clauses sides(int x, bool &both) {
        Clauses r;
        bool sign[2] = {false, false};
        for (size_t i : occ[x]) {
            if (!alive[i]) continue;
            const Clause &c = rows[i];
            budget.charge(1 + c.size());
            if (std::any_of(c.begin(), c.end(), [&](int l) { return var_of(l) != x && hidden[var_of(l)]; })) continue;
            const bool yes = contains(c, x), no = contains(c, -x);
            if (yes && no) continue;
            sign[yes] = true;
            Clause side = c;
            std::erase_if(side, [&](int l) { return var_of(l) == x; });
            r.push_back(std::move(side));
        }
        both = sign[0] && sign[1];
        std::reverse(r.begin(), r.end());
        return r;
    }
    bool determined(int x) {
        bool both;
        const Clauses rows_of_x = sides(x, both);
        const bool unit = std::any_of(rows_of_x.begin(), rows_of_x.end(), [](const Clause &c) { return c.empty(); });
        unsigned nodes = max_nodes;
        return unit || (both && refute(rows_of_x, nodes, budget));
    }
    // No assignment of the other variables needs both values of x.
    bool unneeded(const std::vector<size_t> &yes, const std::vector<size_t> &no, int x) {
        if (yes.size() * no.size() > max_resolvents) return false;
        for (size_t i : yes)
            for (size_t j : no)
                if (!clash(rows[i], rows[j], x)) return false;
        return true;
    }
    bool resolve_away(int x, const std::vector<size_t> &yes, const std::vector<size_t> &no) {
        if (yes.size() * no.size() > max_resolvents) return false;
        struct New {
            size_t i, j;
            Clause c;
        };
        std::vector<New> fresh;
        for (size_t i : yes) {
            if (contains(rows[i], -x)) return false;
            for (size_t j : no) {
                if (clash(rows[i], rows[j], x)) continue;
                Clause c = rows[i];
                std::erase(c, x);
                const size_t first = c.size();
                for (int l : rows[j])
                    if (l != -x && std::find(c.begin(), c.begin() + long(first), l) == c.begin() + long(first)) c.push_back(l);
                if (c.size() > max_length) return false;
                fresh.push_back({i, j, std::move(c)});
            }
        }
        std::map<std::pair<size_t, size_t>, size_t> number;
        for (New &r : fresh) {
            const auto it = numbers.find(sorted(r.c));
            if (it != numbers.end()) {
                number[{r.i, r.j}] = it->second;
                continue;
            }
            out += "R ";
            word(out, r.i);
            word(out, r.j);
            out += std::to_string(x) + '\n';
            number[{r.i, r.j}] = push(std::move(r.c));
        }
        for (size_t i : yes) {
            std::vector<size_t> hints;
            for (size_t k = no.size(); k-- > 0;)
                if (const auto it = number.find({i, no[k]}); it != number.end()) hints.push_back(it->second);
            erase(i, x, hints);
        }
        for (size_t j : no) erase(j, -x, {});
        fix(x);
        return true;
    }
    void fix(int x) {
        add({x});
        reveal(x);
    }
    // All other variables of the clauses are shown: l is only true if one of its clauses needs it.
    bool define(int l) {
        const auto need = with(l);
        size_t total = 1;
        for (size_t i : need) {
            for (int k : rows[i])
                if (var_of(k) != var_of(l) && hidden[var_of(k)]) return false;
            if (contains(rows[i], -l)) return false;
            total *= rows[i].size() - 1;
            if (!total || total > max_definition) return false;
        }
        for (size_t j : with(-l))
            if (contains(rows[j], l)) return false;
        std::vector<size_t> at(need.size());
        std::set<Clause> made;
        for (size_t t = 0; t < total; ++t) {
            Clause c{-l};
            size_t rest = t;
            for (size_t i : need) {
                Clause side = rows[i];
                std::erase(side, l);
                if (side.empty()) return false;
                const int k = -side[rest % side.size()];
                rest /= side.size();
                if (!contains(c, k)) c.push_back(k);
            }
            if (std::none_of(c.begin(), c.end(), [&](int k) { return contains(c, -k); }) && made.insert(sorted(c)).second)
                add(c);
        }
        if (!determined(var_of(l))) return false;
        reveal(var_of(l));
        return true;
    }

public:
    size_t shown = 0, resolved = 0, defined = 0, dropped = 0;

    Remover(const circuit::Formula &f, const circuit::Projection &visible, Budget &b, std::string &steps, bool define_first_)
        : budget(b), out(steps), define_first(define_first_), hidden(f.n + 1), occ(f.n + 1), cost(f.n + 1) {
        for (unsigned v = 1; v <= f.n; ++v) hidden[v] = !visible[v];
        for (const Clause &c : f.clauses) push(c);
        for (unsigned v = 1; v <= f.n; ++v)
            if (hidden[v]) changed.insert(int(v));
    }
    // Looks at the variables whose clauses have changed.
    void simplify() {
        while (!changed.empty()) {
            const int x = *changed.begin();
            changed.erase(changed.begin());
            if (!hidden[x]) continue;
            const auto yes = with(x), no = with(-x);
            queue.erase({cost[x], x});
            if (unneeded(yes, no, x)) {
                for (size_t i : yes) if (alive[i]) erase(i, x, {});
                for (size_t j : no) if (alive[j]) erase(j, -x, {});
                fix(x);
                ++dropped;
            } else if (determined(x)) {
                reveal(x);
                ++shown;
            } else if (define_first && (define(x) || define(-x))) {
                ++defined;
            } else {
                cost[x] = yes.size() * no.size();
                queue.emplace(cost[x], x);
            }
        }
    }
    bool run() {
        for (simplify(); !queue.empty(); simplify()) {
            bool done = false;
            const std::vector<std::pair<size_t, int>> order(queue.begin(), queue.end());
            for (const auto &[c, x] : order) {
                const auto yes = with(x), no = with(-x);
                if (c > yes.size() + no.size() && (define(x) || define(-x))) {
                    ++defined;
                    done = true;
                } else if (resolve_away(x, yes, no)) {
                    ++resolved;
                    done = true;
                }
                if (done) break;
            }
            if (!done) return false;
        }
        return true;
    }
    Clauses result() const {
        Clauses r;
        for (size_t i = 1; i < rows.size(); ++i)
            if (alive[i]) r.push_back(rows[i]);
        return r;
    }
    size_t left() const { return queue.size(); }
};
} // namespace

std::optional<Unprojected> remove_projection(const circuit::Formula &formula, const circuit::Projection &visible,
                                             bool define_first, Budget &budget, std::string &detail) {
    Unprojected r;
    Remover remover(formula, visible, budget, r.steps, define_first);
    const bool done = remover.run();
    detail = "hidden variables: " + std::to_string(remover.shown) + " determined, " + std::to_string(remover.dropped) +
             " not needed, " + std::to_string(remover.resolved) + " resolved, " + std::to_string(remover.defined) + " defined";
    if (!done) {
        detail += ", " + std::to_string(remover.left()) + " left";
        return {};
    }
    r.formula = {formula.n, remover.result()};
    detail += ", clauses " + std::to_string(formula.clauses.size()) + " -> " + std::to_string(r.formula.clauses.size());
    return r;
}

} // namespace GanakInt::count_proof
