// SPDX-License-Identifier: MIT
#pragma once

#include "circuit/bdd.hpp"
#include <deque>

namespace GanakInt::queued_projection {

using circuit::Bdd;
using circuit::Budget;
using circuit::Clause;
using circuit::var_of;
using Ref = Bdd::Ref;

// Before allocating an occurrence table, reserve this route for large,
// dense programs. Two clauses per hidden bit is a heuristic for two-sided
// definitions. Sparser encodings can send the one-sided rule into a large
// diagram, so leave those to the existing methods.
inline bool eligible(unsigned vars, size_t rows, size_t shown) {
    return vars <= 200'000 && rows <= 2'000'000 && shown && shown <= 384 && shown <= vars &&
           (vars > 100'000 || rows > 500'000) && rows >= 2 * (vars - shown);
}

// In a ripple of small gates, a carry or prefix bit touches only a few
// consecutive visible inputs in ternary clauses. Join those inputs and
// visit the resulting paths in parallel, starting at gates fed directly
// by two visible inputs. This interleaves corresponding stages of separate
// operands without relying on signs, clause order or consecutive IDs.
// These edges never justify a substitution. They only set BDD levels.
class Stages {
    struct Neighbors {
        int input[3]{};
        unsigned size = 0;
        void add(int v) {
            if (size > 3) return;
            for (unsigned i = 0; i < size; ++i)
                if (input[i] == v) return;
            if (size < 3) input[size] = v;
            ++size; // four marks a hub, which would shortcut the paths
        }
    };
    std::vector<Neighbors> neighbors;
    std::vector<unsigned> degree;
    std::vector<int> mate;
    std::vector<bool> visible;

    void pair(int a, int b) {
        if (!mate[a]) mate[a] = b;
        else if (mate[a] != b) mate[a] = -1;
    }

public:
    Stages(int n, const Clause &show) : neighbors(n+1), degree(n+1), mate(n+1), visible(n+1) {
        for (int v : show) visible[v] = true;
    }

    // Consume variable IDs from the occurrence scan. There is no second
    // pass over the input just to recover the ordering.
    void observe(const int *vars, size_t width) {
        if (width == 2) {
            int a = vars[0], b = vars[1];
            if (a != b && visible[a] && visible[b]) {
                pair(a, b);
                pair(b, a);
            }
        } else if (width == 3) {
            for (int i = 0; i < 3; ++i) {
                int v = vars[i];
                if (!visible[v]) continue;
                ++degree[v];
                for (int j = 0; j < 3; ++j)
                    if (vars[j] != v) neighbors[vars[j]].add(v);
            }
        }
    }

    Clause order(const Clause &show, Budget &work) const {
        const int n = int(neighbors.size()) - 1;
        Clause queue;
        std::vector<int> depth(n+1, n+1);
        for (int v : show)
            if (neighbors[v].size) {
                depth[v] = 0;
                queue.push_back(v);
            }
        // With no visible ternary seeds, group isolated binary pairs.
        // Equality of two wide words is exponential under a separated order.
        if (queue.empty()) {
            for (int v : show) {
                if (depth[v] == 0) continue;
                queue.push_back(v);
                int w = mate[v];
                if (w > 0 && mate[w] == v) {
                    queue.push_back(w);
                    depth[w] = 0;
                }
            }
            return queue;
        }
        std::vector<Clause> edges(n+1);
        for (int h = 1; h <= n; ++h) {
            const auto &adj = neighbors[h];
            if (visible[h] || adj.size < 2 || adj.size > 3) continue;
            work.charge(2 * adj.size * (adj.size - 1));
            for (unsigned i = 0; i < adj.size; ++i)
                for (unsigned j = 0; j < adj.size; ++j)
                    if (i != j) edges[adj.input[i]].push_back(adj.input[j]);
        }
        for (size_t i = 0; i < queue.size(); ++i) {
            int v = queue[i];
            for (int w : edges[v])
                if (depth[w] == n+1) {
                    depth[w] = depth[v] + 1;
                    queue.push_back(w);
                }
        }
        Clause sorted = show;
        std::stable_sort(sorted.begin(), sorted.end(), [&](int a, int b) {
            if (depth[a] != depth[b]) return depth[a] < depth[b];
            return degree[a] > degree[b];
        });
        return sorted;
    }
};

// Every row reaches the queue exactly once if all variables are assigned,
// when at most one hidden occurrence remains. At that point it either
// filters the visible assignments or forces one polarity of a hidden bit.
class Counter {
    static constexpr Ref unknown = UINT32_MAX;
    int n;
    Budget &work;
    Bdd bdd;
    Ref valid = Bdd::True;
    std::vector<Ref> value, need;
    std::vector<std::vector<unsigned>> use;
    std::vector<unsigned> pending, outstanding;
    std::deque<unsigned> ready;
    std::deque<int> one_sided;
    unsigned missing, witnesses = 0;

    // Mark shown variables before indexing. Their actual BDD levels are
    // installed only after the stage order has been determined.
    bool inputs(const Clause &show) {
        for (int v : show) {
            if (v <= 0 || v > n || value[v] != unknown) return false;
            value[v] = Bdd::False;
        }
        return true;
    }

    template<class Rows, class Decode>
    bool index(const Rows &rows, const Clause &show, Decode decode) {
        std::optional<Stages> stages;
        if (show.size() > 23) {
            work.charge(2 * n + 16 * show.size());
            stages.emplace(n, show);
        }
        pending.resize(rows.size());
        size_t left = 8'000'000;
        for (unsigned i = 0; i < rows.size(); ++i) {
            const auto &row = rows[i];
            if (row.size() > left) return false;
            left -= row.size();
            work.charge(row.size());
            int vars[3]{};
            unsigned j = 0;
            for (auto lit : row) {
                int x = decode(lit);
                if (!x || x < -n || x > n) return false;
                int v = var_of(x);
                if (j < 3) vars[j++] = v;
                if (value[v] != unknown) continue;
                use[v].push_back(i);
                ++pending[i];
                ++outstanding[n+x];
            }
            if (stages) stages->observe(vars, row.size());
            if (pending[i] <= 1) ready.push_back(i);
        }
        const Clause order = stages ? stages->order(show, work) : show;
        for (unsigned i = 0; i < order.size(); ++i)
            value[order[i]] = bdd.variable(i);

        for (int v = 1; v <= n; ++v) {
            if (value[v] != unknown) continue;
            if (!outstanding[n+v]) one_sided.push_back(v);
            else if (!outstanding[n-v]) one_sided.push_back(-v);
        }
        return true;
    }

    void assign(int x) {
        const int v = var_of(x);
        work.charge(1 + use[v].size());
        // Both signs are forced on the overlap. Exclude it even when the
        // variable is being eliminated by the one-sided rule.
        valid = bdd.land(valid, bdd.lnot(bdd.land(need[n+x], need[n-x])));
        value[v] = x > 0 ? need[n+x] : bdd.lnot(need[n+x]);
        --missing;
        for (unsigned i : use[v])
            if (--pending[i] == 1) ready.push_back(i);
    }

    template<class Row, class Decode> void visit(const Row &row, Decode decode) {
        work.charge(1 + row.size());
        int x = 0;
        Ref failed = Bdd::True;
        for (auto lit : row) {
            const int y = decode(lit);
            const Ref r = value[var_of(y)];
            if (r == unknown) x = y;
            else failed = bdd.land(failed, y > 0 ? bdd.lnot(r) : r);
        }
        if (!x) {
            // The final variable may have been assigned while queued.
            valid = bdd.land(valid, bdd.lnot(failed));
            return;
        }
        auto &forced = need[n+x];
        forced = bdd.lor(forced, failed);
        if (!--outstanding[n+x]) one_sided.push_back(x);
        if (bdd.lor(forced, need[n-x]) == Bdd::True) assign(x);
    }

    void witness() {
        int x = one_sided.front();
        one_sided.pop_front();
        work.charge();
        if (value[var_of(x)] != unknown) return;
        // Every occurrence of x was inspected. If none requires x, setting
        // it false satisfies every outstanding use of -x. Otherwise x must
        // be true in every extension. This preserves the projection only.
        assign(x);
        ++witnesses;
    }

public:
    Counter(int vars, unsigned shown, Budget &budget)
        : n(vars), work(budget), bdd(shown, 1u << 23, work), value(n+1, unknown),
          need(2*n+1), use(n+1), outstanding(2*n+1), missing(n-shown) {}

    template<class Rows, class Decode>
    std::optional<mpz_class> run(const Rows &rows, const Clause &show,
                                 Decode decode, std::string &detail) {
        detail = "invalid input or literal limit";
        if (!inputs(show) || !index(rows, show, decode)) return {};
        while (!ready.empty() || !one_sided.empty()) {
            if (!ready.empty()) {
                auto i = ready.front();
                ready.pop_front();
                visit(rows[i], decode);
            } else witness();
            if (bdd.over()) {
                detail = "BDD node limit";
                return {};
            }
            if (!valid) {
                detail = "contradiction";
                return mpz_class(0);
            }
        }
        if (missing) {
            detail = "unresolved hidden variables " + std::to_string(missing);
            return {};
        }
        detail = "BDD nodes " + std::to_string(bdd.size()) + " witnesses " + std::to_string(witnesses);
        work.charge(bdd.size());
        return bdd.count(valid);
    }
};

template<class Rows, class Decode>
std::optional<mpz_class> count(int n, const Rows &rows, const Clause &show,
                               Decode decode, Budget &work, std::string &detail) {
    detail = "input limits";
    if (n < 1 || n > 200'000 || rows.size() > 2'000'000 ||
        show.empty() || show.size() > 384 || show.size() > unsigned(n)) return {};
    work.charge(2 * n + rows.size() + show.size());
    return Counter(n, show.size(), work).run(rows, show, decode, detail);
}

} // namespace GanakInt::queued_projection
