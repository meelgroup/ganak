// SPDX-License-Identifier: MIT
#include "projected.hpp"
#include "bdd.hpp"
#include "disjoint_sets.hpp"
#include "projected_separators.hpp"

#include <algorithm>
#include <array>
#include <climits>
#include <limits>
#include <queue>
#include <type_traits>
#include <utility>

namespace GanakInt::circuit {
namespace {
using std::array;
using std::find;
using std::max;
using std::min;
using std::queue;
using std::sort;
using std::stable_sort;
using std::string;
using std::unique;
using std::vector;

using Ref = Bdd::Ref;
using Result = std::optional<mpz_class>;
struct Decline {
    string why;
};
// Every definition in a step contains lit. All its other variables have
// already been assigned. A part owns its hidden variables exclusively.
struct Step {
    int lit;
    vector<int> defs;
};
struct Part {
    vector<int> vars, hid, rows;
    vector<Step> steps;
    vector<int> checks, roots;
};
struct Solver {
    static constexpr unsigned max_local_vars = 96;
    static constexpr int max_parts = 8;
    int n;
    Clauses cs;
    const Projection &visible;
    vector<signed char> fixed;
    vector<vector<int>> idx;
    vector<int> deg, depth;
    vector<Part> parts;
    int nv = 0;
    Budget &budget;
    Solver(unsigned n0, const Projection &mask, Budget &b)
        : n(n0), visible(mask), fixed(n + 1), idx(n + 1), deg(n + 1), depth(n + 1), budget(b) {}
    // Extra definitions can connect unrelated factors. If every pair of
    // opposite occurrences resolves to a tautology, no assignment to the
    // other inputs can simultaneously force both signs. Existentially
    // deleting all occurrences of this variable preserves the projection.
    // The degree and width bounds limit work on pure variables and
    // unused AND, OR and XOR outputs.
    bool can_peel(int v) {
        for (int i : idx[v]) {
            const auto &positive = cs[i];
            if (positive.size() > 4)
                return false;
            if (find(positive.begin(), positive.end(), v) == positive.end())
                continue;
            budget.charge(idx[v].size());
            for (int j : idx[v]) {
                const auto &negative = cs[j];
                if (negative.size() > 4)
                    return false;
                if (find(negative.begin(), negative.end(), -v) == negative.end())
                    continue;
                if (std::none_of(positive.begin(), positive.end(), [&](int t) {
                        return t != v && find(negative.begin(), negative.end(), -t) != negative.end();
                    }))
                    return false;
            }
        }
        return true;
    }

    void peel() {
        queue<int> pending;
        vector<int> degree(n + 1);
        for (int v = 1; v <= n; v++) {
            degree[v] = int(idx[v].size());
            if (degree[v] && degree[v] <= 8)
                pending.push(v);
        }
        while (!pending.empty()) {
            int v = pending.front();
            pending.pop();
            budget.charge(1 + idx[v].size());
            if (!degree[v])
                continue;
            // Each high-degree list is compacted at most once, when
            // deletions first bring the active degree below the bound.
            if (idx[v].size() > 8) {
                auto &list = idx[v];
                list.erase(std::remove_if(list.begin(), list.end(), [&](int i) { return cs[i].empty(); }),
                           list.end());
            }
            if (!can_peel(v))
                continue;
            for (int i : idx[v]) {
                for (int t : cs[i]) {
                    int u = var_of(t);
                    if (u != v && !visible[u] && --degree[u] <= 8 && degree[u])
                        pending.push(u);
                }
                cs[i].clear();
            }
            degree[v] = 0;
        }
        cs.erase(std::remove_if(cs.begin(), cs.end(), [](const Clause &c) { return c.empty(); }), cs.end());
        for (auto &list : idx)
            list.clear();
    }
    // Two clauses belong to the same part when connected through hidden
    // variables. Visible variables shared by parts are joined at the end.
    bool init(const Clauses &input) {
        vector<int> marks(n + 1);
        for (const auto &c : input) {
            budget.charge(1 + c.size());
            // Preserve fixed inputs of gates here. Removing them could turn
            // an input definition into a unit indistinguishable from a pin.
            if (c.size() == 1 && visible[var_of(c[0])]) {
                int x = var_of(c[0]), d = c[0] < 0 ? -1 : 1;
                if (fixed[x] == -d)
                    return false;
                fixed[x] = d;
                continue;
            }
            Clause t = c;
            if (!normalize_clause(t, marks, false))
                continue;
            if (t.empty())
                return false;
            for (int l : t)
                if (!visible[var_of(l)])
                    idx[var_of(l)].push_back(int(cs.size()));
            cs.push_back(std::move(t));
        }
        peel();
        DisjointSets uf(n + 1);
        vector<int> lead(cs.size());
        for (unsigned i = 0; i < cs.size(); i++) {
            int h = 0;
            budget.charge(1 + cs[i].size());
            for (int l : cs[i]) {
                int v = var_of(l);
                if (!visible[v]) {
                    if (h)
                        uf.join(h, v);
                    h = v;
                    idx[v].push_back(int(i));
                }
            }
            lead[i] = h;
        }
        auto new_part = [&]() {
            if (parts.size() == 64)
                throw Decline{"too many parts"};
            parts.emplace_back();
            return int(parts.size()) - 1;
        };
        vector<int> part(n + 1, -1);
        for (int i = 1; i <= n; i++) {
            if (visible[i] && !fixed[i])
                nv++;
            if (visible[i] || idx[i].empty())
                continue;
            unsigned r = uf.find(i);
            if (part[r] < 0)
                part[r] = new_part();
            parts[part[r]].hid.push_back(i);
        }
        for (unsigned i = 0; i < cs.size(); i++) {
            int p = part[uf.find(lead[i])];
            if (p < 0)
                p = new_part();
            auto &a = parts[p];
            a.rows.push_back(i);
            for (int l : cs[i])
                if (visible[var_of(l)] && !fixed[var_of(l)])
                    a.vars.push_back(var_of(l));
        }
        int nonempty = 0;
        for (auto &a : parts) {
            budget.charge(a.vars.size() + 1);
            if (!a.vars.empty() && ++nonempty > max_parts + 1)
                throw Decline{"too many local factors"};
            sort(a.vars.begin(), a.vars.end());
            a.vars.erase(unique(a.vars.begin(), a.vars.end()), a.vars.end());
            for (int v : a.vars)
                deg[v]++;
        }
        return true;
    }
    // The first stall returns control to the dispatcher. Retain the
    // partial schedule and the dependency counts. A bounded continuation
    // can then introduce roots without reprocessing earlier factors.
    struct Agenda {
        vector<int> pending, blocked, fans, exact;
        Projection done;
        vector<char> used;
        size_t part = 0;
        unsigned gate_scans = 0;
        bool stalled = false;

        explicit Agenda(const Solver &s)
            : pending(s.cs.size()), blocked(2 * s.n + 1), fans(2 * s.n + 1),
              exact(s.n + 1, -1), done(s.visible), used(s.cs.size()) {}
    };

    // A gate with both implication directions fixes its output even
    // when other uses of both signs block the one-sided schedule.
    void find_gates(const Part &part, Agenda &state, queue<int> &ready) {
        if (++state.gate_scans > 128 || part.steps.size() + part.roots.size() == part.hid.size())
            return;
        for (int i : part.rows) {
            const auto &row = cs[i];
            budget.charge(1 + row.size());
            if (state.pending[i] != 1 || row.size() < 3 || row.size() > 12)
                continue;
            // pending[i] counts the unassigned literals in this row.
            auto missing = std::find_if(row.begin(), row.end(), [&](int t) { return !state.done[var_of(t)]; });
            if (missing == row.end())
                throw Decline{"inconsistent dependency counts"};
            int l = *missing, v = var_of(l);
            if (state.exact[v] >= 0 || idx[v].size() > 64)
                continue;
            array<int, 12> matched;
            unsigned count = 0;
            for (int t : row) {
                if (t == l)
                    continue;
                budget.charge(idx[v].size() + 1);
                auto it = std::find_if(idx[v].begin(), idx[v].end(), [&](int j) {
                    const auto &c = cs[j];
                    return c.size() == 2 && ((c[0] == -l && c[1] == -t) || (c[1] == -l && c[0] == -t));
                });
                if (it == idx[v].end())
                    break;
                matched[count++] = *it;
            }
            if (count + 1 != row.size())
                continue;
            for (unsigned j = 0; j < count; ++j)
                state.used[matched[j]] = 1;
            state.exact[v] = i;
            ready.push(l);
        }
    }

    // Cut a cycle at an unassigned input that exposes many new forcing
    // clauses. Neither sign gets assumed and no clause is discharged.
    int choose_root(Part &part, const Agenda &state) {
        if (part.roots.size() == 16)
            throw Decline{"too many hidden roots"};
        budget.charge(part.hid.size());
        std::pair<size_t, size_t> best{};
        int root = 0;
        for (int v : part.hid) {
            if (state.done[v])
                continue;
            budget.charge(idx[v].size());
            size_t unlock = 0;
            for (int i : idx[v])
                unlock += state.pending[i] == 2;
            auto score = std::make_pair(unlock, idx[v].size());
            if (!root || score > best) {
                root = v;
                best = score;
            }
        }
        if (!root)
            throw Decline{"unresolved hidden input"};
        part.roots.push_back(root);
        return root;
    }

    // A literal is available if every clause containing it has only
    // assigned inputs besides that literal. It must be true if any such
    // clause would be false. Otherwise it can be set false without losing
    // an extension, since all its other occurrences have opposite polarity.
    // Prefer nonunit forcing clauses so sink pins become final checks.
    bool schedule(Agenda &state) {
        const bool allow_roots = state.stalled;
        for (; state.part < parts.size(); ++state.part) {
            auto &a = parts[state.part];
            queue<int> q, deferred;
            auto add = [&](int l) {
                if (!state.blocked[n + l])
                    (state.fans[n + l] ? q : deferred).push(l);
            };
            if (!state.stalled) {
                state.gate_scans = 0;
                for (int i : a.rows) {
                    budget.charge(1 + cs[i].size());
                    for (int l : cs[i])
                        if (!visible[var_of(l)])
                            state.pending[i]++;
                    for (int l : cs[i])
                        if (!visible[var_of(l)]) {
                            if (state.pending[i] >= 2)
                                state.blocked[n + l]++;
                            if (cs[i].size() > 1)
                                state.fans[n + l]++;
                        }
                }
                for (int v : a.hid) {
                    add(v);
                    add(-v);
                }
            }
            for (;;) {
                if (q.empty() && !state.stalled)
                    find_gates(a, state, q);
                state.stalled = false;
                const bool root = q.empty() && deferred.empty();
                int l = 0;
                if (root) {
                    if (a.steps.size() + a.roots.size() == a.hid.size())
                        break;
                    if (!allow_roots) {
                        state.stalled = true;
                        return false;
                    }
                    l = choose_root(a, state);
                } else {
                    auto &qq = q.empty() ? deferred : q;
                    l = qq.front();
                    qq.pop();
                }
                int v = var_of(l);
                if (state.done[v])
                    continue;
                if (state.exact[v] >= 0) {
                    const auto &def = cs[state.exact[v]];
                    if (find(def.begin(), def.end(), l) == def.end())
                        throw Decline{"gate orientation conflict"};
                }
                state.done[v] = 1;
                if (!root)
                    a.steps.push_back({l, {}});
                int d = root ? 0 : 1;
                for (int i : idx[v]) {
                    budget.charge(1 + cs[i].size());
                    if (--state.pending[i] == 1) {
                        for (int t : cs[i])
                            if (!state.done[var_of(t)]) {
                                state.blocked[n + t]--;
                                add(t);
                            }
                    } else if (!root && !state.pending[i] &&
                               (state.exact[v] >= 0 ? i == state.exact[v]
                                                    : find(cs[i].begin(), cs[i].end(), l) != cs[i].end())) {
                        state.used[i] = 1;
                        a.steps.back().defs.push_back(i);
                        for (int t : cs[i])
                            if (t != l)
                                d = max(d, 1 + depth[var_of(t)]);
                    }
                }
                depth[v] = d;
            }
            for (int i : a.rows)
                if (!state.used[i])
                    a.checks.push_back(i);
        }
        return true;
    }

    // Local BDD order puts the shared variables first, in a consistent
    // order across all factors. The private suffix follows gate depth.
    Ref relation(const Part &a, Bdd &b, vector<int> &order, bool global, bool roots_first = false) {
        vector<Ref> vals(n + 1);
        if (!roots_first) order = a.vars;
        if (global) {
            // Visit the recovered definition graph in depth-first order so
            // inputs of a local subcircuit stay close under renumbering.
            vector<int> step_of(n + 1, -1), pending;
            for (int i = 0; i < int(a.steps.size()); i++)
                step_of[var_of(a.steps[i].lit)] = i;
            for (int c : a.checks)
                for (int l : cs[c])
                    pending.push_back(var_of(l));
            vector<uint8_t> seen(n + 1);
            order.clear();
            while (!pending.empty()) {
                budget.charge();
                int v = pending.back();
                pending.pop_back();
                if (seen[v] || fixed[v])
                    continue;
                seen[v] = 1;
                if (visible[v])
                    order.push_back(v);
                else if (step_of[v] >= 0)
                    for (int i : a.steps[step_of[v]].defs)
                        for (int l : cs[i])
                            pending.push_back(var_of(l));
            }
            for (int x : a.vars)
                if (!seen[x])
                    order.push_back(x);
        } else if (!roots_first) {
            stable_sort(order.begin(), order.end(), [&](int x, int y) {
                if ((deg[x] > 1) != (deg[y] > 1))
                    return deg[x] > 1;
                return deg[x] > 1 && level[x] < level[y];
            });
        }
        for (int v = 1; v <= n; v++)
            vals[v] = fixed[v] > 0;
        for (unsigned i = 0; i < order.size(); i++)
            vals[order[i]] = b.variable(i + (roots_first ? unsigned(a.roots.size()) : 0));
        for (unsigned i = 0; i < a.roots.size(); i++)
            vals[a.roots[i]] = b.variable(i + (roots_first ? 0 : unsigned(order.size())));
        auto eval = [&](int c, int skip) {
            budget.charge(1 + cs[c].size());
            Ref r = Bdd::False;
            for (int l : cs[c])
                if (l != skip) {
                    Ref x = vals[var_of(l)];
                    r = b.lor(r, l < 0 ? b.lnot(x) : x);
                }
            return r;
        };
        for (auto &s : a.steps) {
            Ref r = Bdd::True;
            for (int i : s.defs)
                r = b.land(r, eval(i, s.lit));
            vals[var_of(s.lit)] = s.lit > 0 ? b.lnot(r) : r;
            if (b.over())
                throw Decline{"bdd limit in gates"};
        }
        Ref root = 1;
        for (int i : a.checks) {
            root = b.land(root, eval(i, 0));
            if (b.over())
                throw Decline{"bdd limit in checks"};
        }
        return root;
    }

    Ref compile(const Part &a, Bdd &b, vector<int> &order, bool global) {
        if (a.roots.empty())
            return relation(a, b, order, global);
        Bdd aux(uint32_t(a.vars.size() + a.roots.size()), 524288, budget);
        Ref root = relation(a, aux, order, global);
        if (aux.over())
            throw Decline{"hidden-root relation limit"};
        Ref result = b.project_prefix(aux, root);
        if (b.over())
            throw Decline{"hidden-root projection limit"};
        return result;
    }

    vector<char> flip, sat;
    int cap = -1;
    // Guess a polarity for each variable and sample one assignment of
    // each Hamming weight. Accept the guessed function only if rebuilding
    // its complete BDD gives exactly the original canonical root.
    void symmetry(Bdd &b, Ref f, const vector<int> &xs) {
        // Find an accepting assignment and a pivot whose flip rejects it.
        // For an at-most-k or exactly-k constraint, flipping a second bit
        // repairs the assignment exactly when the two oriented bits differ.
        // This recovers signed inputs even at a balanced exact cardinality.
        // For any other function these probes are only a guess.
        if (f > 1) {
            vector<uint8_t> point(nv);
            Ref r = f;
            int pivot = 0;
            while (r > 1) {
                pivot = int(b.level(r));
                point[pivot] = b.high(r) > 1 || b.low(r) == 0;
                r = point[pivot] ? b.high(r) : b.low(r);
            }
            for (int j = 0; j < nv; j++) {
                budget.charge(nv + 1);
                bool opposite = false;
                if (j != pivot) {
                    Ref t = f;
                    while (t > 1) {
                        int p = int(b.level(t));
                        t = (point[p] ^ (p == pivot) ^ (p == j)) ? b.high(t) : b.low(t);
                    }
                    opposite = t;
                }
                flip[xs[j]] = point[j] ^ opposite;
            }
        }
        for (int ones = 0; ones <= nv; ones++) {
            budget.charge(nv + 1);
            Ref t = f;
            while (t > 1) {
                int p = b.level(t);
                bool bit = (p < ones) ^ flip[xs[p]];
                t = bit ? b.high(t) : b.low(t);
            }
            sat.push_back(t);
            if (t)
                cap = ones;
        }
        vector<Ref> row(sat.begin(), sat.end());
        for (int i = nv - 1; i >= 0; i--) {
            budget.charge(i + 1);
            Ref x = b.variable(i);
            for (int j = 0; j <= i; j++)
                row[j] = b.ite(x, row[j + !flip[xs[i]]], row[j + flip[xs[i]]]);
        }
        if (row[0] != f || b.over())
            throw Decline{"asymmetric"};
        // Complement all inputs if the reversed polynomial has lower degree.
        int first = int(find(sat.begin(), sat.end(), 1) - sat.begin());
        if (cap >= 0 && nv - first < cap) {
            for (int v : xs)
                flip[v] = !flip[v];
            std::reverse(sat.begin(), sat.end());
            cap = nv - first;
        }
    }

    // Prefix levels are separator variables shared across local factors.
    // The remaining levels of each factor are summed independently.
    struct Node {
        int level;
        Ref low, high;
    };
    vector<Node> nodes;
    vector<mpz_class> terminal, binom;
    // In addition to the BDD limit, bound the number of large packed
    // coefficients present at once, including private suffix memo entries.
    size_t coefficient_bytes() const { return 64 + (step ? bits : size_t(nv) + 1) / 8; }
    void check_memory(size_t extra) const {
        if (nodes.size() > 1800000 || (terminal.size() + extra) * coefficient_bytes() > (144u << 20))
            throw Decline{"projected table limit"};
    }
    vector<int> level;
    int shared = 0, step = 0;
    size_t bits = 0;
    void truncate(mpz_class &x) {
        if (step)
            mpz_fdiv_r_2exp(x.get_mpz_t(), x.get_mpz_t(), bits);
    }
    void scale(mpz_class &x, int count) {
        if (!count)
            return;
        if (!step)
            x <<= count;
        else {
            x *= binom[count];
            truncate(x);
        }
    }
    // Each private suffix is summed as a scalar or as a generating
    // polynomial by Hamming weight when a global bound is present. We
    // store coefficients through degree cap in radix 2^(nv+1). No carry
    // can occur: each coefficient counts assignments to at most nv bits.
    // At separators, the resulting polynomials become weighted leaves.
    Ref summarize(Bdd &b, Ref root, const vector<int> &xs) {
        int k = 0;
        for (int x : xs)
            if (deg[x] > 1)
                k++;
        vector<int> id(b.size(), -1);
        vector<mpz_class> poly;
        auto hist = [&](auto &self, Ref f) -> const mpz_class & {
            if (id[f] >= 0)
                return poly[id[f]];
            budget.charge();
            mpz_class val;
            if (f <= 1)
                val = f;
            else {
                int p = b.level(f);
                Ref lo = b.low(f), hi = b.high(f);
                if (flip[xs[p]])
                    std::swap(lo, hi);
                val = self(self, lo);
                scale(val, b.level(lo) - p - 1);
                mpz_class h = self(self, hi);
                scale(h, b.level(hi) - p - 1);
                val += h << step;
                truncate(val);
            }
            check_memory(1 + poly.size());
            id[f] = int(poly.size());
            poly.push_back(std::move(val));
            return poly.back();
        };
        // BDD references are dense. One slot per node avoids a separate
        // hash entry per visited prefix, and makes memory use predictable.
        vector<Ref> done(b.size(), UINT32_MAX);
        auto make = [&](auto &self, Ref f) -> Ref {
            if (done[f] != UINT32_MAX)
                return done[f];
            int p = b.level(f);
            Ref r;
            if (p >= k) {
                mpz_class val = hist(hist, f);
                scale(val, p - k);
                if (val == 0)
                    r = 1;
                else if (val == 1)
                    r = 0;
                else {
                    r = nodes.size();
                    nodes.push_back({shared, Ref(terminal.size()), 0});
                    terminal.push_back(std::move(val));
                }
            } else {
                budget.charge();
                Ref lo = self(self, b.low(f)), hi = self(self, b.high(f));
                if (flip[xs[p]])
                    std::swap(lo, hi);
                if (lo == hi)
                    r = lo;
                else {
                    r = nodes.size();
                    nodes.push_back({level[xs[p]], lo, hi});
                }
            }
            check_memory(poly.size());
            done[f] = r;
            return r;
        };
        return make(make, root);
    }
    using Key = array<Ref, max_parts>;
    int m = 0;
    size_t calls = 0;
    // Traverse all factors in lockstep. Pull terminal weights and skipped
    // variables out of the memo key. The remaining node tuple determines
    // the next level and the entire suffix product. A collision replaces an
    // entry only after a full-key comparison.
    template <class Num> Num contract(Key start) {
        struct Entry {
            Key key{};
            Num val{};
            int room = -1;
        };
        size_t slots = 1u << 20;
        while (slots > 1024 && (uint64_t(slots) * (64 + 2 * coefficient_bytes()) > (128u << 20) ||
                                (2 * shared < 32 && slots > size_t(1u << min(20, shared + 1)))))
            slots /= 2;
        vector<Entry> cache(slots);
        vector<Num> coeff;
        if constexpr (!std::is_same_v<Num, mpz_class>) {
            // In the native path even the unconditioned assignment count
            // 2^nv fits in one word of the selected type.
            coeff.reserve(terminal.size());
            for (const auto &v : terminal) {
                Num word = 0;
                mpz_export(&word, nullptr, 1, sizeof(word), 0, 0, v.get_mpz_t());
                coeff.push_back(word);
            }
        }
        auto multiply = [&](Num &x, const Num &y) {
            x *= y;
            if constexpr (std::is_same_v<Num, mpz_class>)
                truncate(x);
        };
        auto visit = [&](auto &self, Key a, int prev, int room) -> Num {
            // Charge node visits and a fixed number of 64-bit chunks
            // for the maximum polynomial width, independent of GMP limbs.
            budget.charge(1 + m + (bits + 63) / 64);
            calls++;
            int p = shared;
            Num factor = 1;
            for (int j = 0; j < m; j++)
                if (a[j]) {
                    auto &e = nodes[a[j]];
                    if (e.level == shared) {
                        if (a[j] == 1)
                            return 0;
                        if constexpr (std::is_same_v<Num, mpz_class>)
                            multiply(factor, terminal[e.low]);
                        else
                            multiply(factor, coeff[e.low]);
                        a[j] = 0;
                    } else
                        p = min(p, e.level);
                }
            if constexpr (std::is_same_v<Num, mpz_class>)
                scale(factor, p - prev);
            else
                factor <<= p - prev;
            if (p == shared)
                return factor;
            // A high edge contributes one to the signed Hamming weight.
            // Degrees are nonnegative, so a prefix already at the global
            // cap can only use low edges. Private and skipped variables
            // remain in the polynomial. Their final contribution can only
            // make this bound tighter. Memoize the remaining allowance,
            // merging all nonbinding bounds for the same suffix.
            room = min(room, shared - p);
            uint64_t hash = uint64_t(room);
            for (int j = 0; j < m; j++)
                hash = (hash + a[j]) * 0x9E3779B97F4A7C15ULL;
            auto &e = cache[(hash ^ (hash >> 32)) & (cache.size() - 1)];
            if (a != e.key || room != e.room) {
                Key lo = a, hi = a;
                for (int j = 0; j < m; j++) {
                    const Node &u = nodes[a[j]];
                    if (u.level == p) {
                        lo[j] = u.low;
                        hi[j] = u.high;
                    }
                }
                Num l = self(self, lo, p + 1, room);
                Num h = room ? self(self, hi, p + 1, room - 1) : Num(0);
                if constexpr (std::is_same_v<Num, mpz_class>) {
                    l += h << step;
                    truncate(l);
                } else
                    l += h;
                e.key = a;
                e.room = room;
                e.val = std::move(l);
            }
            multiply(factor, e.val);
            return factor;
        };
        return visit(visit, start, 0, step ? cap : shared);
    }
    // Minimize the number of partially visited factors at the next
    // separator level. The order affects cost only.
    void plan(int glob) {
        vector<int> rest;
        level.assign(n + 1, -1);
        for (int v = 1; v <= n; v++)
            if (deg[v] > 1)
                rest.push_back(v);
        shared = int(rest.size());
        if (shared > 40)
            throw Decline{"wide separator"};
        // Break ties by downstream depth in the largest local factors.
        vector<uint64_t> score(n + 1);
        vector<int> first(n + 1, INT_MAX);
        for (int g = 0; g < int(parts.size()); g++)
            if (g != glob) {
                auto &a = parts[g];
                for (const auto &s : a.steps)
                    for (int c : s.defs) {
                        budget.charge(cs[c].size() + 1);
                        for (int l : cs[c])
                            if (visible[var_of(l)])
                                first[var_of(l)] = min(first[var_of(l)], depth[var_of(s.lit)]);
                    }
                // Keep the depth order of private inputs. The later
                // stable sort places shared inputs ahead of this suffix.
                if (a.vars.size() <= max_local_vars)
                    stable_sort(a.vars.begin(), a.vars.end(), [&](int x, int y) { return first[x] > first[y]; });
                for (int x : a.vars) {
                    if (first[x] != INT_MAX)
                        score[x] += uint64_t(first[x]) * a.rows.size() * a.rows.size();
                    first[x] = INT_MAX;
                }
            }
        while (!rest.empty()) {
            budget.charge(1 + rest.size() * nv);
            int best = INT_MAX, sel = 0;
            for (int x : rest) {
                int cost = 0;
                for (int g = 0; g < (int)parts.size(); g++)
                    if (g != glob) {
                        auto &xs = parts[g].vars;
                        int seen = 0, total = 0;
                        for (int v : xs)
                            if (deg[v] > 1) {
                                total++;
                                seen += v == x || level[v] >= 0;
                            }
                        if (seen && seen < total)
                            cost += 100 + min(seen, int(xs.size()) - seen);
                    }
                if (cost < best || (cost == best && score[x] > score[sel])) {
                    best = cost;
                    sel = x;
                }
            }
            level[sel] = shared - int(rest.size());
            rest.erase(find(rest.begin(), rest.end(), sel));
        }
    }
    mpz_class solve(string &detail) {
        int glob = -1;
        flip.assign(n + 1, 0);
        int factors = 0;
        for (int g = 0; g < int(parts.size()); g++) {
            const auto &a = parts[g];
            if (!a.vars.empty())
                factors++;
            if (int(a.vars.size()) == nv && nv > 0)
                glob = g;
        }
        if (factors < 2)
            glob = -1;
        if (factors - (glob >= 0) > max_parts)
            throw Decline{"too many local factors"};

        if (glob >= 0) {
            auto &a = parts[glob];
            vector<int> order;
            Bdd b(nv, 3000000, budget);
            auto root = compile(a, b, order, true);
            symmetry(b, root, order);
            for (int x : a.vars)
                deg[x]--;
            if (cap < 0)
                return 0;
            if ((cap + 1) * (nv + 1) > 16384)
                throw Decline{"wide polynomial"};
            step = nv + 1;
            bits = size_t(cap + 1) * step;
            binom.push_back(1);
            for (int i = 1; i <= nv; i++) {
                mpz_class v = binom.back() + (binom.back() << step);
                truncate(v);
                binom.push_back(std::move(v));
            }
        }
        plan(glob);
        int unused = 0;
        for (int v = 1; v <= n; v++)
            if (visible[v] && !fixed[v] && !deg[v])
                unused++;
        detail = "projected witnesses, " + std::to_string(factors) +
                 (factors == 1 ? " factor, " : " factors, ") + std::to_string(shared) +
                 (shared == 1 ? " shared variable" : " shared variables");
        size_t roots = 0;
        for (const auto &a : parts)
            roots += a.roots.size();
        if (roots)
            detail += ", hidden roots " + std::to_string(roots);
        if (step)
            detail += ", highest accepted Hamming weight " + std::to_string(cap);
        nodes = {{shared, 0, 0}, {shared, 1, 0}};
        terminal = {1, 0};
        Key start{};
        for (int g = 0; g < (int)parts.size(); g++) {
            if (g == glob)
                continue;
            auto &a = parts[g];
            vector<int> order;
            budget.charge();
            if (a.vars.size() > max_local_vars && factors != 1)
                throw Decline{"wide local support"};
            Bdd b(uint32_t(a.vars.size()), 4000000, budget);
            auto root = compile(a, b, order, a.vars.size() > max_local_vars);
            if (!root)
                return 0;
            if (a.vars.empty())
                continue;

            start[m++] = summarize(b, root, order);
        }
        mpz_class v;
#if defined(__SIZEOF_INT128__)
        __extension__ typedef unsigned __int128 Native;
#else
        using Native = uint64_t;
#endif
        if (!step && nv < std::numeric_limits<Native>::digits) {
            Native count = contract<Native>(start);
            mpz_import(v.get_mpz_t(), 1, 1, sizeof(count), 0, 0, &count);
        } else
            v = contract<mpz_class>(start);
        scale(v, unused);
        detail += ", " + std::to_string(calls) + " product visits";
        if (!step)
            return v;
        mpz_class total = 0;
        for (int i = 0; i <= cap; i++) {
            mpz_class c;
            mpz_fdiv_r_2exp(c.get_mpz_t(), v.get_mpz_t(), step);
            if (sat[i])
                total += c;
            v >>= step;
        }
        return total;
    }
};

} // namespace

std::optional<mpz_class> count_projected(unsigned variables, const Clauses &clauses,
                                         const Projection &visible, Budget &budget, std::string &detail) {
    if (!within_limits(variables, clauses) || visible.size() != variables + 1 || visible[0])
        return {};
    const bool wide = std::count_if(visible.begin(), visible.end(), [](uint8_t v) { return v != 0; }) > 384;
    if (wide && variables > projected_cuts::max_variables)
        return {};
    bool long_rows = false, tried_cuts = false;
    auto cuts = [&]() -> Result {
        tried_cuts = true;
        try {
            string method;
            auto result = budget.limited(24'000'000, [&](Budget &b) {
                return projected_cuts::count(variables, clauses, visible, b, method);
            });
            if (result)
                detail = std::move(method);
            return result;
        } catch (const OutOfBudget &) {
        } catch (const std::bad_alloc &) {
        }
        return {};
    };
    try {
        budget.charge();
        for (const auto &c : clauses) {
            budget.charge(1 + c.size());
            long_rows |= c.size() > 4;
            for (int t : c)
                if (!t || t < -int(variables) || t > int(variables))
                    return {};
        }
        if (wide) {
            detail = "wide projected support";
            return cuts();
        }
        Solver solver(variables, visible, budget);
        if (!solver.init(clauses)) {
            detail = "conflicting visible units or empty clause";
            return mpz_class(0);
        }
        // Release scheduling arrays before allocating BDDs and histograms.
        std::optional<Solver::Agenda> agenda(std::in_place, solver);
        if (solver.schedule(*agenda)) {
            agenda.reset();
            return solver.solve(detail);
        }

        // Wide clauses often join otherwise disjoint blocks. With only
        // short clauses, finish the stalled witness schedule first.
        if (long_rows)
            if (auto z = cuts())
                return z;
        try {
            return budget.limited(12'000'000, [&](Budget &) {
                solver.schedule(*agenda);
                agenda.reset();
                return solver.solve(detail);
            });
        } catch (const OutOfBudget &) {
            detail = "projected witness work limit";
        }
    } catch (const Decline &d) {
        detail = d.why;
    } catch (const std::bad_alloc &) {
        detail = "projected memory limit";
    }
    return tried_cuts ? Result{} : cuts();
}

// Retry a single stalled factor with hidden roots first. Co-occurrence
// groups concern only visible bits. Hidden paths can still join the
// groups, so this is a variable order, not an independence assumption.
std::optional<mpz_class> count_grouped_projection(unsigned n, const Clauses &rows,
                                                 const Projection &visible, Budget &b, string &detail) {
    if (!n || n > 2048 || rows.size() > 8192 || visible.size() != n + 1 || visible[0]) return {};
    b.charge(n);
    auto inputs = std::count_if(visible.begin(), visible.end(), [](auto v) { return v != 0; });
    if (inputs > Solver::max_local_vars || inputs < 5) return {};
    for (const auto &row : rows) {
        b.charge(1 + row.size());
        for (int l : row)
            if (!l || l < -int(n) || l > int(n)) return {};
    }
    try {
        Solver s(n, visible, b);
        if (!s.init(rows) || s.parts.size() != 1) return {};
        const auto &a = s.parts.front();
        DisjointSets groups(n + 1);
        vector<unsigned> degree(n + 1), size(n + 1), first(n + 1, n + 1);
        for (const auto &row : s.cs) {
            b.charge(1 + row.size());
            int lead = 0;
            for (int l : row) {
                int x = var_of(l);
                if (visible[x] && !s.fixed[x]) {
                    ++degree[x];
                    if (lead) groups.join(x, lead);
                    lead = x;
                }
            }
        }
        unsigned blocks = 0;
        for (int x : a.vars) {
            unsigned g = groups.find(x);
            if (++size[g] == 2) ++blocks;
            first[g] = min(first[g], unsigned(x));
        }
        if (blocks < 2 || find(size.begin(), size.end(), 1u) == size.end()) return {};
        Solver::Agenda agenda(s);
        if (s.schedule(agenda)) return {}; // No hidden roots required.
        // On the second pass the stalled schedule can introduce roots.
        if (!s.schedule(agenda) || a.roots.empty() || a.roots.size() > 8) return {};

        // A singleton that reaches just one nontrivial group via
        // a hidden variable is a private control. Place it next to
        // that group. Controls reaching several groups stay first.
        vector<unsigned> neighbour(n + 1), block(n + 1);
        auto link = [&](unsigned &x, unsigned g) {
            if (g) x = x && x != g ? n + 1 : g;
        };
        for (const auto &row : s.cs) {
            b.charge(1 + 2 * row.size());
            unsigned g = 0;
            for (int l : row) {
                unsigned v = var_of(l);
                if (visible[v] && !s.fixed[v]) {
                    unsigned h = groups.find(v);
                    if (size[h] > 1) g = h;
                }
            }
            if (g)
                for (int l : row)
                    if (!visible[var_of(l)]) link(neighbour[var_of(l)], g);
        }
        for (const auto &row : s.cs) {
            b.charge(1 + 2 * row.size());
            unsigned g = 0;
            for (int l : row) link(g, neighbour[var_of(l)]);
            for (int l : row) {
                unsigned v = var_of(l);
                if (visible[v] && size[groups.find(v)] == 1) link(block[v], g);
            }
        }
        for (int x : a.vars) {
            if (!block[x] || block[x] > n) block[x] = groups.find(x);
        }
        auto order = a.vars;
        b.charge(16 * order.size());
        sort(order.begin(), order.end(), [&](int x, int y) {
            unsigned u = block[x], v = block[y];
            if (size[u] != size[v]) return size[u] < size[v];
            if (u != v) return first[u] < first[v];
            if ((u != groups.find(x)) != (v != groups.find(y))) return u != groups.find(x);
            return degree[x] == degree[y] ? x < y : degree[x] > degree[y];
        });
        const unsigned k = unsigned(a.roots.size());
        Bdd diagram(unsigned(order.size()) + k, 12'000'000, b, 1 << 20);
        Ref r = s.relation(a, diagram, order, false, true);
        // Existentially union the two cofactors at each surviving
        // prefix level. A skipped level already has identical cofactors.
        while (diagram.level(r) < k) {
            r = diagram.lor(diagram.low(r), diagram.high(r));
            if (diagram.over()) return {};
        }
        b.charge(diagram.size());
        detail = "grouped projection, roots " + std::to_string(k) +
                 ", BDD nodes " + std::to_string(diagram.size());
        // Bdd::count includes all k now-unused hidden prefix levels.
        mpz_class answer = diagram.count(r) >> k;
        return answer << (s.nv - int(order.size()));
    } catch (const Decline &) {
        return {};
    }
}

} // namespace GanakInt::circuit
