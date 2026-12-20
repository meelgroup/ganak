// SPDX-License-Identifier: MIT
#include "projected.hpp"
#include "bdd.hpp"
#include "disjoint_sets.hpp"
#include "projected_separators.hpp"

#include <algorithm>
#include <climits>
#include <array>
#include <queue>
#include <limits>
#include <type_traits>
#include <utility>
#include <unordered_map>

namespace GanakInt::circuit {
namespace {
using std::array;
using std::find;
using std::max;
using std::min;

using std::is_same;
using std::queue;
using std::sort;
using std::stable_sort;
using std::string;
using std::unique;
using std::unordered_map;
using std::vector;

using Ref = Bdd::Ref;
struct Decline {
    string why;
};
struct DependencyCycle {};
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
    // The small degree and width bounds limit work; this also handles
    // pure variables and unused AND, OR and XOR outputs.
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
            bool blocked = true;
            for (int i : idx[v]) {
                const auto &c = cs[i];
                if (c.empty())
                    continue;
                if (c.size() > 4) {
                    blocked = false;
                    break;
                }
                if (find(c.begin(), c.end(), v) == c.end())
                    continue;
                budget.charge(idx[v].size());
                for (int j : idx[v]) {
                    const auto &d = cs[j];
                    if (d.size() > 4) {
                        blocked = false;
                        break;
                    }
                    if (find(d.begin(), d.end(), -v) == d.end())
                        continue;
                    bool taut = false;
                    for (int t : c)
                        if (t != v && find(d.begin(), d.end(), -t) != d.end())
                            taut = true;
                    if (!taut) {
                        blocked = false;
                        break;
                    }
                }
                if (!blocked)
                    break;
            }
            if (!blocked)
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
        for (const auto &c : input)
            if (c.size() == 1 && visible[var_of(c[0])]) {
                int x = var_of(c[0]), d = c[0] < 0 ? -1 : 1;
                if (fixed[x] == -d)
                    return false;
                fixed[x] = d;
            }
        DisjointSets uf(n + 1);
        vector<int> lead;
        vector<int> marks(n + 1);
        for (const auto &c : input) {
            budget.charge(1 + c.size());
            // Preserve fixed inputs of gates here. Removing them could turn
            // an input definition into a unit indistinguishable from a pin.
            if (c.size() == 1 && visible[var_of(c[0])])
                continue;
            bool satisfied = false;
            Clause t;
            for (int l : c) {
                int v = var_of(l);
                if (marks[v] == -l) {
                    satisfied = true;
                    break;
                }
                if (marks[v])
                    continue;
                marks[v] = l;
                t.push_back(l);
            }
            for (int l : t)
                marks[var_of(l)] = 0;
            if (satisfied)
                continue;
            if (t.empty())
                return false;
            for (int l : t)
                if (!visible[var_of(l)])
                    idx[var_of(l)].push_back(int(cs.size()));
            cs.push_back(std::move(t));
        }
        peel();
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
            lead.push_back(h);
        }
        vector<int> part(n + 1, -1);
        for (int i = 1; i <= n; i++) {
            if (visible[i] && !fixed[i])
                nv++;
            if (visible[i] || idx[i].empty())
                continue;
            unsigned r = uf.find(i);
            if (part[r] < 0) {
                part[r] = parts.size();
                parts.emplace_back();
                if (parts.size() > 64)
                    throw Decline{"too many parts"};
            }
            parts[part[r]].hid.push_back(i);
        }
        for (unsigned i = 0; i < cs.size(); i++) {
            int p = part[uf.find(lead[i])];
            if (p < 0) {
                p = parts.size();
                parts.emplace_back();
                if (parts.size() > 64)
                    throw Decline{"too many parts"};
            }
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
    // A literal is available if every clause containing it has only
    // assigned inputs besides that literal. It must be true if any such
    // clause would be false. Otherwise it can be set false without losing
    // an extension, since all its other occurrences have opposite polarity.
    // Prefer nonunit forcing clauses so sink pins become final checks.
    void schedule(bool allow_roots) {
        vector<int> k(cs.size()), blocked(2 * n + 1), fans(2 * n + 1);
        Projection done = visible;
        vector<char> used(cs.size());
        vector<int> exact(n + 1, -1);
        for (auto &a : parts) {
            queue<int> q, deferred;
            auto add = [&](int l) {
                if (!blocked[n + l])
                    (fans[n + l] ? q : deferred).push(l);
            };
            for (int i : a.rows) {
                budget.charge(1 + cs[i].size());
                for (int l : cs[i])
                    if (!visible[var_of(l)])
                        k[i]++;
                for (int l : cs[i])
                    if (!visible[var_of(l)]) {
                        if (k[i] >= 2)
                            blocked[n + l]++;
                        if (cs[i].size() > 1)
                            fans[n + l]++;
                    }
            }
            for (int v : a.hid) {
                add(v);
                add(-v);
            }
            // Some encodings add the reverse direction of a gate. Such
            // occurrences block both one-sided choices. A long clause
            // l | a | ... and the binaries -l | -a for all its inputs
            // fix l exactly, irrespective of any uses of either sign.
            unsigned retries = 0;
            auto gates = [&]() {
                if (++retries > 128 || a.steps.size() + a.roots.size() == a.hid.size())
                    return;
                for (int i : a.rows) {
                    budget.charge(1 + cs[i].size());
                    if (k[i] != 1 || cs[i].size() < 3 || cs[i].size() > 12)
                        continue;
                    int l = 0;
                    for (int t : cs[i])
                        if (!done[var_of(t)])
                            l = t;
                    int v = var_of(l);
                    if (!l || exact[v] >= 0 || idx[v].size() > 64)
                        continue;
                    int matched[12];
                    unsigned count = 0;
                    for (int t : cs[i])
                        if (t != l) {
                            budget.charge(idx[v].size() + 1);
                            for (int j : idx[v]) {
                                const auto &c = cs[j];
                                if (c.size() == 2 &&
                                    ((c[0] == -l && c[1] == -t) || (c[1] == -l && c[0] == -t))) {
                                    matched[count++] = j;
                                    break;
                                }
                            }
                        }
                    if (count + 1 != cs[i].size())
                        continue;
                    for (unsigned j = 0; j < count; j++)
                        used[matched[j]] = 1;
                    exact[v] = i;
                    q.push(l);
                }
            };
            for (;;) {
                if (q.empty())
                    gates();
                const bool root = q.empty() && deferred.empty();
                int l = 0;
                if (root) {
                    if (a.steps.size() + a.roots.size() == a.hid.size())
                        break;
                    if (!allow_roots)
                        throw DependencyCycle{};
                    if (a.roots.size() == 16)
                        throw Decline{"too many hidden roots"};
                    // Cut a cycle at an unassigned input. Prefer one exposing
                    // many new forcing clauses. Neither sign gets assumed and
                    // no clause is discharged by this step.
                    std::pair<size_t, size_t> best{};
                    budget.charge(a.hid.size());
                    for (int u : a.hid) {
                        if (done[u])
                            continue;
                        budget.charge(idx[u].size());
                        size_t unlock = 0;
                        for (int i : idx[u])
                            unlock += k[i] == 2;
                        auto score = std::make_pair(unlock, idx[u].size());
                        if (!l || score > best) {
                            l = u;
                            best = score;
                        }
                    }
                    if (!l)
                        throw Decline{"unresolved hidden input"};
                    a.roots.push_back(l);
                } else {
                    auto &qq = q.empty() ? deferred : q;
                    l = qq.front();
                    qq.pop();
                }
                int v = var_of(l);
                if (done[v])
                    continue;
                if (exact[v] >= 0) {
                    const auto &def = cs[exact[v]];
                    if (find(def.begin(), def.end(), l) == def.end())
                        throw Decline{"gate orientation conflict"};
                }
                done[v] = 1;
                if (!root)
                    a.steps.push_back({l, {}});
                int d = root ? 0 : 1;
                for (int i : idx[v]) {
                    budget.charge(1 + cs[i].size());
                    if (--k[i] == 1) {
                        for (int t : cs[i])
                            if (!done[var_of(t)]) {
                                blocked[n + t]--;
                                add(t);
                            }
                    } else if (!root && !k[i] &&
                               (exact[v] >= 0 ? i == exact[v]
                                              : find(cs[i].begin(), cs[i].end(), l) != cs[i].end())) {
                        used[i] = 1;
                        a.steps.back().defs.push_back(i);
                        for (int t : cs[i])
                            if (t != l)
                                d = max(d, 1 + depth[var_of(t)]);
                    }
                }
                depth[v] = d;
            }
            for (int i : a.rows)
                if (!used[i])
                    a.checks.push_back(i);
        }
    }

    // Local BDD order puts the shared variables first, in a consistent
    // order across all factors. The private suffix follows gate depth.
    Ref relation(const Part &a, Bdd &b, vector<int> &order, bool global) {
        vector<Ref> vals(n + 1);
        vector<int> first(n + 1, INT_MAX);
        for (auto &s : a.steps)
            for (int i : s.defs)
                for (int l : cs[i]) {
                    int v = var_of(l);
                    if (visible[v])
                        first[v] = min(first[v], depth[var_of(s.lit)]);
                }
        order = a.vars;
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
        } else {
            stable_sort(order.begin(), order.end(), [&](int x, int y) {
                if ((deg[x] > 1) != (deg[y] > 1))
                    return deg[x] > 1;
                if (deg[x] > 1)
                    return level[x] < level[y];
                return first[x] > first[y];
            });
        }
        for (int v = 1; v <= n; v++)
            vals[v] = fixed[v] > 0;
        for (unsigned i = 0; i < order.size(); i++)
            vals[order[i]] = b.variable(i);
        for (unsigned i = 0; i < a.roots.size(); i++)
            vals[a.roots[i]] = b.variable(unsigned(order.size()) + i);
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
        // All hidden inputs are in the suffix. Every non-false reduced
        // subgraph there has a witness. Collapse the entire suffix before
        // counting or joining factors, including for hidden-only parts.
        budget.charge(aux.size());
        vector<Ref> memo(aux.size(), UINT32_MAX);
        auto project = [&](auto &self, Ref f) -> Ref {
            if (f <= Bdd::True)
                return f;
            if (aux.level(f) >= order.size())
                return Bdd::True;
            if (memo[f] == UINT32_MAX) {
                Ref lo = self(self, aux.low(f));
                Ref hi = self(self, aux.high(f));
                memo[f] = b.ite(b.variable(aux.level(f)), hi, lo);
            }
            return memo[f];
        };
        Ref result = project(project, root);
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
        unordered_map<Ref, Ref> done;
        auto make = [&](auto &self, Ref f) -> Ref {
            auto it = done.find(f);
            if (it != done.end())
                return it->second;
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
        Ref r = make(make, root);
        return r;
    }
    static constexpr int max_parts = 8;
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
        if constexpr (!is_same<Num, mpz_class>::value) {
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
            if constexpr (is_same<Num, mpz_class>::value)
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
                        if constexpr (is_same<Num, mpz_class>::value)
                            multiply(factor, terminal[e.low]);
                        else
                            multiply(factor, coeff[e.low]);
                        a[j] = 0;
                    } else
                        p = min(p, e.level);
                }
            if constexpr (is_same<Num, mpz_class>::value)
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
                if constexpr (is_same<Num, mpz_class>::value) {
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
        vector<int> rank, rest;
        level.assign(n + 1, -1);
        for (int v = 1; v <= n; v++)
            if (deg[v] > 1)
                rest.push_back(v);
        shared = int(rest.size());
        if (shared > 40)
            throw Decline{"wide separator"};
        // Break ties by downstream depth in the largest local factors.
        vector<unsigned long long> score(n + 1);
        for (int g = 0; g < int(parts.size()); g++)
            if (g != glob) {
                const auto &a = parts[g];
                vector<int> first(n + 1, INT_MAX);
                for (const auto &s : a.steps)
                    for (int c : s.defs) {
                        budget.charge(cs[c].size() + 1);
                        for (int l : cs[c])
                            if (visible[var_of(l)])
                                first[var_of(l)] = min(first[var_of(l)], depth[var_of(s.lit)]);
                    }
                for (int x : a.vars)
                    if (first[x] != INT_MAX)
                        score[x] += uint64_t(first[x]) * a.rows.size() * a.rows.size();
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
            level[sel] = rank.size();
            rank.push_back(sel);
            rest.erase(find(rest.begin(), rest.end(), sel));
        }
    }
    mpz_class solve(string &detail, bool allow_roots = false) {
        schedule(allow_roots);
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
            if (a.vars.size() > 96 && factors != 1)
                throw Decline{"wide local support"};
            Bdd b(uint32_t(a.vars.size()), 4000000, budget);
            auto root = compile(a, b, order, a.vars.size() > 96);
            if (!root)
                return 0;
            if (a.vars.empty())
                continue;

            if (m == max_parts)
                throw Decline{"too many parts"};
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
    bool cycle = false, long_rows = false;
    try {
        budget.charge();
        for (const auto &c : clauses) {
            budget.charge(1 + c.size());
            long_rows |= c.size() > 4;
            for (int t : c)
                if (!t || t < -int(variables) || t > int(variables))
                    return {};
        }
        if (!wide) {
            Solver solver(variables, visible, budget);
            if (!solver.init(clauses)) {
                detail = "conflicting visible units or empty clause";
                return mpz_class(0);
            }
            return solver.solve(detail);
        }
        detail = "wide projected support";
    } catch (const DependencyCycle &) {
        detail = "dependency cycle";
        cycle = true;
    } catch (const Decline &d) {
        detail = d.why;
    } catch (const std::bad_alloc &) {
        detail = "projected memory limit";
        return {};
    }

    // Keep retries bounded even when the caller supplied a large budget.
    // They share the original allowance, including work on failed attempts.
    auto retry = [&](uint64_t cap, auto run) {
        Budget sub(min(cap, budget.remaining()));
        std::optional<mpz_class> result;
        string info;
        try {
            result = run(sub, info);
        } catch (const Decline &) {
        } catch (const OutOfBudget &) {
        } catch (const std::bad_alloc &) {
        }
        budget.charge(sub.used());
        if (result)
            detail = std::move(info);
        return result;
    };
    auto cuts = [&]() {
        return retry(24'000'000, [&](Budget &b, string &s) {
            return projected_cuts::count(variables, clauses, visible, b, s);
        });
    };
    if (!cycle)
        return cuts();
    // Wide clauses often join otherwise disjoint blocks. With only short
    // clauses, try to recover the remaining hidden witnesses first.
    if (long_rows)
        if (auto z = cuts())
            return z;
    auto z = retry(12'000'000, [&](Budget &b, string &s) -> mpz_class {
        Solver solver(variables, visible, b);
        if (!solver.init(clauses))
            return 0;
        return solver.solve(s, true);
    });
    if (z || long_rows)
        return z;
    return cuts();
}

} // namespace GanakInt::circuit
