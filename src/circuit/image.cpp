// SPDX-License-Identifier: MIT
// Counting a CNF coupled through parity constraints. Variables occurring
// only in XORs are eliminated first. A separator of the remaining short
// constraints lets two enumerations meet on their boundary bits and XOR
// syndromes. The projected count is the size of the image of the join.
#include "image.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <map>
#include <numeric>
#include <unordered_map>
#include <unordered_set>

namespace GanakInt::circuit {
namespace {
struct Limit {};
struct Inconsistent {};
struct Row {
    Clause x; // positive, increasing
    bool rhs = false;
};
struct System {
    unsigned n = 0;
    Clauses clauses;
    std::vector<Row> equations;
    Clauses observations;
    unsigned free = 0;
    bool injective = false;
};

struct Basis {
    Budget &budget;
    std::vector<Row> rows;
    unsigned rank = 0;
    size_t entries = 0;
    Basis(unsigned n, Budget &b) : budget(b), rows(n + 1) {}

    // Insert if the leading variable is above stop. Otherwise leave the
    // reduced row in r. No pivot substitutions through the local CNF.
    bool insert(Row &r, int stop = 0) {
        Clause next;
        while (!r.x.empty() && r.x.back() > stop) {
            auto &p = rows[r.x.back()];
            if (p.x.empty()) {
                entries += r.x.size();
                if (entries > 4000000)
                    throw Limit{};
                p = std::move(r);
                ++rank;
                return true;
            }
            budget.charge(r.x.size() + p.x.size());
            next.clear();
            std::set_symmetric_difference(p.x.begin(), p.x.end(), r.x.begin(), r.x.end(),
                                          std::back_inserter(next));
            r.x.swap(next);
            r.rhs ^= p.rhs;
        }
        return false;
    }
};

// A family with a complete forbidden parity is an equation even if the
// opposite parity also has a few forbidden points. Keep those as clauses.
System extract(const Formula &input, const Projection &visible, Budget &budget) {
    std::map<Clause, std::vector<unsigned>> groups;
    std::vector<Row> eq;
    System s;
    for (const auto &cl : input.clauses) {
        budget.charge(cl.size() + 1);
        if (cl.size() > 16) {
            s.clauses.push_back(cl);
            continue;
        }
        Clause scope;
        unsigned point = 0;
        for (int l : cl) {
            point |= unsigned(l < 0) << scope.size();
            scope.push_back(var_of(l));
        }
        groups[scope].push_back(point);
    }
    for (auto &[scope, points] : groups) {
        budget.charge(points.size() + scope.size());
        const auto half = size_t(1) << (scope.size() - 1);
        size_t odd = 0;
        for (unsigned point : points)
            odd += std::popcount(point) & 1;
        int skip = -1;
        if (odd == half || points.size() - odd == half) {
            skip = int(odd == half);
            eq.push_back({scope, !skip});
        }
        for (unsigned point : points) {
            if ((std::popcount(point) & 1) == skip)
                continue;
            Clause cl;
            for (unsigned i = 0; i < scope.size(); ++i)
                cl.push_back(point >> i & 1 ? -scope[i] : scope[i]);
            s.clauses.push_back(std::move(cl));
        }
    }
    // Hidden definitions can simplify away the entire parity subsystem.
    // Finish small residuals directly with the same exact path join.
    if (eq.empty() && input.n > 16)
        throw Limit{};
    std::vector<int> index(input.n + 1);
    for (const auto &cl : s.clauses)
        for (int l : cl)
            index[var_of(l)] = -1;
    unsigned n = 0;
    for (unsigned i = 1; i <= input.n; ++i)
        if (index[i]) {
            index[i] = int(++n);
            if (visible[i])
                s.observations.push_back({int(n)});
        }
    s.n = n;
    if (n > 4096)
        throw Limit{};
    for (unsigned i = 1; i <= input.n; ++i)
        if (!index[i] && visible[i])
            index[i] = int(++n);
    const unsigned last_visible = n;
    for (unsigned i = 1; i <= input.n; ++i)
        if (!index[i])
            index[i] = int(++n);
    for (auto &cl : s.clauses)
        for (int &l : cl)
            l = l < 0 ? -index[-l] : index[l];

    // Pivots, in order: hidden XOR-only, visible XOR-only, then CNF
    // variables. For fixed visible nonpivots the visible pivot equations
    // are triangular. Two CNF assignments therefore give identical visible
    // outputs iff their contributions to all visible pivot rows agree.
    Basis basis(n, budget);
    for (Row &r : eq) {
        for (int &x : r.x)
            x = index[x];
        std::sort(r.x.begin(), r.x.end());
        if (!basis.insert(r, int(s.n))) {
            if (r.x.empty() && r.rhs)
                throw Inconsistent{};
            if (!r.x.empty())
                s.equations.push_back(std::move(r));
        }
    }
    for (unsigned i = s.n + 1; i <= last_visible; ++i) {
        const auto &x = basis.rows[i].x;
        if (x.empty())
            ++s.free;
        else {
            auto end = std::upper_bound(x.begin(), x.end(), int(s.n));
            if (end != x.begin())
                s.observations.emplace_back(x.begin(), end);
        }
    }

    // Only independent observations modulo the constraints matter. Keep
    // their original sparse forms for the join. Dependent rows may differ
    // by a constant, which cannot change equality of projected values.
    const unsigned before = basis.rank;
    for (auto r : s.equations)
        if (!basis.insert(r) && r.rhs)
            throw Inconsistent{};
    Clauses keep;
    for (auto &x : s.observations) {
        Row r{x};
        if (basis.insert(r))
            keep.push_back(std::move(x));
    }
    s.observations.swap(keep);
    s.injective = basis.rank - before == s.n;
    if (s.injective)
        s.observations.clear();
    return s;
}

struct Bits {
    uint64_t lo = 0, hi = 0;
    void set(unsigned bit) {
        if (bit >= 128)
            throw Limit{};
        (bit < 64 ? lo : hi) |= uint64_t(1) << (bit % 64);
    }
    Bits operator^(Bits b) const { return {lo ^ b.lo, hi ^ b.hi}; }
    bool operator==(const Bits &) const = default;
};
struct Hash {
    size_t operator()(Bits b) const {
        uint64_t x = b.lo ^ std::rotl(b.hi * 0xD6E8FEB86659FD93ULL, 27);
        x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
        x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
        return size_t(x ^ (x >> 31));
    }
};
struct Factor {
    Clause x;
    int rhs; // -1 for a clause, 0/1 for XOR
};

// Pick a narrow variable order using only short constraints. A long
// equation costs one parity bit during the join, regardless of its span.
Clause order_local(const std::vector<Factor> &local, unsigned n, Budget &budget) {
    std::vector<Clause> adj(n + 1);
    size_t pairs = 0;
    for (const auto &f : local) {
        if (f.x.size() > 32 || (pairs += f.x.size() * f.x.size()) > 4000000)
            throw Limit{};
        for (int l : f.x)
            for (int r : f.x)
                if (l != r)
                    adj[var_of(l)].push_back(var_of(r));
        budget.charge(f.x.size() * f.x.size());
    }
    for (auto &a : adj) {
        std::sort(a.begin(), a.end());
        a.erase(std::unique(a.begin(), a.end()), a.end());
    }
    for (auto &a : adj)
        std::stable_sort(a.begin(), a.end(), [&](int i, int j) { return adj[i].size() < adj[j].size(); });
    Clause best;
    uint64_t score = UINT64_MAX;
    auto layers = [&](int start) {
        std::vector<bool> seen(n + 1);
        Clause q;
        auto visit = [&](int x) {
            if (seen[x])
                return;
            size_t i = q.size();
            q.push_back(x);
            seen[x] = true;
            for (; i < q.size(); ++i) {
                int v = q[i];
                budget.charge(adj[v].size() + 1);
                for (int u : adj[v])
                    if (!seen[u]) {
                        seen[u] = true;
                        q.push_back(u);
                    }
            }
        };
        visit(start);
        if (q.empty())
            throw Limit{};
        int last = q.back();
        for (unsigned i = 1; i <= n; ++i)
            visit(int(i));
        for (unsigned k = 0; k < 2; ++k) {
            std::vector<unsigned> pos(n + 1), ends(n);
            for (unsigned i = 0; i < n; ++i)
                pos[q[i]] = i;
            uint64_t cost = 0;
            unsigned width = 0;
            for (unsigned i = 0; i < n; ++i) {
                unsigned end = i;
                for (int v : adj[q[i]])
                    end = std::max(end, pos[v]);
                ++ends[end];
                width = width + 1 - ends[i];
                cost += uint64_t(1) << std::min(width, 48u);
            }
            if (cost < score) {
                score = cost;
                best = q;
            }
            std::reverse(q.begin(), q.end());
        }
        return last;
    };
    for (unsigned i = 1; i <= n; i += std::max(1u, n / 5))
        layers(layers(int(i)));
    return best;
}

struct Label {
    Bits key, value;
    Label operator^(const Label &b) const { return {key ^ b.key, value ^ b.value}; }
};
struct Edge {
    unsigned from, to;
    Label label;
};
struct Node {
    uint64_t prefix = 0, suffix = 0;
    std::vector<unsigned> in, out;
};

// Build a layered DAG. Two prefixes share a node exactly when they agree
// on every variable still needed in a future local clause or short XOR.
// Distinct assignments remain distinct paths, including parallel edges.
class Paths {
    Budget &budget;
    std::vector<Node> nodes;
    std::vector<Edge> edges;
    Bits target;
    static constexpr uint64_t cap = uint64_t(1) << 45;

    void build(const Clause &order, const std::vector<Factor> &local, const std::vector<Label> &label) {
        const unsigned n = unsigned(order.size());
        std::vector<unsigned> pos(n + 1), last(n + 1);
        for (unsigned i = 0; i < n; ++i)
            last[order[i]] = pos[order[i]] = i;
        std::vector<std::vector<unsigned>> checks(n);
        for (unsigned k = 0; k < local.size(); ++k) {
            unsigned j = 0;
            for (int l : local[k].x)
                j = std::max(j, pos[var_of(l)]);
            checks[j].push_back(k);
            for (int l : local[k].x)
                last[var_of(l)] = std::max(last[var_of(l)], j);
        }
        std::vector<uint64_t> bit(n + 1), drop(n);
        uint64_t alive = 0;
        // A local limit can end this attempt partway through a layer or
        // the later join. Visit states and edges in discovery order so
        // the work left for other methods is independent of hash layout.
        std::vector<std::pair<uint64_t, unsigned>> layer{{0, 0}}, next;
        std::unordered_map<uint64_t, unsigned> index;
        nodes.emplace_back().prefix = 1;
        for (unsigned i = 0; i < n; ++i) {
            int v = order[i];
            if (~alive == 0)
                throw Limit{};
            bit[v] = (~alive) & (alive + 1);
            drop[last[v]] |= bit[v];
            alive = (alive | bit[v]) & ~drop[i];
            struct Check {
                uint64_t mask, negative;
                int rhs;
            };
            std::vector<Check> test;
            for (unsigned k : checks[i]) {
                Check c{0, 0, local[k].rhs};
                for (int l : local[k].x) {
                    c.mask |= bit[var_of(l)];
                    if (l < 0)
                        c.negative |= bit[-l];
                }
                test.push_back(c);
            }
            next.clear();
            index.clear();
            for (auto [bits, from] : layer) {
                budget.charge(1 + test.size());
                for (int b = 0; b < 2; ++b) {
                    uint64_t state = bits | (b ? bit[v] : 0);
                    bool ok = true;
                    for (auto c : test) {
                        auto masked = state & c.mask;
                        if (c.rhs < 0 ? masked == c.negative : (std::popcount(masked) & 1) != c.rhs) {
                            ok = false;
                            break;
                        }
                    }
                    if (!ok)
                        continue;
                    auto [it, added] = index.emplace(state & alive, unsigned(nodes.size()));
                    if (added) {
                        if (nodes.size() >= 300000)
                            throw Limit{};
                        next.emplace_back(it->first, it->second);
                        nodes.emplace_back();
                    }
                    unsigned to = it->second;
                    nodes[to].prefix = std::min(cap, nodes[to].prefix + nodes[from].prefix);
                    nodes[from].out.push_back(unsigned(edges.size()));
                    nodes[to].in.push_back(unsigned(edges.size()));
                    edges.push_back({from, to, b ? label[v] : Label{}});
                }
            }
            if (next.empty())
                throw Inconsistent{};
            layer.swap(next);
        }
        nodes.back().suffix = 1;
        for (auto it = edges.rbegin(); it != edges.rend(); ++it) {
            auto &num = nodes[it->from].suffix;
            num = std::min(cap, num + nodes[it->to].suffix);
        }
    }

    // Walk either side of a cut edge. Long runs with no branching are
    // collapsed here to keep the stack bounded.
    template <bool forward, class Emit> void enumerate(unsigned i, Label label, Emit &emit) {
        for (;;) {
            budget.charge();
            const auto &adj = forward ? nodes[i].out : nodes[i].in;
            if (adj.empty()) {
                emit(label);
                return;
            }
            unsigned next = 0;
            Label step;
            bool found = false;
            for (unsigned k : adj) {
                const Edge &e = edges[k];
                unsigned j = forward ? e.to : e.from;
                if (forward && !nodes[j].suffix)
                    continue;
                if (found)
                    enumerate<forward>(j, label ^ e.label, emit);
                else {
                    next = j;
                    step = e.label;
                    found = true;
                }
            }
            if (!found)
                return;
            label = label ^ step;
            i = next;
        }
    }

public:
    explicit Paths(Budget &b) : budget(b) {}

    mpz_class join(const System &s, std::string &detail) {
        if (!s.n)
            return 1;
        if (s.observations.size() > 128 || s.n > 2048)
            throw Limit{};
        std::vector<Factor> local;
        for (const auto &cl : s.clauses)
            local.push_back({cl, -1});
        std::vector<Label> label(s.n + 1);
        unsigned bits = 0;
        for (const auto &r : s.equations) {
            if (r.x.size() <= 4)
                local.push_back({r.x, int(r.rhs)});
            else {
                if (r.rhs)
                    target.set(bits);
                for (int v : r.x)
                    label[v].key.set(bits);
                ++bits;
            }
        }
        for (unsigned i = 0; i < s.observations.size(); ++i)
            for (int v : s.observations[i])
                label[v].value.set(i);
        auto order = order_local(local, s.n, budget);
        build(order, local, label);
        const uint64_t paths = nodes.back().prefix;
        detail += " states " + std::to_string(nodes.size()) + " paths " + std::to_string(paths) +
                  " syndrome " + std::to_string(bits);
        budget.charge();
        if (!bits && s.injective && paths < cap)
            return integer(paths);
        if (paths >= cap)
            throw Limit{};

        // Number of prefixes is nondecreasing along a path. Every path
        // crosses the threshold exactly once. This balances enumeration
        // even for languages with very different branch densities.
        uint64_t threshold = 1;
        while (threshold * threshold < paths && threshold < 1000000)
            threshold *= 2;
        threshold = std::min<uint64_t>(threshold, 1000000);
        std::unordered_map<Bits, uint64_t, Hash> multiplicity;
        // Matching prefixes must also be visited in a fixed order when
        // the distinct-image limit cuts a range short.
        std::unordered_map<Bits, std::vector<Bits>, Hash> table;
        std::unordered_set<Bits, Hash> images;
        uint64_t total = 0, work = 0;
        for (const Edge &e : edges) {
            if (!nodes[e.to].suffix || nodes[e.from].prefix > threshold ||
                (nodes[e.to].prefix <= threshold && e.to + 1 != nodes.size()))
                continue;
            work += nodes[e.from].prefix + nodes[e.to].suffix;
            if (work > 30000000)
                throw Limit{};
            multiplicity.clear();
            table.clear();
            auto store = [&](Label a) {
                if (s.injective)
                    ++multiplicity[a.key];
                else
                    table[a.key].push_back(a.value);
            };
            auto match = [&](Label a) {
                Bits key = target ^ a.key;
                if (s.injective) {
                    auto p = multiplicity.find(key);
                    if (p != multiplicity.end())
                        total += p->second;
                } else {
                    auto it = table.find(key);
                    if (it == table.end())
                        return;
                    for (Bits value : it->second) {
                        budget.charge();
                        images.insert(a.value ^ value);
                        if (images.size() > 2000000 || ++total > 20000000)
                            throw Limit{};
                    }
                }
            };
            enumerate<false>(e.from, e.label, store);
            enumerate<true>(e.to, Label{}, match);
        }
        detail += " joined " + std::to_string(work) + " matches " + std::to_string(total);
        return integer(s.injective ? total : images.size());
    }
};
} // namespace

std::optional<mpz_class> count_image(const Formula &input, const Projection &visible, Budget &budget,
                                     std::string &detail) {
    if (visible.size() != input.n + 1)
        return {};
    try {
        Projection mask = visible;
        auto f = simplify(input, budget, &mask);
        if (f.unsatisfiable)
            return mpz_class(0);
        auto s = extract(f.formula, mask, budget);
        detail = "core " + std::to_string(s.n) + " equations " + std::to_string(s.equations.size()) +
                 " observations " + std::to_string(s.observations.size()) + " free " +
                 std::to_string(f.free + s.free);
        auto count = Paths(budget).join(s, detail);
        count <<= f.free + s.free;
        return count;
    } catch (const Inconsistent &) {
        return mpz_class(0);
    } catch (const Limit &) {
        return {};
    }
}
} // namespace GanakInt::circuit
