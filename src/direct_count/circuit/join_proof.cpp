// SPDX-License-Identifier: MIT

// Counts a circuit with a decision diagram over its inputs for each group of tests: first all together over the inputs that
// they share, then each over its own. Writes the count proof (rule `J`), which has only the order of the inputs. The checker,
// lean/Certify/Join.lean, builds the same diagrams.

#include "bdd.hpp"
#include "forward_circuit.hpp"

#include <array>
#include <climits>

namespace GanakInt::circuit {
namespace {

using namespace forward;
using Ref = Bdd::Ref;
constexpr size_t max_leaves = 400, max_groups = 32, max_tests = 4096, max_nodes = 4000000, max_memo = 1 << 20;

struct Group {
    std::vector<unsigned> tests;
    std::vector<int> depth; // of each input: least depth of a gate that reads it, -1 if not needed
    uint64_t gates = 0;
    std::vector<int> own = {}; // inputs that no other group needs

    size_t inputs() const { return depth.size() - size_t(std::count(depth.begin(), depth.end(), -1)); }
    bool covers(const Group &g) const {
        for (size_t i = 0; i < depth.size(); ++i)
            if (g.depth[i] >= 0 && depth[i] < 0) return false;
        return true;
    }
};

struct Join {
    const Circuit &c;
    std::vector<Group> groups;
    std::vector<int> order; // positions in c.leaves: the shared inputs, then those of each group
    size_t shared = 0;

    explicit Join(const Circuit &circuit) : c(circuit) {
        if (c.tests.empty() || c.tests.size() > max_tests) throw Decline{};
        std::vector<Group> all = cones();
        std::stable_sort(all.begin(), all.end(), [](const Group &a, const Group &b) { return a.inputs() > b.inputs(); });
        // The first may need all inputs, for example to bound how many are true. Then all are shared,
        // but still in the order that is good for the others.
        const bool whole = all[0].inputs() == c.leaves.size() && all.back().inputs() < c.leaves.size();
        for (Group &g : all) {
            const auto into = std::find_if(groups.begin() + (whole && !groups.empty()), groups.end(), [&](const Group &h) { return h.covers(g); });
            if (into != groups.end()) into->tests.push_back(g.tests[0]);
            else groups.push_back(std::move(g));
        }
        if (groups.size() > max_groups) throw Decline{};
        arrange(whole);
        if (whole) finish_early();
    }

    std::vector<Group> cones() const {
        std::vector<int> gate(c.size, -1), leaf(c.size, -1), depth(c.size);
        for (size_t i = 0; i < c.leaves.size(); ++i) leaf[c.leaves[i]] = int(i);
        for (const auto &[v, j] : c.order) {
            gate[v] = int(j);
            for (int x : c.gates[j].args)
                if (var_of(x) != v) depth[v] = std::max(depth[v], depth[var_of(x)] + 1);
        }
        std::vector<Group> r;
        std::vector<unsigned> seen(c.size);
        for (unsigned i : c.tests) {
            Group g{{i}, std::vector<int>(c.leaves.size(), -1)};
            std::vector<int> todo;
            auto need = [&](int v, int d) {
                if (leaf[v] >= 0) {
                    int &least = g.depth[size_t(leaf[v])];
                    least = least < 0 ? d : std::min(least, d);
                } else if (std::exchange(seen[v], i + 1) != i + 1)
                    todo.push_back(v);
            };
            for (int l : c.p.rows[i]) need(var_of(l), INT_MAX);
            while (!todo.empty()) {
                const int v = todo.back();
                todo.pop_back();
                ++g.gates;
                for (int x : c.gates[size_t(gate[v])].args)
                    if (var_of(x) != v) need(var_of(x), depth[v]);
            }
            c.budget.charge(c.leaves.size() + g.gates);
            r.push_back(std::move(g));
        }
        return r;
    }

    // As for the counter without a proof, see plan() in projected.cpp.
    void arrange(size_t first) {
        const size_t n = c.leaves.size();
        std::vector<int> users(n);
        std::vector<double> score(n);
        for (size_t g = first; g < groups.size(); ++g)
            for (size_t i = 0; i < n; ++i)
                if (const int d = groups[g].depth[i]; d >= 0) {
                    ++users[i];
                    if (d < INT_MAX) score[i] += double(d) * double(groups[g].gates) * double(groups[g].gates);
                }
        for (size_t i = 0; i < n; ++i) shared += users[i] > 1;
        std::vector<char> placed(n);
        while (order.size() < shared) {
            c.budget.charge(shared * n);
            size_t best = SIZE_MAX, pick = 0;
            for (size_t x = 0; x < n; ++x) {
                if (users[x] < 2 || placed[x]) continue;
                size_t cost = 0; // few groups of which only some shared inputs have a value
                for (size_t g = first; g < groups.size(); ++g) {
                    size_t seen = 0, total = 0;
                    for (size_t i = 0; i < n; ++i)
                        if (users[i] > 1 && groups[g].depth[i] >= 0) {
                            ++total;
                            seen += i == x || placed[i];
                        }
                    if (seen && seen < total) cost += 100 + std::min(seen, groups[g].inputs() - seen);
                }
                if (cost < best || (cost == best && score[x] > score[pick])) {
                    best = cost;
                    pick = x;
                }
            }
            placed[pick] = 1;
            order.push_back(int(pick));
        }
        for (size_t g = groups.size(); g-- > first;) // an input that no test needs goes to the last group
            for (size_t i = 0; i < n; ++i)
                if (!placed[i] && (groups[g].depth[i] >= 0 || users[i] == 0)) {
                    placed[i] = 1;
                    groups[g].own.push_back(int(i));
                }
        for (Group &g : groups) {
            std::stable_sort(g.own.begin(), g.own.end(), [&](int a, int b) { return g.depth[a] > g.depth[b]; });
            order.insert(order.end(), g.own.begin(), g.own.end());
        }
    }

    // All inputs are shared now. Those that only one group needs come as soon as all others that it needs have a value.
    void finish_early() {
        std::vector<char> placed(order.size());
        std::vector<int> r;
        const auto add = [&](int i) {
            placed[size_t(i)] = 1;
            r.push_back(i);
        };
        for (size_t at = 0; at <= shared; ++at) {
            for (Group &g : groups) {
                const auto waits = [&](size_t i) {
                    return g.depth[i] >= 0 && !placed[i] && std::find(g.own.begin(), g.own.end(), int(i)) == g.own.end();
                };
                bool ready = !g.own.empty();
                for (size_t i = 0; ready && i < placed.size(); ++i) ready = !waits(i);
                if (!ready) continue;
                for (int i : g.own) add(i);
                g.own.clear();
            }
            if (at < shared) add(order[at]);
        }
        order = std::move(r);
        shared = order.size();
    }

    void write(std::string &out) const {
        out += "J ";
        word(out, shared);
        word(out, std::min(22, 8 + int(std::bit_width(c.order.size())))); // size of the checker's tables
        word(out, groups.size());
        for (const Group &g : groups) {
            word(out, g.tests.size());
            word(out, g.own.size());
        }
        for (int i : order) word(out, c.leaves[size_t(i)]);
        out += "0\n";
        std::vector<Circuit::Op> ops;
        for (const auto &[v, j] : c.order) ops.push_back({2, v, j});
        for (size_t g = groups.size(); g--;) // the checker takes them from the last to the first
            for (size_t t = groups[g].tests.size(); t--;) ops.push_back({3, 0, groups[g].tests[t]});
        c.write(ops, out);
    }

    // The same as Bdd.lean does.
    using Key = std::array<Ref, max_groups>;
    struct Known {
        Key key{};
        size_t level = 0, end = 0;
        mpz_class count;
    };
    std::vector<Known> memo;

    static Key only(Ref r) {
        Key k;
        k.fill(Bdd::True);
        k[0] = r;
        return k;
    }

    mpz_class product(const Bdd &b, const Key &key) {
        mpz_class r = 1;
        size_t at = shared;
        for (size_t g = 0; g < groups.size(); ++g) {
            r *= walk(b, at, at + groups[g].own.size(), only(key[g]), false);
            at += groups[g].own.size();
        }
        return r;
    }

    mpz_class walk(const Bdd &b, const size_t from, const size_t end, const Key &key, const bool split) {
        c.budget.charge();
        const size_t stop = split ? shared : end;
        size_t l = stop;
        bool done = true;
        for (Ref r : key) {
            if (r == Bdd::False) return 0;
            if (r == Bdd::True) continue;
            done = false;
            l = std::min<size_t>(l, b.level(r));
        }
        if (l == stop) {
            if (!split && !done) throw Decline{};
            return (split ? product(b, key) : mpz_class(1)) << (stop - from);
        }
        uint64_t hash = l * 1009 + end;
        for (Ref r : key) hash = (hash ^ r) * 0x9E3779B97F4A7C15ULL;
        Known &k = memo[(hash ^ (hash >> 32)) % memo.size()];
        if (k.key != key || k.level != l || k.end != end) {
            Key lo = key, hi = key;
            for (size_t i = 0; i < key.size(); ++i)
                if (key[i] > Bdd::True && b.level(key[i]) == l) {
                    lo[i] = b.low(key[i]);
                    hi[i] = b.high(key[i]);
                }
            mpz_class r = walk(b, l + 1, end, lo, split);
            r += walk(b, l + 1, end, hi, split);
            k = {key, l, end, std::move(r)};
        }
        return k.count << (l - from);
    }

    mpz_class count() {
        Bdd b(uint32_t(order.size()), max_nodes, c.budget);
        std::vector<Ref> value(c.size);
        for (size_t i = 0; i < order.size(); ++i) value[c.leaves[size_t(order[i])]] = b.variable(uint32_t(i));
        auto of = [&](int l) { return l < 0 ? b.lnot(value[var_of(l)]) : value[var_of(l)]; };
        for (const auto &[v, j] : c.order) {
            const Gate &g = c.gates[j];
            Ref r = (g.out || g.rhs) && g.cubes.empty() ? Bdd::True : Bdd::False;
            for (const Clause &cube : g.cubes) {
                Ref all = Bdd::True;
                for (int l : cube) all = b.land(all, of(l));
                r = b.lor(r, all);
            }
            for (int l : g.args)
                if (!g.cubes.empty()) break;
                else if (g.out) r = b.land(r, of(l));
                else if (l != v) r = b.ite(value[l], b.lnot(r), r);
            value[v] = g.out < 0 ? b.lnot(r) : r;
            if (b.over()) throw Decline{};
        }
        Key roots;
        roots.fill(Bdd::True);
        for (size_t g = 0; g < groups.size(); ++g)
            for (unsigned i : groups[g].tests) {
                Ref r = Bdd::False;
                for (int l : c.p.rows[i]) r = b.lor(r, of(l));
                roots[g] = b.land(roots[g], r);
            }
        if (b.over()) throw Decline{};
        memo.resize(std::min(max_memo, 64 * b.size()));
        return walk(b, 0, order.size(), roots, true);
    }
};

} // namespace

std::optional<CountProof> prove_join(const Formula &f, const Projection *inputs, Budget &budget, std::string &detail) {
    Prover prover{budget, inputs, max_leaves, [](const Circuit &c, std::string &out) {
        Join join(c);
        join.write(out);
        return join.count();
    }, {}, {}};
    return prover.prove(f, "join", detail);
}

} // namespace GanakInt::circuit
