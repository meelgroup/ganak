// SPDX-License-Identifier: MIT

// Counts a circuit by trying all values of its inputs, many at a time, as forward.cpp does, and writes
// the count proof (rule `v`, checked by lean/Certify/Bulk.lean).

#include "forward_proof.hpp"
#include "../count_proof/problem.hpp"
#include "binary_clauses.hpp"
#include "truth_table.hpp"

#include <bit>
#include <cmath>
#include <map>
#include <numeric>

namespace GanakInt::circuit {
namespace {

using count_proof::Problem;
using count_proof::word;
using Word = uint64_t;
constexpr unsigned max_leaves = 64, max_inputs = 40, max_inner = 15;
// The checker compares the whole truth table of a gate with its clauses.
constexpr unsigned max_parity = 6;
constexpr uint64_t max_blocks = 1250000000; // of 8192 cases, times gates

struct Decline {};

struct Gate {
    int out = 0;       // an AND's output, 0 for a parity equation
    Clause args;       // an AND's inputs, the variables of a parity equation
    bool rhs = false;
    std::vector<uint32_t> help; // for an AND: the long clause, then one for each input
};

struct Circuit {
    const Problem &p;
    Budget &budget;
    size_t size;
    std::vector<Gate> gates;
    std::vector<std::pair<int, unsigned>> order; // variable, its gate
    std::vector<int> leaves;
    std::vector<unsigned> tests;

    Circuit(const Problem &q, Budget &b) : p(q), budget(b), size(size_t(q.vars.back()) + 1) {}

    void recover() {
        BinaryClauses pairs;
        std::map<Clause, std::map<unsigned, unsigned>> points;
        for (unsigned i = 0; i < p.rows.size(); ++i)
            if (p.rows[i].size() == 2) pairs.emplace(pair_key(p.rows[i][0], p.rows[i][1]), i);
        size_t entries = 0;
        for (unsigned i = 0; i < p.rows.size(); ++i) {
            const Clause &c = p.rows[i];
            budget.charge(c.size() * c.size() + 1);
            Clause sorted = c;
            std::sort(sorted.begin(), sorted.end(), [](int a, int b) { return var_of(a) < var_of(b); });
            if (std::adjacent_find(sorted.begin(), sorted.end(),
                                   [](int a, int b) { return var_of(a) == var_of(b); }) != sorted.end())
                continue;
            if (c.size() > 2)
                for (int x : c) {
                    Gate g{x, {}, false, {i}};
                    if (!prove_and(pairs, c, x, g.args, g.help)) continue;
                    entries += g.help.size();
                    if (entries > 2000000) throw Decline{};
                    gates.push_back(std::move(g));
                }
            if (c.size() < 2 || c.size() > max_parity) continue;
            const auto point = forbidden_point(sorted);
            points[sorted].emplace(*point, i);
        }
        for (const auto &[scope, rows] : points)
            for (int odd : {0, 1}) {
                Gate g{0, scope, !odd, {}};
                for (auto [bits, i] : rows)
                    if ((std::popcount(bits) & 1) == odd) g.help.push_back(i);
                if (g.help.size() == size_t(1) << (scope.size() - 1)) gates.push_back(std::move(g));
            }
    }

    void orient() {
        std::vector<std::vector<unsigned>> use(size);
        std::vector<int> missing, unknown;
        std::vector<char> known(size), candidate(size), covered(p.rows.size());
        for (unsigned j = 0; j < gates.size(); ++j) {
            const Gate &g = gates[j];
            if (g.out) candidate[var_of(g.out)] = 1;
            int id = 0;
            missing.push_back(int(g.args.size()) - !g.out);
            for (int x : g.args) {
                use[var_of(x)].push_back(j);
                if (!g.out) {
                    candidate[x] = 1;
                    id ^= x;
                }
            }
            unknown.push_back(id);
            budget.charge(g.args.size() + 1);
        }
        std::vector<int> queue;
        auto leaf = [&](int x) {
            if (leaves.size() >= max_leaves) throw Decline{};
            leaves.push_back(x);
            known[x] = 1;
            queue.push_back(x);
        };
        for (int x : p.vars)
            if (!candidate[x]) leaf(x);
        for (size_t head = 0; queue.size() < p.vars.size() || head < queue.size();) {
            if (head == queue.size()) {
                int best = 0;
                for (int x : p.vars)
                    if (!known[x] && (!best || use[x].size() > use[best].size())) best = x;
                budget.charge(p.vars.size());
                leaf(best);
            }
            const int x = queue[head++];
            budget.charge(use[x].size() + 1);
            for (unsigned j : use[x]) {
                const Gate &g = gates[j];
                if (!g.out) unknown[j] ^= x;
                if (--missing[j]) continue;
                const int v = g.out ? var_of(g.out) : unknown[j];
                if (known[v]) continue;
                known[v] = 1;
                queue.push_back(v);
                order.emplace_back(v, j);
                for (auto i : g.help) covered[i] = 1;
            }
        }
        for (unsigned i = 0; i < covered.size(); ++i)
            if (!covered[i]) tests.push_back(i);
    }

    // Gates that no test needs, each after those that read it.
    std::vector<int> unused() const {
        std::vector<char> live(size);
        for (unsigned i : tests)
            for (int l : p.rows[i]) live[var_of(l)] = 1;
        std::vector<int> r;
        for (size_t k = order.size(); k--;) {
            const auto [v, j] = order[k];
            if (!live[v])
                r.push_back(v);
            else
                for (int x : gates[j].args) live[var_of(x)] = 1;
        }
        return r;
    }
};

// The steps of the line. The inputs that are not tried in parallel come in between the gates.
struct Run {
    const Circuit &c;
    struct Op {
        int kind; // 1 input, 2 gate, 3 test
        int var;
        unsigned id;
    };
    std::vector<Op> ops;
    std::vector<int> inner;
    std::vector<std::vector<Word>> value;
    size_t words;
    Word total = 0;

    explicit Run(const Circuit &circuit) : c(circuit) {
        const unsigned n = unsigned(c.leaves.size());
        std::vector<Word> mask(c.size);
        std::vector<int> place(c.size, -1);
        for (unsigned i = 0; i < n; ++i) mask[c.leaves[i]] = Word(1) << i;
        std::vector<Word> cones;
        for (size_t k = 0; k < c.order.size(); ++k) {
            const auto [v, j] = c.order[k];
            for (int x : c.gates[j].args)
                if (var_of(x) != v) mask[v] |= mask[var_of(x)];
            place[v] = int(k);
            cones.push_back(mask[v]);
        }
        std::vector<std::vector<unsigned>> after(c.order.size() + 1); // the tests that gate k makes possible
        for (unsigned i : c.tests) {
            int last = -1;
            Word m = 0;
            for (int l : c.p.rows[i]) {
                last = std::max(last, place[var_of(l)]);
                m |= mask[var_of(l)];
            }
            after[last + 1].push_back(i);
            cones.push_back(m);
        }
        // The innermost input is set most often: take one that few gates need.
        const unsigned outer = n - std::min(n, max_inner);
        std::vector<int> picked;
        Word rest = n == 64 ? ~Word(0) : (Word(1) << n) - 1;
        for (unsigned k = 0; k < outer; ++k) {
            c.budget.charge(cones.size() * std::popcount(rest));
            std::vector<unsigned> cost(n);
            for (Word m : cones)
                for (Word r = m & rest; r; r &= r - 1) ++cost[std::countr_zero(r)];
            unsigned best = unsigned(std::countr_zero(rest));
            for (Word r = rest; r; r &= r - 1)
                if (cost[std::countr_zero(r)] < cost[best]) best = unsigned(std::countr_zero(r));
            rest &= ~(Word(1) << best);
            std::erase_if(cones, [&](Word m) { return m >> best & 1; });
            picked.push_back(int(best));
        }
        for (unsigned i = 0; i < n; ++i)
            if (rest >> i & 1) inner.push_back(c.leaves[i]);

        Word set = rest;
        double cost = 0, times = std::ldexp(1.0, std::max(0, int(inner.size()) - 13));
        std::vector<char> done(c.order.size()), tested(c.p.rows.size());
        for (;;) {
            const size_t before = ops.size();
            auto test = [&](unsigned slot) {
                for (unsigned i : after[slot]) {
                    if (tested[i]) continue;
                    Word m = 0;
                    for (int l : c.p.rows[i]) m |= mask[var_of(l)];
                    if (m & ~set) continue;
                    tested[i] = 1;
                    ops.push_back({3, 0, i});
                }
            };
            test(0);
            for (size_t k = 0; k < c.order.size(); ++k) {
                const auto [v, j] = c.order[k];
                if (!done[k] && !(mask[v] & ~set)) {
                    done[k] = 1;
                    ops.push_back({2, v, j});
                }
                if (done[k]) test(unsigned(k + 1));
            }
            c.budget.charge(c.order.size() + c.p.rows.size());
            cost += times * double(ops.size() - before);
            times *= 2;
            if (picked.empty()) break;
            ops.push_back({1, c.leaves[picked.back()], 0});
            set |= Word(1) << picked.back();
            picked.pop_back();
        }
        if (cost > double(max_blocks)) throw Decline{};
        c.budget.charge(uint64_t(cost));
    }

    void write(std::string &out) const {
        out += "v ";
        for (int v : inner) word(out, v);
        out += "0\n";
        for (const Op &op : ops) {
            word(out, op.kind);
            if (op.kind == 3) {
                word(out, op.id);
                continue;
            }
            word(out, op.var);
            if (op.kind == 1) continue;
            const Gate &g = c.gates[op.id];
            out += g.out < 0 ? "1 1 " : "0 1 ";
            if (g.out) {
                word(out, g.args.size());
                for (int l : g.args) count_proof::literal_form(out, l);
            } else {
                out += g.rhs ? "1 1 " : "1 0 ";
                for (int v : g.args)
                    if (v != op.var) word(out, v);
                out += "0 ";
            }
            word(out, g.help.size());
            for (auto i : g.help) word(out, i);
        }
        out += "0\n";
    }

    void search(size_t at, const std::vector<Word> &alive) {
        std::vector<Word> here = alive;
        for (; at < ops.size(); ++at) {
            const Op &op = ops[at];
            if (op.kind == 1) {
                value[op.var].assign(words, ~Word(0));
                search(at + 1, here);
                value[op.var].assign(words, 0);
            } else if (op.kind == 2) {
                const Gate &g = c.gates[op.id];
                auto &z = value[op.var];
                std::fill(z.begin(), z.end(), g.out || g.rhs ? ~Word(0) : 0);
                for (int l : g.args) {
                    if (!g.out && l == op.var) continue;
                    const auto &x = value[var_of(l)];
                    const Word flip = l < 0 ? ~Word(0) : 0;
                    if (g.out)
                        for (size_t w = 0; w < words; ++w) z[w] &= x[w] ^ flip;
                    else
                        for (size_t w = 0; w < words; ++w) z[w] ^= x[w];
                }
                if (g.out < 0)
                    for (Word &w : z) w = ~w;
            } else {
                Word any = 0;
                for (size_t w = 0; w < words; ++w) {
                    Word sat = 0;
                    for (int l : c.p.rows[op.id]) sat |= value[var_of(l)][w] ^ (l < 0 ? ~Word(0) : 0);
                    any |= here[w] &= sat;
                }
                if (!any) return;
            }
        }
        for (Word w : here) total += std::popcount(w);
    }

    mpz_class count() {
        words = size_t(1) << (std::max<size_t>(inner.size(), 6) - 6);
        value.assign(c.size, std::vector<Word>());
        for (int v : c.p.vars) value[v].assign(words, 0);
        static constexpr Word low[6] = {0xaaaaaaaaaaaaaaaa, 0xcccccccccccccccc, 0xf0f0f0f0f0f0f0f0,
                                        0xff00ff00ff00ff00, 0xffff0000ffff0000, 0xffffffff00000000};
        for (size_t i = 0; i < inner.size(); ++i)
            for (size_t w = 0; w < words; ++w)
                value[inner[i]][w] = i < 6 ? low[i] : -(Word(w) >> (i - 6) & 1);
        search(0, std::vector<Word>(words, inner.size() < 6 ? (Word(1) << (1u << inner.size())) - 1 : ~Word(0)));
        return integer(total);
    }
};

struct Prover {
    Budget &budget;
    std::string out;
    std::string summary;

    mpz_class part(const Problem &p) {
        Circuit c(p, budget);
        c.recover();
        c.orient();
        if (const auto dead = c.unused(); !dead.empty()) {
            out += "g ";
            std::vector<char> gone(c.size);
            for (int v : dead) {
                word(out, v);
                gone[v] = 1;
            }
            out += "0\n";
            Problem q;
            for (int v : p.vars)
                if (!gone[v]) q.vars.push_back(v);
            for (const Clause &r : p.rows)
                if (std::none_of(r.begin(), r.end(), [&](int l) { return gone[var_of(l)]; })) q.rows.push_back(r);
            return solve(q);
        }
        if (c.leaves.size() > max_inputs) throw Decline{};
        Run run(c);
        summary += " (inputs " + std::to_string(c.leaves.size()) + " gates " + std::to_string(c.order.size()) +
                   " tests " + std::to_string(c.tests.size()) + ")";
        run.write(out);
        return run.count();
    }

    mpz_class solve(const Problem &p) {
        unsigned free = 0;
        const auto parts = count_proof::components(p, free, budget);
        mpz_class r = mpz_class(1) << free;
        for (const Problem &q : parts) {
            count_proof::part(q, out);
            r *= part(q);
        }
        out += "t\n";
        return r;
    }
};

} // namespace

std::optional<CountProof> prove_forward(const Formula &f, Budget &budget, std::string &detail) {
    detail = "forward";
    if (f.n > 60000 || f.clauses.size() > 250000) return {};
    try {
        Prover prover{budget, {}, {}};
        Problem p;
        p.vars.resize(f.n);
        std::iota(p.vars.begin(), p.vars.end(), 1);
        p.rows = f.clauses;
        mpz_class count = 0;
        if (count_proof::propagate(p, prover.out, budget))
            count = prover.solve(p);
        else
            prover.out += "f\n";
        detail += prover.summary;
        return CountProof{count, count_proof::keep_all(f.clauses.size()) + prover.out};
    } catch (const Decline &) {
        detail += " not a circuit with few inputs";
    } catch (const OutOfBudget &) {
        detail += " work limit";
    }
    return {};
}

} // namespace GanakInt::circuit
