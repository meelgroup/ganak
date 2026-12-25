// SPDX-License-Identifier: MIT

// Counts a circuit by trying all values of its inputs, many at a time, as forward.cpp does, and writes
// the count proof (rule `v`, checked by lean/Certify/Bulk.lean).

#include "forward_circuit.hpp"

#include <cmath>

namespace GanakInt::circuit {
namespace {

using namespace forward;
using Word = uint64_t;
constexpr unsigned max_leaves = 64, max_inputs = 40, max_inner = 15;
constexpr uint64_t max_blocks = 1250000000; // of 8192 cases, times gates

// The steps of the line. The inputs that are not tried in parallel come in between the gates.
struct Run {
    const Circuit &c;
    std::vector<Circuit::Op> ops;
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
        c.write(ops, out);
    }

    void search(size_t at, const std::vector<Word> &alive) {
        std::vector<Word> here = alive;
        for (; at < ops.size(); ++at) {
            const Circuit::Op &op = ops[at];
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

} // namespace

std::optional<CountProof> prove_forward(const Formula &f, Budget &budget, std::string &detail) {
    Prover prover{budget, nullptr, max_leaves, [](const Circuit &c, std::string &out) {
        if (c.leaves.size() > max_inputs) throw Decline{};
        Run run(c);
        run.write(out);
        return run.count();
    }, {}, {}};
    return prover.prove(f, "forward", detail);
}

} // namespace GanakInt::circuit
