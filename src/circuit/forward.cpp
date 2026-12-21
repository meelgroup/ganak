// SPDX-License-Identifier: MIT
// Forward elimination of deterministic relations, including unoriented XORs.
// Each relation is justified by a subset of the original clauses. Subsets
// may overlap. We retain all clauses that no chosen definition enforces.
#include "forward.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <map>
#include <tuple>

namespace GanakInt::circuit {
namespace {
using Word = uint64_t;
struct Decline {};
struct Definition {
    int out;          // 0 for an unoriented parity equation
    Clause args;      // input literals for AND, variables for parity
    bool rhs = false; // XOR(args) == rhs
    std::vector<unsigned> justification;
};
struct Relation {
    int output;
    unsigned definition;
};
struct System {
    const Formula &f;
    Budget &budget;
    std::vector<Definition> defs;
    std::vector<Relation> order;
    std::vector<int> leaves;
    std::vector<unsigned> other;

    // A long clause can complete several gate definitions at once.
    // Charge all their proofs, including repeated uses of binary clauses.
    size_t proof_entries = 0;
    void append(Definition def) {
        proof_entries += 1 + def.args.size() + def.justification.size();
        if (proof_entries > 2000000 || defs.size() >= 200000)
            throw Decline{};
        defs.push_back(std::move(def));
    }

    void recover() {
        // Complementary binaries plus their reverse clause define an AND.
        // Equal-scope cubes covering a complete parity class give an XOR.
        std::map<std::pair<int, int>, unsigned> bins;
        std::map<Clause, std::vector<std::pair<unsigned, unsigned>>> points;
        for (unsigned i = 0; i < f.clauses.size(); ++i) {
            const auto &c = f.clauses[i];
            budget.charge(c.size() + 1);
            if (c.size() == 2)
                bins.emplace(std::minmax(c[0], c[1]), i);
        }
        for (unsigned i = 0; i < f.clauses.size(); ++i) {
            const auto &c = f.clauses[i];
            if (c.size() < 2 || c.size() > 16)
                continue;
            budget.charge(c.size() * c.size() + 1);
            if (c.size() > 2 && !bins.empty())
                for (int x : c) {
                    Clause args;
                    std::vector<unsigned> proof{i};
                    for (int y : c)
                        if (y != x) {
                            auto p = bins.find(std::minmax(-x, -y));
                            if (p == bins.end())
                                break;
                            args.push_back(-y);
                            proof.push_back(p->second);
                        }
                    if (proof.size() == c.size())
                        append({x, std::move(args), false, std::move(proof)});
                }
            Clause v = c;
            std::sort(v.begin(), v.end(), [](int a, int b) { return var_of(a) < var_of(b); });
            unsigned point = 0;
            for (int &x : v) {
                point = 2 * point + (x < 0);
                x = var_of(x);
            }
            points[v].emplace_back(point, i);
        }
        for (auto &[scope, rows] : points) {
            const unsigned need = 1u << (scope.size() - 1);
            if (rows.size() < need)
                continue;
            budget.charge(rows.size());
            std::sort(rows.begin(), rows.end());
            std::vector<unsigned> classes[2];
            unsigned last = UINT32_MAX;
            for (auto [bits, idx] : rows)
                if (bits != last) {
                    last = bits;
                    classes[std::popcount(bits) & 1].push_back(idx);
                }
            for (int p : {0, 1})
                if (classes[p].size() == need)
                    append({0, scope, !p, std::move(classes[p])});
            budget.charge(rows.size());
        }
    }

    void orient() {
        std::vector<std::vector<unsigned>> use(f.n + 1);
        std::vector<int> missing, parity_xor;
        std::vector<bool> known(f.n + 1), candidate(f.n + 1), covered(f.clauses.size());
        for (unsigned j = 0; j < defs.size(); j++) {
            const auto &d = defs[j];
            if (d.out)
                candidate[var_of(d.out)] = true;
            int id = 0;
            missing.push_back(int(d.args.size()) - !d.out);
            for (int x : d.args) {
                use[var_of(x)].push_back(j);
                if (!d.out) {
                    candidate[x] = true;
                    id ^= x;
                }
            }
            parity_xor.push_back(id);
            budget.charge(d.args.size());
        }
        // Every variable that no relation can determine starts as a leaf.
        // Fire an AND when all inputs are known and a parity row when all
        // but one of its coordinates are known. Additional rows become tests.
        std::vector<int> queue;
        for (int x = 1; x <= int(f.n); ++x)
            if (!candidate[x]) {
                leaves.push_back(x);
                known[x] = true;
                queue.push_back(x);
            }
        if (leaves.size() > 64)
            throw Decline{};
        for (size_t head = 0; queue.size() < f.n;) {
            if (head == queue.size()) {
                // A cycle or symmetric component needs a seed. This also
                // handles an underdetermined parity block, leaving any row
                // not selected as a definition among the constraints.
                if (leaves.size() >= 64)
                    throw Decline{};
                int best = 0;
                for (int x = 1; x <= int(f.n); ++x)
                    if (!known[x] && (!best || use[x].size() > use[best].size()))
                        best = x;
                budget.charge(f.n);
                known[best] = true;
                queue.push_back(best);
                leaves.push_back(best);
            }
            int x = queue[head++];
            budget.charge(use[x].size() + 1);
            for (unsigned j : use[x]) {
                const auto &d = defs[j];
                if (!d.out)
                    parity_xor[j] ^= x;
                if (--missing[j])
                    continue;
                int v = d.out ? var_of(d.out) : parity_xor[j];
                if (known[v])
                    continue;
                known[v] = true;
                queue.push_back(v);
                order.push_back({v, j});
                for (auto i : d.justification)
                    covered[i] = true;
            }
        }
        for (unsigned i = 0; i < covered.size(); ++i)
            if (!covered[i])
                other.push_back(i);
    }
};

// A complement is carried by the sign of a node index. Node 1 is true.
struct Op {
    int a = 0, b = 0;
    bool parity = false;
};
struct Program {
    std::vector<Op> op{Op{}, Op{}};
    std::map<std::tuple<int, int, bool>, int> seen;
    std::vector<int> leaves;
    int add(int a, int b, bool parity) {
        if (a == b)
            return parity ? -1 : a;
        if (a == -b)
            return parity ? 1 : -1;
        if (var_of(b) == 1)
            std::swap(a, b);
        if (var_of(a) == 1)
            return parity ? (a == 1 ? -b : b) : (a == 1 ? b : -1);
        int sign = 1;
        if (parity) {
            sign = (a < 0) == (b < 0) ? 1 : -1;
            a = var_of(a);
            b = var_of(b);
        } else if (a < 0 && b < 0) {
            // Recover an XOR assembled from two complementary products.
            const auto p = op[-a], q = op[-b];
            if (p.a && q.a && !p.parity && !q.parity &&
                ((p.a == -q.a && p.b == -q.b) || (p.a == -q.b && p.b == -q.a)))
                return add(p.a, p.b, true);
        }
        if (a > b)
            std::swap(a, b);
        auto [it, fresh] = seen.emplace(std::make_tuple(a, b, parity), int(op.size()));
        if (fresh) {
            if (op.size() >= 250000)
                throw Decline{};
            op.push_back({a, b, parity});
        }
        return sign * it->second;
    }
    int build(const System &s) {
        std::vector<int> id(s.f.n + 1);
        for (int x : s.leaves) {
            leaves.push_back(id[x] = int(op.size()));
            op.emplace_back();
        }
        auto lit = [&](int x) { return x < 0 ? -id[-x] : id[x]; };
        for (const auto [v, j] : s.order) {
            const auto &d = s.defs[j];
            int value = d.out ? 1 : (d.rhs ? 1 : -1);
            for (int x : d.args)
                if (d.out || x != v)
                    value = add(value, lit(x), !d.out);
            id[v] = d.out < 0 ? -value : value;
            s.budget.charge(d.args.size());
        }
        int root = 1;
        for (auto i : s.other) {
            int fail = 1;
            for (int x : s.f.clauses[i]) {
                fail = add(fail, -lit(x), false);
                s.budget.charge();
            }
            root = add(root, -fail, false);
        }
        return root;
    }
};

// Fixed-size truth tables let the compiler vectorize across machine words.
// Values are recycled immediately after their last read.
constexpr unsigned block_bits = 13;
struct alignas(64) Block {
    Word w[1u << (block_bits - 6)];
};
struct Step {
    unsigned src_a, src_b, dst, kind;
};
void execute(const Step *first, const Step *end, std::vector<Block> &values) {
    for (; first != end; ++first) {
        const auto [a, b, d, k] = *first;
        const auto &x = values[a], &y = values[b];
        auto &z = values[d];
        switch (k) {
#define APPLY(OP)                                                                                            \
    for (unsigned j = 0; j < std::size(z.w); ++j)                                                            \
        z.w[j] = (OP);                                                                                       \
    break
        case 0:
            APPLY(x.w[j] & y.w[j]);
        case 1:
            APPLY(~x.w[j] & y.w[j]);
        case 2:
            APPLY(x.w[j] & ~y.w[j]);
        case 3:
            APPLY(~(x.w[j] | y.w[j]));
        case 4:
            APPLY(x.w[j] ^ y.w[j]);
#undef APPLY
        }
    }
}
mpz_class run(const Program &p, int root, Budget &budget, std::string &detail, bool prefix = true) {
    std::vector<unsigned> reads(p.op.size()), slot(p.op.size());
    reads[var_of(root)]++;
    for (int v = int(p.op.size()) - 1; v >= 2; --v)
        if (reads[v] && p.op[v].a) {
            ++reads[var_of(p.op[v].a)];
            ++reads[var_of(p.op[v].b)];
        }
    std::vector<int> leaves;
    for (int x : p.leaves)
        if (reads[x])
            leaves.push_back(x);
    unsigned n = unsigned(leaves.size()), free = unsigned(p.leaves.size()) - n;
    if (var_of(root) == 1)
        return root > 0 ? mpz_class(1) << free : mpz_class(0);
    const bool specialize = prefix && n >= 26 && p.op.size() <= 8192;
    const auto live = specialize ? reads : std::vector<unsigned>{};
    std::vector<Step> steps;
    std::vector<unsigned> spare;
    unsigned used = n;
    for (unsigned i = 0; i < n; ++i)
        slot[leaves[i]] = i;
    for (unsigned v = 2; v < p.op.size(); ++v)
        if (reads[v] && p.op[v].a) {
            auto [x, y, parity] = p.op[v];
            auto a = slot[var_of(x)], b = slot[var_of(y)];
            if (!--reads[var_of(x)])
                spare.push_back(a);
            if (!--reads[var_of(y)])
                spare.push_back(b);
            if (spare.empty())
                spare.push_back(used++);
            slot[v] = spare.back();
            spare.pop_back();
            steps.push_back({a, b, slot[v], parity ? 4u : unsigned((x < 0) + 2 * (y < 0))});
        }
    if (prefix)
        detail += " active " + std::to_string(n) + " steps " + std::to_string(steps.size()) + " slots " +
                  std::to_string(used);
    // The block array therefore fits in 32 MiB even on large declines.
    if (n > 35 || used > 32768)
        throw Decline{};
    Word blocks = Word(1) << (std::max(n, block_bits) - block_bits);
    // Bound the traversal even with a large shared work allowance.
    // One step processes a block of 8192 assignments.
    if ((steps.size() + 1) * blocks > 1250000000ull)
        throw Decline{};
    // Specializing a few inputs can collapse much of the circuit. Compile
    // and count one prefix at a time. The recursive call cannot split
    // again. Any leaf no longer needed contributes a free factor there.
    if (specialize) {
        unsigned k = std::min(n - 16, 12u);
        // Cap all prefix recompilations at 16 million node visits.
        while ((p.op.size() << k) > 16000000)
            --k;
        std::vector<uint64_t> support(p.op.size());
        for (unsigned j = 0; j < n; ++j)
            support[leaves[j]] = Word(1) << j;
        std::vector<Word> small;
        for (unsigned v = 2; v < p.op.size(); ++v) {
            const auto &op = p.op[v];
            if (!op.a || !live[v])
                continue;
            support[v] = support[var_of(op.a)] | support[var_of(op.b)];
            if (std::popcount(support[v]) <= 4)
                small.push_back(support[v]);
        }
        // Specialize a prefix covering many small gates. Once a variable
        // covers a gate, prefer new gates for the next variable.
        for (unsigned j = 0; j < k; ++j) {
            unsigned next = j;
            size_t best = 0;
            for (unsigned i = j; i < n; ++i) {
                size_t count = 0;
                budget.charge(small.size() + 1);
                for (Word s : small)
                    count += bool(s & support[leaves[i]]);
                if (count > best) {
                    next = i;
                    best = count;
                }
            }
            std::swap(leaves[j], leaves[next]);
            std::erase_if(small, [&](Word s) { return s & support[leaves[j]]; });
        }
        std::vector<int> id(p.op.size());
        auto lit = [&](int x) { return x < 0 ? -id[-x] : id[x]; };
        mpz_class answer = 0;
        for (unsigned word = 0; word < (1u << k); ++word) {
            budget.charge(p.op.size() + n);
            Program q;
            for (unsigned j = 0; j < k; ++j)
                id[leaves[j]] = (word >> j & 1) ? 1 : -1;
            for (unsigned j = k; j < n; ++j) {
                q.leaves.push_back(id[leaves[j]] = int(q.op.size()));
                q.op.emplace_back();
            }
            for (unsigned v = 2; v < p.op.size(); ++v) {
                auto [a, b, parity] = p.op[v];
                if (a && live[v])
                    id[v] = q.add(lit(a), lit(b), parity);
            }
            answer += run(q, lit(root), budget, detail, false);
        }
        detail += " prefix " + std::to_string(k);
        return answer << free;
    }
    // Each step evaluates one fixed-width block, irrespective of how
    // many machine instructions are used. Charge before allocating.
    budget.charge(blocks * (steps.size() + n + 1));
    // The slot allocator can reuse input slots after their last read.
    // Reset each input before the next batch.
    std::vector<Block> values(used);
    static const auto low = [] {
        std::array<Block, block_bits> masks{};
        for (unsigned i = 0; i < block_bits; ++i)
            for (unsigned k = 0; k < (1u << block_bits); ++k)
                if ((k >> i) & 1)
                    masks[i].w[k / 64] |= Word(1) << (k % 64);
        return masks;
    }();
    Word count = 0;
    for (Word b = 0; b < blocks; ++b) {
        for (unsigned i = 0; i < std::min(n, block_bits); ++i)
            values[i] = low[i];
        for (unsigned i = block_bits; i < n; ++i)
            std::fill_n(values[i].w, std::size(values[i].w), -((b >> (i - block_bits)) & 1));
        if (!steps.empty())
            execute(steps.data(), steps.data() + steps.size(), values);
        for (Word w : values[slot[var_of(root)]].w)
            count += std::popcount(root < 0 ? ~w : w);
    }
    if (n < block_bits)
        count >>= block_bits - n;
    return integer(count) << free;
}
} // namespace

std::optional<mpz_class> count_forward(const Formula &f, Budget &budget, std::string &detail) {
    if (!f.n || f.n > 60000 || f.clauses.size() > 250000 || !within_limits(f.n, f.clauses))
        return {};
    try {
        System s{f, budget, {}, {}, {}, {}};
        s.recover();
        s.orient();
        // Avoid spending a simulation budget on an arbitrary small CNF.
        if (s.order.size() * 2 < f.n && s.leaves.size() > 20)
            return {};
        detail = "forward leaves " + std::to_string(s.leaves.size()) + " residual " +
                 std::to_string(s.other.size());
        Program p;
        int root = p.build(s);
        return run(p, root, budget, detail);
    } catch (const Decline &) {
        return {};
    }
}
} // namespace GanakInt::circuit
