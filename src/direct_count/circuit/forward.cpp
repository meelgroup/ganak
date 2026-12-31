// SPDX-License-Identifier: MIT
// Forward elimination of deterministic relations, including unoriented XORs.
// Each relation is justified by a subset of the original clauses. Subsets
// may overlap. We retain all clauses that no chosen definition enforces.
#include "forward.hpp"
#include "projected_peel.hpp"
#include "binary_clauses.hpp"
#include "bdd.hpp"
#include "truth_table.hpp"
#include "simplify.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <map>
#include <random>
#include <tuple>

namespace GanakInt::circuit {
namespace {
using Word = uint64_t;
struct Decline {};
struct Definition {
    int out;          // 0 for an unoriented parity equation
    Clause args;      // input literals for AND, variables for parity
    bool rhs = false; // XOR(args) == rhs
    std::vector<uint32_t> justification;
    bool mux = false;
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

    void recover(bool select = false) {
        // Complementary binaries plus their reverse clause define an AND.
        // Equal-scope cubes covering a complete parity class give an XOR.
        BinaryClauses bins;
        std::map<Clause, std::vector<std::pair<unsigned, unsigned>>> points;
        for (unsigned i = 0; i < f.clauses.size(); ++i) {
            const auto &c = f.clauses[i];
            budget.charge(c.size() + 1);
            if (c.size() == 2)
                bins.emplace(pair_key(c[0], c[1]), i);
        }
        for (unsigned i = 0; i < f.clauses.size(); ++i) {
            const auto &c = f.clauses[i];
            if (c.size() < 2 || c.size() > max_point_width)
                continue;
            budget.charge(c.size() * c.size() + 1);
            if (c.size() > 2 && !bins.empty())
                for (int x : c) {
                    Clause args;
                    std::vector<uint32_t> proof{i};
                    if (prove_and(bins, c, x, args, proof))
                        append({x, std::move(args), false, std::move(proof)});
                }
            Clause scope = c;
            if (auto point = forbidden_point(scope); point && scope.size() == c.size())
                points[std::move(scope)].emplace_back(*point, i);
        }
        if (select) {
            // (g | -x | y), (g | x | -y) mean !g => x = y.
            // Match complementary guards on the same output. A parity
            // quartet need not be split into guarded equivalences.
            struct Arm { int input; unsigned a, b; };
            std::map<std::pair<int, int>, Arm> arms;
            for (const auto &[scope, rows] : points) {
                if (scope.size() != 3 || rows.size() != 2) continue;
                auto [a, i] = rows[0];
                auto [b, j] = rows[1];
                if (std::popcount(a ^ b) != 2) continue;
                unsigned k = std::countr_zero(7u ^ a ^ b);
                int guard = (a >> k & 1) ? -scope[k] : scope[k];
                for (unsigned m = 0; m < 3; ++m) {
                    if (m == k) continue;
                    unsigned r = 3 - m - k;
                    int x = scope[m], y = scope[r];
                    if (!(((a >> m) ^ (a >> r)) & 1)) y = -y;
                    arms.emplace(std::pair{x, guard}, Arm{y, i, j});
                }
            }
            for (const auto &[key, low] : arms) {
                auto [x, g] = key;
                if (g < 0) continue;
                auto it = arms.find({x, -g});
                if (it == arms.end()) continue;
                const auto &high = it->second;
                append({x, {g, high.input, low.input}, false, {low.a, low.b, high.a, high.b}, true});
            }
        }
        for (auto &[scope, rows] : points) {
            const unsigned need = 1u << (scope.size() - 1);
            if (rows.size() < need)
                continue;
            budget.charge(rows.size());
            std::sort(rows.begin(), rows.end());
            std::vector<uint32_t> classes[2];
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

    void orient(bool select = false) {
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
        std::vector<bool> directed;
        std::vector<uint64_t> score;
        if (select) {
            directed.resize(f.n + 1);
            score.resize(f.n + 1);
            // Protect uniquely forced parity outputs from the seed
            // heuristic. This only ranks candidates, never proves gates.
            for (const auto &d : defs)
                if (d.out) directed[var_of(d.out)] = true;
            std::vector<unsigned> pending;
            for (unsigned j = 0; j < defs.size(); ++j)
                if (!defs[j].out) pending.push_back(j);
            while (!pending.empty()) {
                auto j = pending.back();
                pending.pop_back();
                int sole = 0;
                budget.charge(defs[j].args.size());
                for (int x : defs[j].args)
                    if (!directed[x]) {
                        if (sole) { sole = 0; break; }
                        sole = x;
                    }
                if (!sole) continue;
                directed[sole] = true;
                for (auto k : use[sole])
                    if (!defs[k].out) pending.push_back(k);
            }
            // Defer variables used exclusively in parity chains. Their
            // values may follow once the directed part is evaluated.
            for (const auto &d : defs)
                if (d.out)
                    for (int x : d.args) score[var_of(x)] = uint64_t(1) << 48;
            // Prefer a parity seed that can release a full equation
            // without waiting for any directed output.
            for (const auto &d : defs) if (!d.out) {
                bool ready = std::none_of(d.args.begin(), d.args.end(), [&](int v) { return directed[v]; });
                for (int v : d.args) score[v] += 1 + (ready ? unsigned(defs.size()) : 0);
            }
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
        if (select) {
            // Fixed primary inputs do not need a sweep dimension.
            for (unsigned i = 0; i < f.clauses.size(); ++i) {
                const auto &c = f.clauses[i];
                if (c.size() != 1 || candidate[var_of(c[0])]) continue;
                int v = var_of(c[0]);
                candidate[v] = true;
                covered[i] = true;
                order.push_back({v, unsigned(defs.size())});
                append({c[0], {}, false, {i}});
            }
            std::erase_if(leaves, [&](int x) { return candidate[x]; });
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
                auto rank = [&](int v) {
                    return std::tuple{!select || !directed[v], select ? score[v] : uint64_t(0), use[v].size()};
                };
                int best = 0;
                for (int x = 1; x <= int(f.n); ++x)
                    if (!known[x] && (!best || rank(x) > rank(best))) best = x;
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
            if (d.mux) {
                int g = lit(d.args[0]);
                int high = add(g, lit(d.args[1]), false);
                int low = add(-g, lit(d.args[2]), false);
                value = -add(-high, -low, false);
            } else {
                for (int x : d.args)
                    if (d.out || x != v)
                        value = add(value, lit(x), !d.out);
            }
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

// Build a single witness for each visible assignment. A two-sided gate
// either follows from a verified truth table or a conjunction with all
// its reverse implications. Otherwise, when every occurrence of one
// sign is ready, make this sign true only if a ready clause needs it.
// With that sign false all outstanding uses of the opposite sign hold.
int witness(const Formula &f, const Projection &visible, Program &p, Budget &budget, std::string &detail, bool batch = false) {
    const auto &cs = f.clauses;
    const int n = int(f.n);
    using Rows = std::vector<uint32_t>;
    std::vector<Rows> occurs(n + 1);
    std::vector<unsigned> pending(cs.size());
    std::vector<int> id(n + 1), work;
    std::vector<bool> used(cs.size());
    BinaryClauses pairs;
    for (int v = 1; v <= n; ++v) {
        if (visible[v]) {
            p.leaves.push_back(id[v] = int(p.op.size()));
            p.op.emplace_back();
        } else {
            work.push_back(v);
        }
    }
    for (uint32_t i = 0; i < cs.size(); ++i) {
        const auto &c = cs[i];
        budget.charge(1 + c.size());
        for (int l : c)
            if (!id[var_of(l)]) {
                occurs[var_of(l)].push_back(i);
                ++pending[i];
            }
        if (c.size() == 2) pairs.emplace(pair_key(c[0], c[1]), i);
    }
    auto fails = [&](uint32_t i, int skip) {
        budget.charge(1 + cs[i].size());
        int fail = 1;
        for (int x : cs[i])
            if (x != skip) {
                if (!id[var_of(x)]) throw Decline{};
                fail = p.add(fail, x > 0 ? -id[x] : id[-x], false);
            }
        return fail;
    };
    unsigned left = work.size();
    std::vector<uint8_t> queued;
    std::vector<unsigned> attempts;
    if (batch) {
        queued.assign(n + 1, 1);
        attempts.resize(n + 1);
    }
    while (left) {
        unsigned before = left;
        bool deferred = false;
        for (size_t head = 0; head < work.size(); ++head) {
            const int v = work[head];
            if (id[v]) continue;
            if (batch) {
                queued[v] = false;
                // Each retry scans the fan-out. After four tries, check
                // only at geometrically increasing numbers of events.
                if (++attempts[v] > 4 && !std::has_single_bit(attempts[v])) {
                    deferred = true;
                    continue;
                }
            }
            Rows positive, negative, ready;
            bool pos = true, neg = true;
            for (auto i : occurs[v]) {
                budget.charge(cs[i].size() + 1);
                const bool sign = std::find(cs[i].begin(), cs[i].end(), v) != cs[i].end();
                if (pending[i] == 1) {
                    (sign ? positive : negative).push_back(i);
                    ready.push_back(i);
                } else {
                    (sign ? pos : neg) = false;
                }
            }

            int target = 0;
            Rows proof;
            // A wide AND need not fit in a small truth table.
            for (auto i : ready) {
                const auto &c = cs[i];
                budget.charge(c.size() + 1);
                const int output = std::find(c.begin(), c.end(), v) == c.end() ? -v : v;
                Clause args;
                proof.clear();
                if (prove_and(pairs, c, output, args, proof)) {
                    target = output;
                    (target > 0 ? positive : negative) = Rows{i};
                    for (auto j : proof) used[j] = true;
                    break;
                }
            }
            if (!target && table_definition(cs, v, ready, budget)) {
                target = positive.size() <= negative.size() ? v : -v;
                for (auto j : ready) used[j] = true;
            }
            if (!target) {
                if (!pos && !neg) continue;
                target = pos && (!neg || positive.size() <= negative.size()) ? v : -v;
            }
            int value = -1;
            for (auto i : target > 0 ? positive : negative) {
                value = -p.add(-value, -fails(i, target), false);
                used[i] = true;
            }
            id[v] = target > 0 ? value : -value;
            --left;
            for (auto i : occurs[v])
                if (--pending[i] == 1) {
                    budget.charge(cs[i].size());
                    for (int l : cs[i])
                        if (!id[var_of(l)] && (!batch || !queued[var_of(l)])) {
                            if (batch) queued[var_of(l)] = true;
                            work.push_back(var_of(l));
                        }
                }
        }
        if (!left || !deferred || left == before) break;
        // Pending clauses and already certified definitions survive a
        // new sweep. Only restart if some variable was actually assigned.
        budget.charge(n);
        work.clear();
        for (int v = 1; v <= n; ++v)
            if (!id[v]) {
                work.push_back(v);
                queued[v] = true;
                attempts[v] = 0;
            }
    }
    if (left) {
        detail = "unresolved hidden variables " + std::to_string(left);
        throw Decline{};
    }
    int root = 1;
    for (uint32_t i = 0; i < cs.size(); ++i)
        if (!used[i]) root = p.add(root, -fails(i, 0), false);
    return root;
}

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
// A schedule can be evaluated on either consecutive assignments or a
// packed batch selected by the conjunction join below.
struct Schedule {
    std::vector<Step> steps;
    unsigned used, result;
    Schedule(const Program &p, int root, const std::vector<int> &leaves, std::vector<unsigned> reads) {
        unsigned n = unsigned(leaves.size());
        std::vector<unsigned> slot(p.op.size());
        std::vector<unsigned> spare;
        used = n;
        for (unsigned i = 0; i < n; ++i) slot[leaves[i]] = i;
        for (unsigned v = 2; v < p.op.size(); ++v)
            if (reads[v] && p.op[v].a) {
                auto [x, y, parity] = p.op[v];
                auto a = slot[var_of(x)], b = slot[var_of(y)];
                if (!--reads[var_of(x)]) spare.push_back(a);
                if (!--reads[var_of(y)]) spare.push_back(b);
                if (spare.empty()) spare.push_back(used++);
                slot[v] = spare.back();
                spare.pop_back();
                steps.push_back({a, b, slot[v], parity ? 4u : unsigned((x < 0) + 2 * (y < 0))});
            }
        result = slot[var_of(root)];
    }
};

mpz_class run(const Program &, int, Budget &, std::string &, bool = true, std::vector<Word> * = nullptr,
              bool = false, bool = false, bool = false);

// Called by the separate unweighted elimination route.
// Local conjuncts are evaluated on exactly their supports. Inputs with
// identical incidence across these conjuncts share a loop level. Each
// assignment is still enumerated separately.
struct JoinTable {
    Word scope;
    std::vector<Word> words;
    Word read(Word index, unsigned size) const {
        Word offset = index * size;
        return words[offset / 64] >> (offset % 64);
    }
};
struct JoinLevel {
    unsigned start, bits;
    std::vector<JoinTable> filters;
};

// If one conjunct exceeds the table limit, compile it once and evaluate
// only the assignments surviving all table intersections.
struct Join {
    Budget &budget;
    unsigned n, low;
    std::vector<JoinLevel> levels;
    std::optional<Schedule> tail;
    bool invert = false;
    std::vector<Block> values;
    Word total = 0;
    unsigned filled = 0;

    Join(Budget &b, unsigned variables, unsigned bits) : budget(b), n(variables), low(bits) {}
    void flush() {
        if (!filled) return;
        const auto &steps = tail->steps;
        budget.charge(steps.size() + n);
        if (!steps.empty()) execute(steps.data(), steps.data() + steps.size(), values);
        auto &out = values[tail->result];
        for (unsigned j = 0; j < filled; j += 64) {
            Word mask = filled - j < 64 ? (Word(1) << (filled - j)) - 1 : ~Word(0);
            total += std::popcount((invert ? ~out.w[j / 64] : out.w[j / 64]) & mask);
        }
        filled = 0;
    }

    void accept(Word assignment, Word choices) {
        if (!tail) {
            total += std::popcount(choices);
            return;
        }
        while (choices) {
            unsigned k = std::min<unsigned>(64 - filled % 64, std::popcount(choices));
            budget.charge(1 + k / 8);
            Word lane = k == 64 ? ~Word(0) : (Word(1) << k) - 1;
            Word mask = lane << (filled % 64);
            for (unsigned i = low; i < n; ++i) {
                Word &w = values[i].w[filled / 64];
                w = (w & ~mask) | ((assignment >> i & 1) ? mask : 0);
            }
            for (unsigned j = 0; j < k; ++j) {
                unsigned v = std::countr_zero(choices);
                choices &= choices - 1;
                Word bit = Word(1) << (filled % 64 + j);
                for (unsigned i = 0; i < low; ++i) {
                    Word &w = values[i].w[filled / 64];
                    w = (w & ~bit) | ((v >> i & 1) ? bit : 0);
                }
            }
            filled += k;
            if (filled == 1u << block_bits) flush();
        }
    }

    void visit(int level, Word assignment, Word choices) {
        const auto &here = levels[level];
        unsigned count = 1u << here.bits;
        std::array<Word, 64> masks;
        std::fill_n(masks.begin(), count, choices);
        budget.charge(1 + here.filters.size() * (1 + count / 16));
        for (const auto &f : here.filters) {
            // Higher groups have already been assigned. All members of
            // this group occur, so their indices are consecutive.
            Word index = 0;
            Word more = f.scope >> (here.start + here.bits);
            for (Word place = count; more; more &= more - 1, place <<= 1)
                if (assignment >> (here.start + here.bits + std::countr_zero(more)) & 1) index |= place;
            if (f.scope & 1) {
                for (unsigned j = 0; j < count; ++j) masks[j] &= f.read(index + j, 1u << low);
            } else {
                for (unsigned j = 0; j < count; ++j)
                    if (!(f.read(index + j, 1) & 1)) masks[j] = 0;
            }
        }
        for (unsigned j = 0; j < count; ++j)
            if (masks[j]) {
                Word next = assignment | (Word(j) << here.start);
                if (level)
                    visit(level - 1, next, masks[j]);
                else
                    accept(next, masks[j]);
            }
    }
};

// Evaluate only operations reachable from the proposition being counted.
mpz_class diagram(const Program &p, int root, const std::vector<int> &order, size_t cap,
                  Budget &budget, std::string &detail) {
    const unsigned n = unsigned(order.size());
    Bdd bdd(n, cap, budget);
    std::vector<Bdd::Ref> refs(p.op.size());
    refs.at(1) = Bdd::True; // A verified witness can leave a constant test.
    std::vector<bool> live(p.op.size());
    live[var_of(root)] = true;
    for (int i = int(p.op.size()) - 1; i >= 2; --i) {
        auto [x, y, t] = p.op[i];
        if (live[i] && x) live[var_of(x)] = live[var_of(y)] = true;
    }
    for (unsigned j = 0; j < n; ++j) refs[order[j]] = bdd.variable(j);
    auto value = [&](int x) { return x < 0 ? bdd.lnot(refs[-x]) : refs[x]; };
    for (size_t i = 2; i < p.op.size(); ++i) {
        auto [x, y, t] = p.op[i];
        if (!x || !live[i]) continue;
        auto a = value(x);
        auto b = value(y);
        refs[i] = t ? bdd.ite(a, bdd.lnot(b), b) : bdd.land(a, b);
        if (bdd.over()) throw Decline{};
    }
    auto out = value(root);
    if (bdd.over()) throw Decline{};
    budget.charge(bdd.size());
    detail += " BDD " + std::to_string(bdd.size());
    return bdd.count(out);
}

// Some predicates share all input words. Their conjunction can be far
// less sensitive to an input than the individual predicates are. Rank
// inputs by the number of predicate bits changed by complementing them.
// The deterministic sample chooses *only* the variable order. Every gate
// and every assignment is counted by the exact BDD below.
mpz_class join_diagrams(const Program &p, int root, const std::vector<int> &leaves,
                        const std::vector<int> &tests, Budget &budget, std::string &detail) {
    const unsigned n = unsigned(leaves.size());
    if (p.op.size() > 32768 || tests.size() < 2) throw Decline{};
    const unsigned probes = std::min<unsigned>(64, 32000000 / ((n + 1) * p.op.size()));
    budget.charge(uint64_t(probes) * (n + 1) * (p.op.size() + tests.size()));
    std::vector<Word> v(p.op.size());
    std::vector<unsigned> score(p.op.size());
    auto lit = [&](int x) { return x < 0 ? ~v[-x] : v[x]; };
    auto evaluate = [&] {
        for (size_t j = 2; j < p.op.size(); ++j) {
            auto [x, y, t] = p.op[j];
            if (x) v[j] = t ? lit(x) ^ lit(y) : lit(x) & lit(y);
        }
    };
    std::mt19937_64 random;
    std::vector<Word> baseline(tests.size());
    for (unsigned trial = 0; trial < probes; ++trial) {
        for (int x : leaves) v[x] = random();
        evaluate();
        for (size_t j = 0; j < tests.size(); ++j) baseline[j] = lit(tests[j]);
        for (int x : leaves) {
            v[x] = ~v[x];
            evaluate();
            for (size_t j = 0; j < tests.size(); ++j) score[x] += std::popcount(baseline[j] ^ lit(tests[j]));
            v[x] = ~v[x];
        }
    }
    auto order = leaves;
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return score[a] > score[b]; });
    detail += " sensitivity";
    return diagram(p, root, order, 1u << 21, budget, detail);
}

mpz_class join_conjuncts(const Program &p, int root, const std::vector<int> &leaves, Budget &budget,
                         std::string &detail) {
    unsigned n = unsigned(leaves.size());
    if (n > 64 || !n) throw Decline{};
    std::vector<Word> support(p.op.size());
    for (unsigned i = 0; i < n; ++i) support[leaves[i]] = Word(1) << i;
    for (unsigned v = 2; v < p.op.size(); ++v) {
        auto [x, y, t] = p.op[v];
        if (x) support[v] = support[var_of(x)] | support[var_of(y)];
    }
    std::vector<int> tests, conjuncts, pending{root};
    bool symbolic = n > 35;
    int residual = 0;
    std::vector<bool> expanded(p.op.size());
    while (!pending.empty()) {
        int v = pending.back();
        pending.pop_back();
        auto [x, y, t] = p.op[var_of(v)];
        if (v > 0 && x && !t) {
            if (expanded[v]) continue;
            expanded[v] = true;
            pending.push_back(x);
            pending.push_back(y);
            continue;
        }
        if (conjuncts.size() >= 64) throw Decline{};
        conjuncts.push_back(v);
        if (std::popcount(support[var_of(v)]) > 25) {
            if (residual && v != residual) symbolic = true;
            residual = v;
        } else {
            tests.push_back(v);
        }
    }
    if (symbolic) return join_diagrams(p, root, leaves, conjuncts, budget, detail);
    if (tests.size() < 2) throw Decline{};
    budget.charge(p.op.size() * (tests.size() + 1));
    std::map<Word, std::vector<int>> by_use;
    for (unsigned i = 0; i < n; ++i) {
        Word uses = 0;
        for (unsigned j = 0; j < tests.size(); ++j)
            if (support[var_of(tests[j])] >> i & 1) uses |= Word(1) << j;
        by_use[uses].push_back(leaves[i]);
    }
    using Group = std::pair<int, std::vector<int>>;
    std::vector<Group> groups;
    for (auto &[uses, ids] : by_use) {
        for (size_t j = 0; j < ids.size(); j += 6)
            groups.emplace_back(std::popcount(uses),
                                std::vector<int>(ids.begin() + j, ids.begin() + std::min(j + 6, ids.size())));
    }
    if (groups.size() < 2) throw Decline{};
    std::sort(groups.begin(), groups.end());
    auto best = std::max_element(groups.begin(), groups.end(), [](const Group &a, const Group &b) {
        return a.second.size() * a.first < b.second.size() * b.first;
    });
    std::rotate(groups.begin(), best, best + 1);
    unsigned low = groups.front().second.size();
    if (low < 4) throw Decline{};
    Join join(budget, n, low);
    Program order;
    order.op = p.op;
    for (auto &[score, ids] : groups) {
        if (!order.leaves.empty())
            join.levels.push_back({unsigned(order.leaves.size()), unsigned(ids.size()), {}});
        order.leaves.insert(order.leaves.end(), ids.begin(), ids.end());
    }
    Word choices = low == 6 ? ~Word(0) : (Word(1) << (1u << low)) - 1;
    size_t storage = 0;
    for (int v : tests) {
        Word scope = 0;
        for (unsigned j = 0; j < n; ++j)
            if (support[order.leaves[j]] & support[var_of(v)]) scope |= Word(1) << j;
        if (!scope) throw Decline{};
        JoinTable table{scope, {}};
        storage += size_t(1) << std::max(7, std::popcount(scope) - 6);
        if (storage > 12000000) throw Decline{};
        // The schedule drops unused leaves but preserves relative order.
        // Its first 2^|scope| truth bits therefore index this exact table.
        run(order, v, budget, detail, false, &table.words);
        Word outer = scope >> low;
        if (!outer) {
            choices &= table.words.front();
            continue;
        }
        for (auto &level : join.levels)
            if (scope >> level.start & 1) {
                auto &fs = level.filters;
                auto same =
                    std::find_if(fs.begin(), fs.end(), [&](const auto &f) { return f.scope == scope; });
                if (same == fs.end())
                    fs.push_back(std::move(table));
                else {
                    budget.charge(table.words.size());
                    for (size_t j = 0; j < table.words.size(); ++j) same->words[j] &= table.words[j];
                }
                break;
            }
    }
    if (residual) {
        std::vector<unsigned> reads(p.op.size());
        reads[var_of(residual)]++;
        for (int i = int(p.op.size()) - 1; i >= 2; --i)
            if (reads[i] && p.op[i].a) {
                ++reads[var_of(p.op[i].a)];
                ++reads[var_of(p.op[i].b)];
            }
        join.tail.emplace(p, residual, order.leaves, std::move(reads));
        if (join.tail->used > 32768) throw Decline{};
        join.values.resize(join.tail->used);
        join.invert = residual < 0;
    }
    if (choices) join.visit(int(join.levels.size()) - 1, 0, choices);
    join.flush();
    detail += " support join " + std::to_string(tests.size()) + " tables";
    return integer(join.total);
}

mpz_class run(const Program &p, int root, Budget &budget, std::string &detail, bool prefix,
              std::vector<Word> *table, bool join, bool projected, bool wide) {
    std::vector<unsigned> reads(p.op.size());
    reads[var_of(root)]++;
    for (int v = int(p.op.size()) - 1; v >= 2; --v)
        if (reads[v] && p.op[v].a) {
            ++reads[var_of(p.op[v].a)];
            ++reads[var_of(p.op[v].b)];
        }
    std::vector<int> leaves;
    for (int x : p.leaves)
        if (reads[x]) leaves.push_back(x);
    unsigned n = unsigned(leaves.size()), free = unsigned(p.leaves.size()) - n;
    if (var_of(root) == 1) return root > 0 ? mpz_class(1) << free : mpz_class(0);
    if (join) return join_conjuncts(p, root, leaves, budget, detail) << free;
    const bool specialize = prefix && n >= 26 && p.op.size() <= (projected ? 32768u : 8192u);
    const auto live = specialize ? reads : std::vector<unsigned>{};
    Schedule schedule(p, root, leaves, std::move(reads));
    const auto &steps = schedule.steps;
    unsigned used = schedule.used;
    if (prefix || wide)
        detail += " active " + std::to_string(n) + " steps " + std::to_string(steps.size()) + " slots " +
                  std::to_string(used);
    // The block array therefore fits in 32 MiB even on large declines.
    if (n > 35 || used > 32768)
        throw Decline{};
    Word blocks = Word(1) << (std::max(n, block_bits) - block_bits);
    // Bound the traversal even with a large shared work allowance.
    // One step processes a block of 8192 assignments.
    if (projected) {
        // Tiny live cones can still span all visible bits. Try a reduced
        // diagram of this cone before committing to a long truth sweep.
        if (steps.size() <= 512) {
            try {
                return diagram(p, root, leaves, 65536, budget, detail) << free;
            } catch (const Decline &) {
            }
        }
        // Specialization cannot introduce more live steps than its input.
        if ((steps.size() + n + 1) * blocks > budget.remaining()) throw Decline{};
    } else if (!wide && (steps.size() + 1) * blocks > 1250000000ull) {
        // A fully covered circuit precharges its entire sweep against the
        // remaining budget without speculative prefix recompilation.
        throw Decline{};
    }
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
        for (Word w : values[schedule.result].w) {
            w = root < 0 ? ~w : w;
            if (table) table->push_back(w);
            count += std::popcount(w);
        }
    }
    if (n < block_bits) count >>= block_bits - n;
    return integer(count) << free;
}
std::optional<mpz_class> forward(const Formula &f, Budget &budget, std::string &detail, bool join) {
    if (!f.n || f.n > 60000 || f.clauses.size() > 250000 || !within_limits(f.n, f.clauses)) return {};
    try {
        System s{f, budget, {}, {}, {}, {}};
        s.recover();
        s.orient();
        // Avoid spending a simulation budget on an arbitrary small CNF.
        if (s.order.size() * 2 < f.n && s.leaves.size() > 20) return {};
        detail = "forward leaves " + std::to_string(s.leaves.size()) + " residual " +
                 std::to_string(s.other.size());
        Program p;
        int root = p.build(s);
        return run(p, root, budget, detail, true, nullptr, join);
    } catch (const Decline &) {
        return {};
    }
}
} // namespace

// The caller supplies one Boolean coordinate per visible variable.
// All other variables are existential. Never return a partial result.
std::optional<mpz_class> count_witness(unsigned n, const Clauses &rows, Projection visible,
                                       Budget &budget, std::string &detail) {
    if (!within_limits(n, rows) || n > 100000 || rows.size() > 500000 ||
        visible.size() != n + 1 || visible[0]) return {};
    const auto shown = std::count_if(visible.begin(), visible.end(), [](uint8_t b) { return b != 0; });
    if (shown > 256) return {};
    // Avoid repeated copies and pivot splits on a large residual. If a
    // complete witness exists, try its live operations as one diagram.
    const bool wide = shown > 32 && (n > 16384 || rows.size() > 60000);
    try {
        Program p;
        unsigned free = 0;
        int root = -1;
        const uint64_t limit = shown > 32 ? 320'000'000 : 32'000'000;
        auto result = budget.limited(limit, [&](Budget &work) -> std::optional<mpz_class> {
            for (const auto &row : rows) {
                work.charge(row.size() + 1);
                for (int l : row)
                    if (!l || l < -int(n) || l > int(n)) throw Decline{};
            }
            if (shown > 32 && !wide) return peel::count(n, rows, visible, work, detail);
            auto q = simplify({n, rows}, work, &visible);
            if (q.unsatisfiable) return mpz_class(0);
            free = q.free;
            if (wide) detail = "batched witness proof or operation limit";
            root = witness(q.formula, visible, p, work, detail, wide);
            if (wide) {
                detail = "batched witness, operations " + std::to_string(p.op.size());
                std::reverse(p.leaves.begin(), p.leaves.end());
                work.charge(p.op.size());
                mpz_class total;
                try {
                    total = diagram(p, root, p.leaves, 1u << 22, work, detail);
                } catch (const Decline &) {
                    detail += " BDD node limit";
                    throw;
                }
                total <<= free;
                return total;
            }
            return {};
        });
        if (shown > 32 || result) return result;
        detail = "visible " + std::to_string(p.leaves.size());
        return run(p, root, budget, detail, true, nullptr, false, true) << free;
    } catch (const Decline &) {
        return {};
    }
}

std::optional<mpz_class> count_mux(unsigned n, const Clauses &rows, Budget &budget, std::string &detail) {
    if (!n || n > 60000 || rows.size() > 250000) return {};
    // At most 64 free inputs and at least one output test. Only
    // consider short clauses, before copying or indexing any rows.
    if (rows.size() + 64 < n) return {};
    bool has_unit = false;
    for (const auto &c : rows) {
        budget.charge();
        if (c.size() > 3) return {};
        has_unit |= c.size() == 1;
    }
    if (!has_unit) return {};
    Formula f{n, {}};
    std::vector<int> marks(n + 1);
    for (const auto &row : rows) {
        budget.charge(row.size() + 1);
        for (int l : row) if (!l || l < -int(n) || l > int(n)) return {};
        auto c = row;
        if (normalize_clause(c, marks)) f.clauses.push_back(std::move(c));
    }
    try {
        System s{f, budget, {}, {}, {}, {}};
        s.recover(true);
        s.orient(true);
        detail = "mux leaves " + std::to_string(s.leaves.size()) + " residual " +
                 std::to_string(s.other.size());
        for (auto i : s.other) if (f.clauses[i].size() != 1) return {};
        Program p;
        int root = p.build(s);
        return run(p, root, budget, detail, false, nullptr, false, false, true);
    } catch (const Decline &) {
        return {};
    }
}

std::optional<mpz_class> count_forward(const Formula &f, Budget &budget, std::string &detail) {
    return forward(f, budget, detail, false);
}

std::optional<mpz_class> count_forward_join(unsigned n, const Clauses &rows, Budget &budget,
                                            std::string &detail) {
    detail = "unsupported forward join";
    if (!within_limits(n, rows) || n > 60000 || rows.size() > 250000) return {};
    for (const auto &row : rows) {
        budget.charge(row.size() + 1);
        for (int l : row)
            if (!l || l < -int(n) || l > int(n)) return {};
    }
    auto reduced = simplify({n, rows}, budget);
    if (reduced.unsatisfiable) {
        detail = "forward join propagation";
        return mpz_class(0);
    }
    if (!reduced.formula.n) {
        detail = "forward join simplified";
        return mpz_class(1) << reduced.free;
    }
    auto answer = forward(reduced.formula, budget, detail, true);
    if (answer) *answer <<= reduced.free;
    return answer;
}
} // namespace GanakInt::circuit
