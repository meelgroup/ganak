// SPDX-License-Identifier: MIT
#pragma once

#include "common.hpp"

namespace GanakInt::guarded::detail::schedule {
// Called only after proving the CNF has the schedule semantics.
struct Op {
    unsigned arity = 0;
    // A transition encodes 2 * successor + emitted bit. Source operations
    // have no operands; their input is the shared existential bit.
    uint8_t step[2][4]{};
    bool final_allowed = true;
    bool same_steps(const Op &other) const {
        return arity == other.arity && std::equal(&step[0][0], &step[0][0]+4, &other.step[0][0])
               && std::equal(&step[1][0], &step[1][0]+4, &other.step[1][0]);
    }
    uint64_t generate(uint64_t input, int width) const {
        uint64_t out = 0;
        unsigned state = 0;
        for (int i = 0; i < width; ++i) {
            unsigned next = step[state][(input>>i)&1];
            out |= uint64_t(next & 1) << i;
            state = next >> 1;
        }
        return out;
    }
    bool symmetric() const {
        return arity == 2 && step[0][1] == step[0][2] && step[1][1] == step[1][2];
    }
};

// A layered decision diagram over (input bit, output bit) pairs.
// The final surviving edge means that all bit equalities hold.
struct Goal {
    static constexpr uint8_t reject = 255;
    using Layer = std::array<std::array<uint8_t,4>,4>;
    std::vector<Layer> steps;
    std::vector<std::pair<uint64_t,uint64_t>> examples;
    bool concrete_only = false;
};

using Function = std::array<uint8_t, 32>;
using Sample = std::array<uint32_t, 6>;

struct Hash {
    template<typename T, size_t N>
    size_t operator()(const std::array<T, N> &row) const {
        uint64_t h = 0;
        for (auto v : row) h = (h ^ (v * 0x3c79ac492ba7b653ULL)) * 0x1c69b3f74ac4ae35ULL;
        return h ^ (h >> 32);
    }
};

// Rows of the table for one operator subset and one sample size.
// Hashes only choose a chain. A hit always compares all function IDs.
struct Layer {
    struct Entry { uint64_t weight; Sample key; uint32_t next; };
    std::vector<uint32_t> heads;
    std::vector<Entry> rows;
    bool add(const Sample &key, uint64_t w) {
        if (heads.size() == rows.size()) {
            heads.assign(std::max(size_t(8), heads.size() * 2), 0);
            for (size_t j = 0; j < rows.size(); ++j) {
                auto &b = heads[Hash{}(rows[j].key) % heads.size()];
                rows[j].next = b;
                b = uint32_t(j + 1);
            }
        }
        auto &b = heads[Hash{}(key) % heads.size()];
        for (uint32_t j = b; j; j = rows[j-1].next) {
            auto &e = rows[j-1];
            if (e.key == key) {
                require(e.weight <= UINT64_MAX - w);
                e.weight += w;
                return false;
            }
        }
        rows.push_back({w, key, b});
        b = uint32_t(rows.size());
        return true;
    }
};

struct Moments {
    const std::vector<Op> &ops;
    const Goal &goal;
    unsigned width, full;
    std::vector<std::array<Layer,7>> dp;
    std::vector<uint8_t> need;
    std::array<bool, 16> commutative{};
    std::vector<Function> fn;
    std::unordered_map<Function,uint32_t,Hash> intern;
    struct Memo { unsigned op = UINT32_MAX, a, b, id; };
    std::vector<Memo> memo;
    std::vector<int8_t> answer;
    Function expected{};
    std::vector<uint64_t> frequency;
    uint64_t work = 0, misses = 0, live = 0, peak = 0, accepted = 0, candidates = 0;
    Metrics &metrics;
    Moments(const std::vector<Op> &o, const Goal &target, unsigned bits, Metrics &m)
        : ops(o), goal(target), width(bits), full((1u << o.size()) - 1),
          dp(full + 1), need(full + 1), memo(1u << 20), metrics(m) {
        for (unsigned k = 0; k < ops.size(); ++k) commutative[k] = ops[k].symmetric();
        if (goal.concrete_only) {
            unsigned offset = 0;
            for (auto [input, output] : goal.examples)
                for (unsigned i = 0; i < width; ++i, ++offset)
                    expected[offset/8] |= ((output >> i) & 1) << (offset%8);
        }
        fn.emplace_back(); // constant zero, also the ignored operand
        intern[fn[0]] = 0;
        answer.push_back(-1);
    }
    // Compose synchronous bit transducers. Limit the reachable product,
    // not the Cartesian product; shared inputs correlate operand states.
    uint32_t apply(unsigned k, unsigned a, unsigned b) {
        auto &hit = memo[Hash{}(std::array{k,a,b}) % memo.size()];
        if (hit.op == k && hit.a == a && hit.b == b) return hit.id;
        metrics.charge<4>(metrics.transitions);
        require(++misses <= 50'000'000, "function-work-limit");
        const auto &op = ops[k];
        const auto &x = fn[a], &y = fn[b];
        Function canonical = goal.concrete_only ? evaluate(op, x, y) : compose(op, x, y);
        auto [it, fresh] = intern.emplace(canonical, unsigned(fn.size()));
        if (fresh) {
            require(fn.size() < 3'000'000, "function-count-limit");
            fn.push_back(canonical);
            answer.push_back(-1);
        }
        hit = {k,a,b,it->second};
        return hit.id;
    }

    // When a concrete constraint supplies a witness for the symbolic
    // goal, two intermediate outputs are interchangeable iff they agree
    // on every required example. Keep the exact packed vector of bits.
    Function evaluate(const Op &op, const Function &x, const Function &y) const {
        Function result{};
        unsigned offset = 0;
        for (auto [input, output] : goal.examples) {
            unsigned state = 0;
            for (unsigned i = 0; i < width; ++i, ++offset) {
                unsigned a = (x[offset/8] >> (offset%8)) & 1;
                unsigned b = (y[offset/8] >> (offset%8)) & 1;
                unsigned in = op.arity ? a+2*b : (input>>i)&1;
                unsigned next = op.step[state][in];
                result[offset/8] |= (next&1) << (offset%8);
                state = next >> 1;
            }
        }
        return result;
    }

    static Function compose(const Op &op, const Function &x, const Function &y) {
        uint8_t state[512]{}, left[16]{}, right[16]{}, carry[16]{};
        unsigned n = 1;
        Function f{};
        state[0] = 1;
        for (unsigned j = 0; j < n; ++j) {
            for (unsigned bit : {0u,1u}) {
                unsigned u = x[2*left[j]+bit], v = y[2*right[j]+bit];
                unsigned in = op.arity ? (u & 1) + 2 * (v & 1) : bit;
                unsigned out = op.step[carry[j]][in];
                auto &id = state[(u>>1) + 16*(v>>1) + 256*(out>>1)];
                if (!id) {
                    require(n < 16, "machine-state-limit");
                    left[n] = u>>1;
                    right[n] = v>>1;
                    carry[n] = out>>1;
                    id = ++n;
                }
                f[2*j+bit] = uint8_t(2*(id-1) + (out&1));
            }
        }
        // Moore refinement, naming classes by first reachability from
        // the initial state. Equivalent machines share a canonical ID.
        uint8_t cls[16]{}, next[16]{};
        unsigned classes = 1;
        while (classes < n) {
            unsigned size = 0;
            uint16_t keys[16];
            for (unsigned j = 0; j < n; ++j) {
                uint8_t p = f[2*j], q = f[2*j+1];
                uint16_t key = (p&1) + 2*(q&1) + 4*cls[p>>1] + 64*cls[q>>1];
                unsigned i = 0;
                while (i < size && keys[i] != key) ++i;
                if (i == size) keys[size++] = key;
                next[j] = i;
            }
            if (size == classes) break;
            classes = size;
            std::copy_n(next, n, cls);
        }
        Function canonical{};
        for (unsigned j = 0; j < 2*n; ++j)
            canonical[2*cls[j>>1] + (j&1)] = 2*cls[f[j]>>1] + (f[j]&1);
        return canonical;
    }

    bool matches_examples(unsigned id) const {
        for (auto [input, output] : goal.examples) {
            unsigned state = 0;
            for (unsigned i = 0; i < width; ++i) {
                unsigned next = fn[id][2*state + ((input>>i)&1)];
                if ((next&1) != ((output>>i)&1)) return false;
                state = next >> 1;
            }
        }
        return true;
    }

    // Is there one common input word for which the two outputs match?
    bool feasible(unsigned id) {
        if (goal.concrete_only) return fn[id] == expected;
        if (answer[id] >= 0) return answer[id] != 0;
        if (!matches_examples(id)) {
            answer[id] = 0;
            return false;
        }
        uint64_t current = 1;
        for (unsigned i = 0; i < width && current; ++i) {
            metrics.charge<4>(metrics.transitions);
            uint64_t next = 0;
            while (current) {
                unsigned j = std::countr_zero(current);
                current &= current - 1;
                for (unsigned bit : {0u,1u}) {
                    unsigned x = fn[id][2*(j>>2)+bit];
                    unsigned t = goal.steps[i][j&3][2*bit+(x&1)];
                    if (t != Goal::reject) next |= uint64_t(1) << (4*(x>>1) + t);
                }
            }
            current = next;
        }
        answer[id] = current != 0;
        return current != 0;
    }

    // An ordinary schedule counts all accepting inputs, rather than a
    // Boolean existence flag. Each path fixes all latent bits, and the
    // uniqueness proof guarantees exactly one complete extension.
    uint64_t multiplicity(unsigned id) const {
        std::array<uint64_t,64> current{};
        current[0] = 1;
        for (unsigned i = 0; i < width; ++i) {
            metrics.charge<4>(metrics.transitions);
            std::array<uint64_t,64> next{};
            for (unsigned j = 0; j < current.size(); ++j) if (current[j]) {
                for (unsigned bit : {0u,1u}) {
                    unsigned out = fn[id][2*(j>>2)+bit];
                    unsigned t = goal.steps[i][j&3][2*bit+(out&1)];
                    if (t != Goal::reject) next[4*(out>>1) + t] += current[j];
                }
            }
            current = next;
        }
        return std::accumulate(current.begin(),current.end(),uint64_t(0));
    }

    // The kth moment sums over k distinct sampled positions. For a new
    // sampled position the previous sample is exactly the union of the
    // retained positions and the distinct operands. Mark only needed sizes.
    void mark(unsigned set, int k) {
        if (k < 0 || k > std::popcount(set)) return;
        require(k <= 6, "sample-size-limit");
        if (need[set] & (1u<<k)) return;
        need[set] |= 1u<<k;
        for (unsigned x = set; x; x &= x-1) {
            unsigned j = std::countr_zero(x), old = set ^ (1u<<j);
            mark(old, k);
            if (k) for (int w = std::max(k-1, int(ops[j].arity != 0)); w <= k-1+int(ops[j].arity); ++w)
                mark(old, w);
        }
    }
    void add(Layer &dst, const Sample &key, uint64_t weight) {
        if (weight && dst.add(key, weight)) {
            peak = std::max(peak, ++live);
            require(live <= 15'000'000, "sample-count-limit");
        }
    }
    void extend(unsigned set, unsigned w, const Layer::Entry &e) {
        unsigned d = std::popcount(set);
        for (unsigned rem = full ^ set; rem; rem &= rem - 1) {
            metrics.charge<4>(metrics.transitions);
            unsigned k = std::countr_zero(rem), next = set | (1u<<k), r = ops[k].arity;
            if (next == full && !ops[k].final_allowed) continue;
            if (need[next] & (1u<<w)) {
                unsigned factor = r == 2 ? d*d : r ? d : 1;
                require(!factor || e.weight <= UINT64_MAX / factor);
                add(dp[next][w], e.key, e.weight * factor);
            }
            // For a symmetric binary instruction, swapping two distinct
            // operand positions changes only the projected selector tuple.
            unsigned wanted = next == full ? 2 : need[next];
            bool symmetric = commutative[k];
            for (unsigned i = 0; i < (r ? w : 1); ++i)
                for (unsigned j = symmetric ? i : 0; j < (r > 1 ? w : 1); ++j) {
                    unsigned operands = (r ? 1u<<i : 0) | (r > 1 ? 1u<<j : 0);
                    unsigned min_size = w + 1 - std::popcount(operands);
                    if (!(wanted & ((1u<<(w+2)) - (1u<<min_size)))) continue;
                    unsigned v = apply(k, r ? e.key[i] : 0, r > 1 ? e.key[j] : 0);
                    uint64_t weight = e.weight;
                    if (symmetric && i != j) {
                        require(weight <= UINT64_MAX/2);
                        weight *= 2;
                    }
                    // Drop any subset of the operand positions. Dropping
                    // a nonoperand would count the same outcome twice.
                    for (unsigned drop = operands;;drop = (drop-1)&operands) {
                        metrics.charge<4>(metrics.transitions);
                        require(++work <= 1'500'000'000, "transition-limit");
                        unsigned l = w + 1 - std::popcount(drop);
                        if (wanted & (1u<<l)) {
                            if (next == full) {
                                require(candidates <= UINT64_MAX - weight);
                                candidates += weight;
                                if (metrics.count_all) {
                                    if (v >= frequency.size()) frequency.resize(v+1);
                                    frequency[v] += weight;
                                } else if (feasible(v)) accepted += weight;
                            } else {
                                Sample out{};
                                unsigned t = 0;
                                for (unsigned b = 0; b < w; ++b)
                                    if (!(drop & (1u<<b))) out[t++] = e.key[b];
                                while (t && out[t-1] > v) { out[t] = out[t-1]; --t; }
                                out[t] = v;
                                add(dp[next][l], out, weight);
                            }
                        }
                        if (!drop) break;
                    }
                }
        }
    }
    mpz_class run() {
        // For each function, multiplicity is bounded by 2^width. For each
        // bucket, frequency is bounded by the checked sum of candidates.
        if (metrics.count_all) require(width < 64 && !goal.concrete_only);
        for (unsigned k = 0; k < ops.size(); ++k) if (ops[k].final_allowed)
            for (unsigned w = ops[k].arity ? 1 : 0; w <= ops[k].arity; ++w)
                mark(full ^ (1u<<k), int(w));
        add(dp[0][0], Sample{}, 1);
        for (unsigned d = 0; d < ops.size(); ++d) {
            for (unsigned set = 0; set < full; ++set) {
                if (unsigned(std::popcount(set)) != d) continue;
                for (unsigned w = 0; w <= 6; ++w) {
                    auto &src = dp[set][w];
                    for (const auto &e : src.rows) extend(set, w, e);
                    live -= src.rows.size();
                    src = Layer{};
                }
            }
        }
        mpz_class result(std::to_string(accepted));
        for (unsigned i = 0; i < frequency.size(); ++i) if (frequency[i] && matches_examples(i)) {
            mpz_class paths(std::to_string(multiplicity(i)));
            result += paths * mpz_class(std::to_string(frequency[i]));
        }
        return result;
    }
};
} // namespace GanakInt::guarded::detail::schedule
