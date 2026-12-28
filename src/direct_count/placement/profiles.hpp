// SPDX-License-Identifier: MIT
#pragma once

#include "placement_count.hpp"

#include <iterator>

namespace GanakInt::placement {

// One bit per unequal pair of prices left after detecting constants.
// fixed[v] is 2 for those varying bits. Otherwise it gives a constant
// polarity, arbitrary if the two prices agree.
struct Profiles {
    std::vector<unsigned> variables;
    std::vector<uint8_t> fixed;
    std::vector<uint64_t> frequency;
};

namespace detail {

// A label's domain is represented by one bit per placement. For each
// placement, store its compatibility with every later domain. Intersect
// those suffixes while descending the join, never copying a placement.
class ProfileJoin {
    using C = Cells<2>;
    circuit::Budget &work;
    std::vector<std::vector<C>> domains;
    std::vector<unsigned> order;
    struct Level {
        std::vector<unsigned> toggle;
        std::vector<uint64_t> compatible, live;
        unsigned words;
    };
    std::vector<Level> levels;
    Profiles out;

    unsigned prepare(const Structure &s, unsigned forced) {
        std::vector<std::vector<unsigned>> mark(domains.size(), std::vector<unsigned>(s.cells));
        for (unsigned i = 0; i < out.variables.size(); ++i) {
            unsigned v = out.variables[i];
            mark[s.label[v]][s.cell[v]] |= 1u << i;
        }
        // Assume the forced label owns every cell initially. Taking a
        // cell toggles that label off and the selected label on. Since
        // no two placements overlap, each such bit flips at most once.
        unsigned key = 0;
        for (auto mask : mark[forced]) key |= mask;
        unsigned width = 0;
        levels.resize(order.size());
        for (unsigned i = order.size(); i--;) {
            auto &level = levels[i];
            unsigned label = order[i];
            const auto &here = domains[label];
            work.charge(here.size() * (s.cells + 64ULL * width));
            level.compatible.assign(here.size() * width, 0);
            for (unsigned p = 0; p < here.size(); ++p) {
                unsigned bits = 0;
                for (unsigned c = 0; c < s.cells; ++c)
                    if (here[p].has(c)) bits |= mark[label][c] | mark[forced][c];
                level.toggle.push_back(bits);
                unsigned start = p * width;
                for (unsigned j = i + 1; j < order.size(); ++j) {
                    const auto &others = domains[order[j]];
                    for (unsigned q = 0; q < others.size(); ++q)
                        if (here[p].disjoint(others[q]))
                            level.compatible[start + q / 64] |= uint64_t(1) << (q % 64);
                    start += levels[j].words;
                }
            }
            level.words = (here.size() + 63) / 64;
            width += level.words;
            level.live.resize(width);
        }
        // The root has all placements live, excluding padding bits.
        auto &root = levels.front().live;
        unsigned start = 0;
        for (auto &level : levels) {
            for (unsigned i = 0; i < level.toggle.size(); ++i)
                root[start + i / 64] |= uint64_t(1) << (i % 64);
            start += level.words;
        }
        work.charge(uint64_t(1) << out.variables.size());
        out.frequency.resize(1u << out.variables.size());
        return key;
    }

    struct Option {
        C cells;
        unsigned bits;
        uint64_t third, last;
    };
    using Options = std::vector<Option>;
    std::array<Options, 4> tail;

    static size_t score(size_t n) { return n <= 64 ? n : 0; }

    static uint64_t pairs(uint64_t a, uint64_t b, uint64_t c, uint64_t d) {
        return a * b + (a + b) * (c + d) + c * d;
    }

    // Compress the final two live domains into single words. For
    // every compatible pair in the first two domains, the remaining
    // alternatives are determined by just three mask intersections.
    bool finish(unsigned depth, unsigned key) {
        const auto &live = levels[depth].live;
        work.charge(live.size());
        unsigned start = 0;
        std::array<Options*, 4> groups;
        for (unsigned i = 0; i < 4; ++i) {
            auto &group = tail[i];
            group.clear();
            const auto &level = levels[depth + i];
            const auto &domain = domains[order[depth + i]];
            for (unsigned j = 0; j < level.words; ++j) {
                uint64_t bits = live[start++];
                work.charge(std::popcount(bits));
                for (; bits; bits &= bits - 1) {
                    unsigned p = 64 * j + std::countr_zero(bits);
                    group.push_back({domain[p], level.toggle[p], 0, 0});
                }
            }
            if (group.empty()) return true;
            groups[i] = &group;
        }
        // Keep wide domains outside the masks. If three are too
        // wide, the general join handles this subtree.
        std::sort(groups.begin(), groups.end(), [](auto a, auto b) {
            return score(a->size()) < score(b->size());
        });
        auto &a = *groups[0], &b = *groups[1], &c = *groups[2], &d = *groups[3];
        if (c.size() > 64) return false;
        auto support = [](const Option &x, const Options &row) {
            uint64_t bits = 0;
            for (unsigned i = 0; i < row.size(); ++i)
                bits |= uint64_t(x.cells.disjoint(row[i].cells)) << i;
            return bits;
        };
        work.charge(pairs(a.size(), b.size(), c.size(), d.size()));
        for (auto list : {&a, &b})
            for (auto &row : *list) {
                row.third = support(row, c);
                row.last = support(row, d);
            }
        for (auto &row : c) row.last = support(row, d);
        for (const auto &x : a)
            for (const auto &y : b) {
                if (!x.cells.disjoint(y.cells)) continue;
                uint64_t last = x.last & y.last;
                if (!last) continue;
                uint64_t third = x.third & y.third;
                work.charge(std::popcount(third));
                unsigned tag = key ^ x.bits ^ y.bits;
                for (; third; third &= third - 1) {
                    const auto &z = c[std::countr_zero(third)];
                    uint64_t remaining = last & z.last;
                    work.charge(std::popcount(remaining));
                    for (; remaining; remaining &= remaining - 1)
                        ++out.frequency[tag ^ z.bits ^ d[std::countr_zero(remaining)].bits];
                }
            }
        return true;
    }

    void descend(unsigned depth, unsigned p) {
        const auto &level = levels[depth];
        auto &next = levels[depth + 1].live;
        for (unsigned w = 0; w < next.size(); ++w)
            next[w] = level.live[level.words + w] & level.compatible[p * next.size() + w];
    }

    // Estimate the cost charged by finish(), excluding the data-dependent
    // triples and histogram increments. There is no descent into a packed
    // tail. In particular a pair with empty last intersection costs only
    // the pair check. On a wide tail finish() falls back to visit().
    bool estimate_finish(unsigned depth, double weight, double &cost) {
        const auto &live = levels[depth].live;
        work.charge(live.size() + 16);
        cost += weight * live.size();
        std::array<unsigned, 4> count{};
        unsigned start = 0;
        for (unsigned i = 0; i < 4; ++i) {
            for (unsigned j = 0; j < levels[depth + i].words; ++j)
                count[i] += std::popcount(live[start++]);
            cost += weight * count[i];
            if (!count[i]) return true;
        }
        std::sort(count.begin(), count.end(), [](unsigned x, unsigned y) { return score(x) < score(y); });
        if (count[2] > 64) return false;
        cost += weight * pairs(count[0], count[1], count[2], count[3]);
        return true;
    }

    // Knuth sampling of visit()'s charged work. Probe the same suffix
    // masks, leaving the root untouched. Use a lower median of means
    // capped at the overall mean to weaken outlier-driven rejections.
    double estimate() {
        std::array<double, 8> groups{};
        constexpr unsigned samples = 8;
        uint64_t rng = 0x2545F4914F6CDD1DULL;
        for (double &group : groups) for (unsigned trial = 0; trial < samples; ++trial) {
            double weight = 1;
            for (unsigned depth = 0; depth < levels.size(); ++depth) {
                if (depth + 4 == levels.size() && estimate_finish(depth, weight, group)) break;
                const auto &level = levels[depth];
                work.charge(level.words);
                unsigned count = 0;
                for (unsigned i = 0; i < level.words; ++i) count += std::popcount(level.live[i]);
                group += weight * level.words;
                if (!count) break;
                weight *= count;
                group += weight * (level.live.size() - level.words + 1);
                if (depth + 1 == levels.size()) break;

                // Choose by rank across all words, including a partial last word.
                rng ^= rng << 13;
                rng ^= rng >> 7;
                rng ^= rng << 17;
                unsigned rank = rng % count;
                work.charge(level.live.size());
                unsigned word = 0;
                while (rank >= unsigned(std::popcount(level.live[word]))) {
                    rank -= std::popcount(level.live[word]);
                    ++word;
                }
                auto bits = level.live[word];
                work.charge(rank);
                for (; rank; --rank) bits &= bits - 1;
                descend(depth, 64 * word + std::countr_zero(bits));
            }
        }
        work.charge(64);
        double total = 0;
        for (double g : groups) total += g;
        std::sort(groups.begin(), groups.end());
        return std::min(groups[3], total / groups.size()) / samples;
    }

    void visit(unsigned depth, unsigned key) {
        const auto &level = levels[depth];
        if (depth + 4 == levels.size() && finish(depth, key)) return;
        const unsigned width = level.live.size() - level.words;
        work.charge(level.words);
        for (unsigned j = 0; j < level.words; ++j) {
            uint64_t bits = level.live[j];
            // One charged candidate per histogram increment. Even with
            // the maximum 64-bit budget a bin cannot overflow.
            work.charge(uint64_t(std::popcount(bits)) * (width + 1));
            for (; bits; bits &= bits - 1) {
                unsigned p = 64 * j + std::countr_zero(bits);
                unsigned next_key = key ^ level.toggle[p];
                if (!width) {
                    ++out.frequency[next_key];
                    continue;
                }
                descend(depth, p);
                visit(depth + 1, next_key);
            }
        }
    }

public:
    explicit ProfileJoin(circuit::Budget &budget) : work(budget) {}

    std::optional<Profiles> count(const Structure &s, const std::vector<uint8_t> &unequal,
                                   uint64_t max_domain, std::string &detail) {
        // At most 15 joined domains of 2048 placements. The pair
        // tables use at most C(15,2)*2048^2/8 bytes and the histogram
        // at most 2^20 64-bit counters.
        const unsigned k = s.scopes.size();
        if (k < 2 || k > 16 || s.cells > 128 || s.label.size() != unequal.size()) return {};
        if (s.contradictory) {
            detail = "contradictory units";
            return Profiles{};
        }
        Stats stats;
        Counter<2> counter(s, work.remaining(), stats);
        auto free = counter.free_labels();
        if (std::none_of(free.begin(), free.end(), [](auto v) { return v; })) return {};
        const auto cap = std::min<uint64_t>(16384, max_domain);
        domains.resize(k);
        for (unsigned i = 0; i < k; ++i) {
            auto before = stats.enum_nodes;
            bool ok = counter.enumerate(i, domains[i], cap);
            work.charge(stats.enum_nodes - before);
            if (!ok) {
                detail = "domain limit " + std::to_string(cap);
                return {};
            }
            if (domains[i].empty()) {
                detail = "empty domain";
                return Profiles{};
            }
            order.push_back(i);
        }
        std::stable_sort(order.begin(), order.end(), [&](unsigned i, unsigned j) {
            return domains[i].size() < domains[j].size();
        });
        // Save the widest eligible domain for last. Its placement
        // is the complement of the union of all other placements.
        auto pos = std::find_if(order.rbegin(), order.rend(), [&](auto i) { return free[i]; });
        const unsigned forced = *pos;
        order.erase(std::prev(pos.base()));
        if (domains[order.back()].size() > 2048) {
            detail = "join width";
            return {};
        }
        out.fixed.resize(unequal.size());
        for (unsigned v = 0; v < unequal.size(); ++v) {
            if (!unequal[v]) continue;
            const auto &list = domains[s.label[v]];
            work.charge(list.size());
            bool any = false, all = true;
            for (const C &cells : list) {
                any |= cells.has(s.cell[v]);
                all &= cells.has(s.cell[v]);
            }
            if (any && !all) {
                out.variables.push_back(v);
                out.fixed[v] = 2;
            } else out.fixed[v] = all;
        }
        detail = std::to_string(k) + " labels, " + std::to_string(out.variables.size()) + " active prices";
        if (out.variables.size() > 20) {
            detail += " (profile limit)";
            return {};
        }
        const unsigned initial = prepare(s, forced);
        const auto before = work.used();
        const double cost = estimate();
        detail += ", estimated work " + std::to_string(cost) + ", probe work " +
                  std::to_string(work.used() - before);
        if (cost > 4.0 * work.remaining()) {
            detail += " (estimated join too large)";
            return {};
        }
        visit(0, initial);
        return std::move(out);
    }
};

} // namespace detail
} // namespace GanakInt::placement
