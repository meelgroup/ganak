// SPDX-License-Identifier: MIT
// Read-only branching prior. No implication, unit or learned clause from
// these probes is imported into the counter.
#pragma once
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <new>
#include <random>
#include <span>
#include <utility>
#include <vector>

namespace GanakInt::control {

struct Result {
    std::vector<double> score; // empty on decline, otherwise indexed from one
    uint64_t work = 0;
    unsigned base_steps = 0, guided_steps = 0;
    unsigned candidates = 0, training = 0, baseline = 0, guided = 0;
};

namespace detail {
struct Limit {};
struct Probe {
    uint64_t limit;
    Result result;
    void spend(uint64_t amount) {
        if (amount > limit - result.work) throw Limit{};
        result.work += amount;
    }

    static int index(int lit) { return 2 * std::abs(lit) + (lit < 0); }
    std::vector<std::vector<unsigned>> occurrences;
    std::vector<int> data, units, trail;
    std::vector<int8_t> value;
    std::vector<uint64_t> reason;
    unsigned root = 0, tested = 0;
    explicit Probe(uint64_t budget) : limit(budget) {}

    // Each bit names a decision in this sample. Union the dependencies of
    // falsified literals as units fire, keeping the causes of the first conflict.
    uint64_t propagate(int lit, uint64_t cause) {
        unsigned pos = trail.size();
        if (value[std::abs(lit)]) {
            if (value[std::abs(lit)] * lit >= 0) return 0;
            if (!cause) throw Limit{};
            return reason[std::abs(lit)] | cause;
        }
        auto assign = [&](int l, uint64_t why) {
            value[std::abs(l)] = l > 0 ? 1 : -1;
            reason[std::abs(l)] = why;
            trail.push_back(l);
        };
        assign(lit, cause);
        while (pos < trail.size()) {
            const auto &affected = occurrences[index(-trail[pos++])];
            for (unsigned offset : affected) {
                spend(data[offset] + 1);
                int last = 0;
                uint64_t mask = 0;
                bool skip = false;
                for (int j = 1; j <= data[offset]; ++j) {
                    int x = data[offset + j], v = std::abs(x);
                    if (value[v] * x > 0 || (!value[v] && last)) {
                        skip = true;
                        break;
                    }
                    if (value[v])
                        mask |= reason[v];
                    else
                        last = x;
                }
                if (skip) continue;
                if (!last) {
                    if (!mask) throw Limit{}; // conflict from initial units
                    return mask;
                }
                assign(last, mask);
            }
        }
        return 0;
    }

    uint64_t trial(const std::vector<int> &sample) {
        while (trail.size() > root) {
            value[std::abs(trail.back())] = 0;
            trail.pop_back();
        }
        spend(sample.size());
        tested = 0;
        for (unsigned i = 0; i < sample.size(); ++i) {
            ++tested;
            if (auto mask = propagate(sample[i], uint64_t{1} << i)) return mask;
        }
        return 0;
    }

    template <class Visit> void run(unsigned n, unsigned end, Visit visit) {
        if (n < 16 || n > 100000 || end < 9 || end > n + 1) return;
        spend(2 * n);
        std::vector<unsigned> freq(2 * n + 2), total(2 * n + 2);
        unsigned literals = 0;
        // Signed short-clause frequencies only. Gates with many one-sided
        // consequences are potential switches. Build an index only on admission.
        visit([&](std::span<const int> row) {
            spend(row.size() + 1);
            if (row.empty() || row.size() > 1024 || (literals += row.size() + 1) > 2000000) throw Limit{};
            for (int x : row) {
                if (!x || x < -int(n) || x > int(n)) throw Limit{};
                ++total[index(x)];
                if (row.size() <= 3) ++freq[index(x)];
            }
        });
        std::vector<int> gates;
        for (int v = 1; v <= int(n); ++v) {
            for (int x : {v, -v}) {
                unsigned fanout = freq[index(-x)], reverse = freq[index(x)];
                if (fanout >= 8 && fanout >= 3 * reverse && (reverse || total[index(x)] > 1))
                    gates.push_back(x);
            }
        }
        if (gates.size() < 8 || gates.size() > 4096 || gates.size() * 3 > n) return;
        spend(literals + 4 * n);
        data.reserve(literals);
        occurrences.resize(2 * n + 2);
        value.resize(n + 1);
        reason.resize(n + 1);
        visit([&](std::span<const int> row) {
            if (row.size() == 1) units.push_back(row.front());
            unsigned offset = data.size();
            data.push_back(row.size());
            for (int x : row) {
                occurrences[index(x)].push_back(offset);
                data.push_back(x);
            }
        });
        for (int x : units) propagate(x, 0);
        root = trail.size();

        // Include upstream controls when the gate set fits one sample.
        // Always follow short antecedents of ineligible gates, for up to
        // two hops through auxiliary variables.
        constexpr unsigned sample_bits = 64;
        const bool include_parents = gates.size() < sample_bits;
        std::vector<bool> seen(n + 1);
        std::vector<int> candidates;
        for (unsigned layer = 0; layer < 3; ++layer) {
            std::vector<int> next;
            for (int x : gates) {
                int v = std::abs(x);
                if (seen[v] || value[v]) continue;
                seen[v] = true;
                if (v < int(end)) {
                    candidates.push_back(v);
                    if (layer || !include_parents) continue;
                }
                for (unsigned off : occurrences[index(x)]) {
                    spend(1 + data[off]);
                    if (data[off] > 8) continue;
                    for (int j = 1; j <= data[off]; ++j)
                        if (data[off + j] != x) next.push_back(-data[off + j]);
                }
            }
            gates.swap(next);
        }
        result.candidates = candidates.size();
        if (candidates.size() < 8 || candidates.size() > 2048) return;
        std::mt19937 rng(0x5ca1ab1e);
        std::vector<unsigned> hits(n + 1);
        std::vector<int> sample;
        unsigned width = std::min<unsigned>(sample_bits, candidates.size());
        auto draw = [&]() {
            sample.clear();
            for (unsigned i = 0; i < width; ++i) {
                std::swap(candidates[i], candidates[i + rng() % (candidates.size() - i)]);
                sample.push_back((rng() & 1) ? candidates[i] : -candidates[i]);
            }
        };
        for (unsigned k = 0; k < 64; ++k) {
            draw();
            uint64_t mask = trial(sample);
            if (std::popcount(mask) < 2) continue;
            ++result.training;
            for (; mask; mask &= mask - 1) ++hits[std::abs(sample[std::countr_zero(mask)])];
        }
        if (result.training < 8) return;

        // Compare on new partial assignments. Identical sample, polarity and
        // tie order for both prefixes. Require a clear gain before intervening.
        auto frequency = [&](int x) { return occurrences[index(x)].size() + occurrences[index(-x)].size(); };
        for (unsigned k = 0; k < 48; ++k) {
            draw();
            spend(16 * width);
            std::stable_sort(sample.begin(), sample.end(),
                             [&](int a, int b) { return frequency(a) > frequency(b); });
            auto baseline = sample;
            baseline.resize((width + 1) / 2);
            result.baseline += trial(baseline) != 0;
            result.base_steps += tested;
            std::stable_sort(sample.begin(), sample.end(),
                             [&](int a, int b) { return hits[std::abs(a)] > hits[std::abs(b)]; });
            sample.resize((width + 1) / 2);
            result.guided += trial(sample) != 0;
            result.guided_steps += tested;
        }
        // Require either 20% fewer assumptions for at least as many
        // conflicts, or at least six additional hits with a 25% lift.
        if (result.guided < result.baseline || result.guided < 8 || result.guided_steps >= result.base_steps)
            return;
        if (5 * result.guided_steps > 4 * result.base_steps &&
            (result.guided < result.baseline + 6 || 4 * result.guided < 5 * result.baseline))
            return;
        unsigned peak = *std::max_element(hits.begin(), hits.end());
        result.score.resize(n + 1);
        for (int v : candidates) result.score[v] = double(hits[v]) / peak;
    }
};
} // namespace detail

// Visit must enumerate the same normalized clauses twice, in signed DIMACS
// notation. Only variables below the exclusive support bound can earn a bonus.
template <class Visit> Result analyze(unsigned n, unsigned end, Visit visit, uint64_t work) {
    detail::Probe p(work);
    try {
        p.run(n, end, visit);
    } catch (detail::Limit &) {
    } catch (const std::bad_alloc &) {
        p.result.score.clear();
    }
    return std::move(p.result);
}

inline Result priorities(unsigned n, unsigned end, const std::vector<std::vector<int>> &rows,
                         uint64_t work = 32000000) {
    return analyze(
        n, end,
        [&](auto emit) {
            for (const auto &row : rows) emit(row);
        },
        work);
}

} // namespace GanakInt::control
