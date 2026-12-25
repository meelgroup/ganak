// SPDX-License-Identifier: MIT
#pragma once

#include "project_packed.hpp"
#include "projection_domain.hpp"
#include <bit>

namespace GanakInt::project_enum {

struct HammingStats {
    uint64_t candidates = 0, scalar = 0;
    unsigned lo = 0, hi = 0;
    size_t thresholds = 0, variables = 0;
};

namespace hamming {
constexpr uint64_t max_candidates = 10'000'000;

// Check the domain size before allocating a network or enumerating any
// points. The factors are bounded by max_show and the partial result is
// checked after every multiplication and division.
inline bool fits(unsigned width, unsigned lo, unsigned hi) {
    uint64_t remaining = max_candidates;
    for (unsigned distance = lo; distance <= hi; ++distance) {
        uint64_t ways = 1;
        for (unsigned i = 1; i <= std::min(distance, width - distance); ++i) {
            ways = ways * (width - i + 1) / i;
            if (ways > remaining)
                return false;
        }
        if (ways > remaining)
            return false;
        remaining -= ways;
    }
    return true;
}

// The compressed and original show lists have identical positions, but
// different variable IDs. Only the original CNF is used for scalar search.
template <class Formula> class Enumerator {
    const Formula &original;
    const std::vector<uint32_t> &show;
    const ScaledPrices &prices;
    Packed &packed;
    circuit::Budget &work;
    HammingStats &stats;

    std::vector<uint8_t> point;
    std::vector<uint64_t> ones;
    unsigned size = 0;
    Result result;
    mpz_class numerator = 0;

    bool has_witness(uint64_t lane) {
        ++stats.scalar;
        std::vector<Lit> fixed;
        const auto &vars = original.get_sampl_vars();
        for (unsigned j = 0; j < vars.size(); ++j)
            fixed.emplace_back(vars[j], !(ones[j] & lane));
        // One lane on the full CNF takes about 16 times as long per unit
        // as the packed sweeps. Charge the difference, so that the limit
        // also bounds the time of a domain that the sweeps cannot decide.
        const uint64_t before = work.used();
        auto answer = work.limited(work.remaining() / 16, [&](circuit::Budget &b) {
            return Search(original.get_clauses(), {}, {}, b).count(original.nVars(), fixed);
        });
        if (!answer)
            throw Decline{};
        work.charge(15 * (work.used() - before));
        return answer->models != 0;
    }

    void flush() {
        const uint64_t live = UINT64_MAX >> (64 - size);
        auto [yes, no] = packed.classify(show, ones, live);
        if ((yes & no) || ((yes | no) & ~live))
            throw Decline{};
        for (auto rest = live & ~(yes | no); rest; rest &= rest - 1) {
            const uint64_t lane = rest & -rest;
            if (has_witness(lane))
                yes |= lane;
        }
        result.models += std::popcount(yes);
        if (!prices.active.empty()) {
            work.charge(prices.active.size() * std::popcount(yes));
            for (; yes; yes &= yes - 1)
                numerator += prices.product(ones, yes & -yes);
        }
        std::fill(ones.begin(), ones.end(), 0);
        size = 0;
    }

    // Enumerate each subset of changed positions once, retaining at most
    // one batch of 64 candidates regardless of the volume of the domain.
    void visit(unsigned start, unsigned left) {
        work.charge();
        if (left) {
            for (unsigned i = start; i + left <= point.size(); ++i) {
                point[i] ^= 1;
                visit(i + 1, left - 1);
                point[i] ^= 1;
            }
            return;
        }
        ++stats.candidates;
        work.charge(point.size());
        for (unsigned j = 0; j < point.size(); ++j)
            ones[j] |= uint64_t(point[j]) << size;
        if (++size == 64)
            flush();
    }

  public:
    Enumerator(const Formula &f, const std::vector<uint32_t> &vars, const ScaledPrices &weights,
               Packed &engine, circuit::Budget &budget, HammingStats &measurements)
        : original(f), show(vars), prices(weights), packed(engine), work(budget), stats(measurements),
          ones(vars.size()) {}

    Result run(const domain::Ball &ball) {
        point = ball.center;
        for (unsigned r = ball.lo; r <= ball.hi; ++r)
            visit(0, r);
        if (size)
            flush();
        result.mass = prices.mass(prices.active.empty() ? result.models : numerator);
        return result;
    }
};
} // namespace hamming

// A distance certificate is a necessary condition only. Every point in
// the interval still needs a witness or a proof that no extension exists.
template <class Formula>
std::optional<Result> count_hamming(const Formula &f, const std::vector<Price> &prices, circuit::Budget &work,
                                    HammingStats &stats) try {
    if (!eligible_network(f))
        return {};
    const auto &show = f.get_sampl_vars();
    const auto &rows = f.get_clauses();
    const auto ball = domain::recognize(f, work.remaining());
    if (!ball)
        return {};
    work.charge(ball->work);
    if (ball->center.size() != show.size() || ball->lo > ball->hi || ball->hi > show.size() ||
        !hamming::fits(show.size(), ball->lo, ball->hi))
        return {};
    stats.lo = ball->lo;
    stats.hi = ball->hi;
    const auto net = reduction::reduce(rows, f.nVars(), show, work);
    const std::vector<Threshold> empty;
    stats.thresholds = net ? net->rules.size() : 0;
    stats.variables = net ? net->n : f.nVars();
    Packed packed(net ? net->rows : rows, stats.variables, work, net ? net->rules : empty);
    const ScaledPrices weights(show, prices);
    hamming::Enumerator enumerator(f, net ? net->show : show, weights, packed, work, stats);
    return enumerator.run(*ball);
} catch (const circuit::OutOfBudget &) {
    return {};
} catch (const Decline &) {
    return {};
}
} // namespace GanakInt::project_enum
