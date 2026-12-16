// SPDX-License-Identifier: MIT
#pragma once
#include "../api.hpp"
#if defined(__SIZEOF_INT128__)
#include "contract.hpp"
#include <cstdlib>
#include <new>
#endif

namespace Structural::separators {
inline Result solve(unsigned n, const Clauses& cs, Deadline end, std::string& detail) {
#if defined(__SIZEOF_INT128__)
    detail.clear();
    if (!n || n > 127 || cs.empty() || cs.size() > 2*n) return {};
    try {
        check(end);
        std::vector<Clause> input;
        size_t terms = 0;
        for (const auto& c : cs) {
            if ((terms += c.size()) > 6*n) return {};
            Clause clause;
            for (int x : c) {
                if (!x || x < -int(n) || x > int(n)) return {};
                Mask bit = Mask(1) << (std::abs(x)-1);
                if (clause.vars & bit) return {};
                clause.vars |= bit;
                if (x < 0) clause.forbidden |= bit;
            }
            input.push_back(clause);
        }
        Buckets search(input);
        auto initial = n <= 18 || cs.size() < 4 ? std::vector<int>(cs.size()) : search.improve(end);
        Plan best(input, initial, end);
        // Keep the cheapest exact schedule across a small number of reheats.
        // On the last passes increase the cost of large joint assignments.
        for (int attempt = 1; attempt < 8 && best.work > 0x1p30; ++attempt) {
            Plan candidate(input, search.improve(end, attempt < 5 ? 1. : 4.), end);
            if (candidate.work < best.work) best = std::move(candidate);
        }
        if (best.work > max_work) return {};
        detail = "width " + std::to_string(best.width) + " joint " + std::to_string(best.peak)
               + " slices " + std::to_string(1u << bits(best.fixed))
               + " logwork " + std::to_string(std::log2(best.work));
        auto z = Counter{input, best, end}.run(n);
        check(end);
        return z;
    } catch (const Decline&) { return {}; }
      catch (const std::bad_alloc&) { return {}; }
#else
    (void)n; (void)cs; (void)end; (void)detail;
    return {};
#endif
}
} // namespace Structural::separators
