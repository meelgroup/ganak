// SPDX-License-Identifier: MIT
#pragma once

#include "completion_limits.hpp"
#include "formula.hpp"

namespace GanakInt::circuit::completion {

// Start with the full visible domain. Add the signed size of each
// nonempty intersection. A zero prunes its supersets, an unknown size
// invalidates the entire result. Never materialize the power set.
template <class Intersection>
inline std::optional<mpz_class> complement(size_t shown, size_t sets, Budget &b, Intersection &state) {
    if (sets > max_rounds) return {};
    unsigned intersections = 0;
    mpz_class answer = mpz_class(1) << shown;
    auto visit = [&](auto &self, size_t start, bool subtract) -> bool {
        for (size_t i = start; i < sets; ++i) {
            const auto before = state.size();
            auto count = state.intersect(i);
            if (!count) return false;
            if (*count != 0) {
                if (++intersections > max_intersections) return false;
                b.charge(1 + shown / 64);
                if (subtract) answer -= *count;
                else answer += *count;
                if (!self(self, i + 1, !subtract)) return false;
            }
            state.restore(before);
        }
        return true;
    };
    if (!visit(visit, 0, true)) return {};
    return answer;
}

inline std::optional<mpz_class> complement(int n, size_t shown, const Clauses &excluded, Budget &b) {
    struct Cubes {
        size_t shown;
        const Clauses &excluded;
        Budget &budget;
        Clause assigned, trail;

        size_t size() const { return trail.size(); }

        std::optional<mpz_class> intersect(size_t i) {
            budget.charge(1 + excluded[i].size());
            for (int l : excluded[i]) {
                int &mark = assigned[var_of(l)];
                if (mark == -l) return mpz_class(0);
                if (!mark) {
                    mark = l;
                    trail.push_back(var_of(l));
                }
            }
            return mpz_class(1) << (shown - trail.size());
        }

        void restore(size_t before) {
            while (trail.size() > before) {
                assigned[trail.back()] = 0;
                trail.pop_back();
            }
        }
    };
    b.charge(n);
    Cubes cubes{shown, excluded, b, Clause(n + 1), {}};
    return complement(shown, excluded.size(), b, cubes);
}

} // namespace GanakInt::circuit::completion
