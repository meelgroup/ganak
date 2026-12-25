// SPDX-License-Identifier: MIT
#pragma once
#include "count.hpp"
#include "../elimination/diagram.hpp"
#include <map>

namespace GanakInt::control::cofactors {
using namespace circuit;

// A normalized CNF is a certificate of equivalence under a signed
// renaming. Colors only choose the renaming. Even colliding colors cannot
// cause reuse unless every literal, clause boundary and variable count
// agrees. Ties merely lose opportunities to reuse an answer.
// Up to 3,000 variables. Every signed ID and the zero delimiter
// has a distinct representation in a 16-bit code unit.
inline std::u16string key(Formula f, Budget &budget, unsigned rounds = 6) {
    auto mix = [](uint64_t x) {
        x = (x ^ (x >> 31)) * 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 33)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 29);
    };
    const int n = int(f.n);
    std::vector<uint64_t> color(2 * n + 1), update(color);
    for (unsigned round = 0; round < rounds; ++round) {
        budget.charge(n);
        std::fill(update.begin(), update.end(), 0);
        for (const auto &row : f.clauses) {
            budget.charge(1 + 2 * row.size());
            uint64_t token = row.size();
            for (int l : row) token += color[n + l];
            token = mix(token);
            for (int l : row) update[n + l] += token;
        }
        for (int i = 1; i <= n; ++i) {
            auto p = mix(update[n + i]), q = mix(update[n - i]);
            color[n + i] = mix(p + 3 * q);
            color[n - i] = mix(q + 3 * p);
        }
    }
    Clause ids(n + 1), seq(n);
    std::iota(seq.begin(), seq.end(), 1);
    std::stable_sort(seq.begin(), seq.end(), [&](int a, int b) {
        return std::minmax(color[n + a], color[n - a]) < std::minmax(color[n + b], color[n - b]);
    });
    int next = 0;
    for (int x : seq) {
        ++next;
        ids[x] = color[n + x] > color[n - x] ? next : -next;
    }
    for (auto &row : f.clauses) {
        for (int &l : row) l = l > 0 ? ids[l] : -ids[-l];
        std::sort(row.begin(), row.end());
    }
    std::sort(f.clauses.begin(), f.clauses.end());
    std::u16string result(1, char16_t(n));
    for (auto &row : f.clauses) {
        for (int l : row) result.push_back(char16_t(l));
        result.push_back(0);
    }
    return result;
}

// The trusted SAT enumerator has certified a complete, disjoint cover.
// A single unsupported cofactor invalidates this entire attempt.
inline std::optional<mpz_class> count(const Formula &f, const Clauses &patterns, unsigned gates,
                                      Budget &budget, std::string &detail) {
    std::map<std::u16string, mpz_class> cache;
    uint64_t stored = 0;
    size_t hits = 0;
    mpz_class total = 0;
    for (const auto &pattern : patterns) {
        budget.charge(f.clauses.size() + pattern.size());
        auto pinned = f;
        for (int l : pattern) pinned.clauses.push_back({l});
        auto u = simplify(pinned, budget);
        if (u.unsatisfiable || u.free < gates || u.formula.n > 1024) return {};
        auto signature = key(u.formula, budget);
        mpz_class value;
        if (auto it = cache.find(signature); it != cache.end()) {
            value = it->second;
            ++hits;
        } else {
            auto z = elimination::diagram::count(u.formula, budget);
            if (!z || *z <= 0) return {};
            value = std::move(*z);
            uint64_t bytes = 160 + 4ULL * signature.size() + (u.formula.n + 8) / 8;
            if (stored + bytes <= (64u << 20)) {
                stored += bytes;
                cache.emplace(std::move(signature), value);
            }
        }
        total += value << (u.free - gates);
    }
    detail = "diagram patterns=" + std::to_string(patterns.size()) + " hits=" + std::to_string(hits);
    return total;
}
} // namespace GanakInt::control::cofactors
