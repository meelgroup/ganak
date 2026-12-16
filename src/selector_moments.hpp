/******************************************
Copyright (C) 2026 Authors of GANAK, see AUTHORS file

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
***********************************************/
// Inclusion-exclusion for repeated selector blocks with a small row separator.
#pragma once
#include "selector_tables.hpp"
#include <set>

namespace GanakInt::selector::moments {

// F(T) counts assignments to one block with all selectors outside T false.
// For k identical blocks, inclusion-exclusion gives the full count as
//   sum_T (-1)^(rows - |T|) F(T)^k.
// Partition the rows so that after fixing a small separator, F = L + R.
// The binomial theorem then needs only the signed moments of each side,
// avoiding a table indexed by all subsets of rows.
inline constexpr unsigned max_rows = 40, max_blocks = 12, max_width = 12;

// A legal subcube lets us choose any subset of the selectors in its support.
// H[S] counts subcubes with exactly that support, including the empty support.
using Supports = std::map<Word, Word>;

inline Supports supports(unsigned width, const Block& block, Budget& budget) {
  Supports result;
  for (Point fixed = 0; fixed < (1u << width); ++fixed) {
    budget.spend((Word{1} << std::popcount(fixed)) *
                 (1 + block.forbidden.size() + block.required.size()));
    for (Point value = fixed;; value = (value-1) & fixed) {
      auto contains = [&](Point p) { return (p & fixed) == value; };
      if (std::none_of(block.forbidden.begin(), block.forbidden.end(), contains)) {
        Word mask = 0;
        for (unsigned i = 0; i < block.required.size(); ++i)
          if (contains(block.required[i])) mask |= Word{1} << i;
        ++result[mask];
      }
      if (!value) break;
    }
  }
  return result;
}

inline Word binomial(unsigned n, unsigned k) {
  Word result = 1;
  for (unsigned i = 1; i <= k; ++i) result = result * (n-i+1) / i;
  return result;
}

// GMP's native integer overload takes a long, which is 32 bits on Windows.
inline auto gmp_operand(int64_t value) {
  if constexpr (sizeof(long) >= sizeof(int64_t)) {
    return static_cast<long>(value);
  } else {
    mpz_class result;
    const Word magnitude = value < 0 ? -Word(value) : Word(value);
    mpz_import(result.get_mpz_t(), 1, 1, sizeof(magnitude), 0, 0, &magnitude);
    if (value < 0) result = -result;
    return result;
  }
}

// Equal points occur together in every support. For m copies, a single
// representative mask for t allowed copies has weight (-1)^(m-t) C(m,t).
struct State { Word allowed; int64_t weight; };
inline std::vector<State> states(const std::vector<Word>& groups) {
  std::vector<State> result{{0, 1}};
  for (Word group : groups) {
    const unsigned m = std::popcount(group);
    std::vector<State> next;
    next.reserve(result.size() * (m+1));
    Word remaining = group;
    for (unsigned t = 0; t <= m; ++t) {
      if (t) remaining &= remaining-1;
      const Word allowed = group ^ remaining;
      const int64_t weight = int64_t(binomial(m, t)) * ((m-t) % 2 ? -1 : 1);
      for (auto s : result) next.push_back({s.allowed | allowed, s.weight * weight});
    }
    result.swap(next);
  }
  return result;
}

// A side is a mixed-radix table, with a digit 0..m per group of m rows.
// Accumulate the supports once, then reuse their indices for each separator.
class Side {
  struct Term { Word mask, multiplicity; size_t index; };
  std::vector<Term> terms;
  std::vector<Word> groups;
  std::vector<State> choices;
  std::vector<Word> values;

public:
  explicit Side(const std::vector<Word>& rows)
      : groups(rows), choices(states(groups)), values(choices.size()) {}

  void add_support(Word mask, Word multiplicity) {
    // Before the transform each digit is just absent (0) or present (1).
    size_t index = 0, stride = 1;
    for (Word group : groups) {
      if (mask & group) index += stride;
      stride *= 1 + std::popcount(group);
    }
    terms.push_back({mask, multiplicity, index});
  }

  void moments(Word allowed, std::vector<mpz_class>& sums) {
    std::fill(values.begin(), values.end(), 0);
    for (const auto& t : terms)
      values[t.index] += t.multiplicity << std::popcount(allowed & t.mask);

    // At one group the two input bins (absent, present) contribute
    // a + 2^t b for t allowed copies. Transform in place, one group at a time.
    size_t stride = 1;
    for (Word g : groups) {
      const unsigned m = std::popcount(g);
      for (size_t base = 0; base < values.size(); base += (m+1)*stride) {
        for (size_t j = base; j < base+stride; ++j) {
          const Word a = values[j], b = values[j+stride];
          for (unsigned t = 0; t <= m; ++t) values[j+t*stride] = a + (b << t);
        }
      }
      stride *= m+1;
    }
    std::fill(sums.begin(), sums.end(), 0);
    mpz_class power;
    for (size_t j = 0; j < choices.size(); ++j) {
      power = gmp_operand(choices[j].weight);
      const auto base = gmp_operand(values[j]);
      sums[0] += power;
      for (size_t i = 1; i < sums.size(); ++i) {
        power *= base;
        sums[i] += power;
      }
    }
  }
};

struct Partition { Word left, right; };

// Find two sides that no support intersects simultaneously. The other rows
// form the separator. For each possible left side the largest compatible
// right side is an intersection of non-neighborhoods, and vice versa.
inline Partition split(const std::vector<Word>& groups, Word all,
                       const Supports& hist, Budget& budget) {
  budget.spend(groups.size() * hist.size());
  std::vector<Word> compatible;
  std::set<Word> candidates{all};
  for (Word g : groups) {
    Word other = all ^ g;
    for (const auto& [mask, count] : hist)
      if (mask & g) other &= ~mask;
    compatible.push_back(other);
    budget.spend(candidates.size());
    const std::vector<Word> previous(candidates.begin(), candidates.end());
    for (Word subset : previous) candidates.insert(subset & other);
    if (candidates.size() > 4096) throw LimitReached{};
  }
  budget.spend(candidates.size() * groups.size());
  Partition best{};
  Word best_evaluations = 0, cost = 0;
  for (Word left : candidates) {
    Word right = all;
    for (size_t i = 0; i < groups.size(); ++i)
      if (left & groups[i]) right &= compatible[i];
    Word left_size = 1, right_size = 1, separators = 1;
    for (Word g : groups) {
      const Word radix = 1 + std::popcount(g);
      if (left & g) left_size *= radix;
      else if (right & g) right_size *= radix;
      else separators *= radix;
    }
    // Cap memory separately. Estimate work in support and table entries.
    // Each table entry costs up to 18 transform passes, k GMP multiplies
    // and k+1 additions.
    if (std::max({left_size, right_size, separators}) > (1u << 18)) continue;
    const Word evaluations = separators * (left_size + right_size);
    const Word work = evaluations + separators * hist.size();
    // Prefer fewer GMP evaluations among the plans that fit the budget.
    if (work <= budget.left && (!best_evaluations || evaluations < best_evaluations)) {
      best_evaluations = evaluations;
      cost = work;
      best = {left, right};
    }
  }
  if (!best_evaluations) throw LimitReached{};
  budget.spend(cost);
  return best;
}

// Each allowed selector in a support S contributes a binary choice, so
// F(T) = sum_S H[S] 2^|S intersect T|. No support meets both sides.
inline mpz_class count(unsigned width, const Block& block, unsigned k, Budget& budget) {
  const size_t rows = block.required.size();
  // F and every partial transform are at most 3^12 * 2^40 < 2^60.
  // Signed weights have magnitude at most 2^40. Powers and sums use GMP.
  if (!width || width > max_width || !rows || rows > max_rows || k < 2 || k > max_blocks)
    throw LimitReached{};
  const auto hist = supports(width, block, budget);
  const Word all = (Word{1} << rows)-1;
  Word possible = 0;
  for (const auto& [mask, n] : hist) possible |= mask;
  if (possible != all) return 0;

  std::map<Point, Word> by_point;
  for (unsigned i = 0; i < rows; ++i) by_point[block.required[i]] |= Word{1} << i;
  std::vector<Word> groups;
  for (const auto& [point, mask] : by_point) groups.push_back(mask);
  const auto [left, right] = split(groups, all, hist, budget);
  std::vector<Word> left_groups, right_groups, separator;
  for (Word g : groups) {
    if (g & left) left_groups.push_back(g);
    else if (g & right) right_groups.push_back(g);
    else separator.push_back(g);
  }

  Side a(left_groups), b(right_groups);
  // Assign supports meeting neither side to the left exactly once.
  for (const auto& [mask, n] : hist) {
    if (mask & right) b.add_support(mask, n);
    else a.add_support(mask, n);
  }

  std::vector<mpz_class> left_moments(k+1), right_moments(k+1);
  mpz_class answer = 0, subtotal;
  for (auto [allowed, weight] : states(separator)) {
    a.moments(allowed, left_moments);
    b.moments(allowed, right_moments);
    subtotal = 0;
    for (unsigned i = 0; i <= k; ++i)
      subtotal += left_moments[i] * right_moments[k-i] * static_cast<unsigned long>(binomial(k, i));
    answer += subtotal * gmp_operand(weight);
  }
  return answer;
}
}
