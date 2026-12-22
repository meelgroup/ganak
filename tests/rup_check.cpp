/******************************************
Copyright (C) 2023 Authors of GANAK, see AUTHORS file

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


// Whatever RupChecker accepts must be implied, for random clauses and random hints.

#include <cstdint>
#include <iostream>
#include <random>
#include <vector>

#include "rup_check.hpp"

namespace {
constexpr int NV = 5;

bool sat(const std::vector<int>& cl, uint32_t m) {
  for (int l : cl) if (((m >> (std::abs(l) - 1)) & 1) == (l > 0 ? 1u : 0u)) return true;
  return false;
}

int failed(const char* what) {
  std::cerr << "FAILED: " << what << "\n";
  return 1;
}
}  // namespace

int main() {
  std::mt19937 rnd(1);
  auto below = [&](uint32_t n) { return (int)(rnd() % n); };
  auto rand_cl = [&](int len) {
    std::vector<int> cl;
    for (int i = 0; i < len; i++) cl.push_back((below(NV) + 1) * (below(2) ? 1 : -1));
    return cl;
  };
  uint64_t accepted = 0, rejected = 0;
  for (int it = 0; it < 400000; it++) {
    RupChecker c;
    std::vector<std::vector<int>> in;
    const int n = 1 + below(8);
    for (int i = 0; i < n; i++) {
      in.push_back(rand_cl(1 + below(3)));
      c.add_input(i, in.back());
    }
    std::vector<int64_t> hints;
    for (int i = below(6); i > 0; i--) hints.push_back(below((uint32_t)n + (below(20) == 0)));
    const auto cl = rand_cl(below(4));
    if (!c.add_derived(100, cl, hints)) { rejected++; continue; }
    accepted++;
    for (uint32_t m = 0; m < (1u << NV); m++) {
      bool all = true;
      for (int64_t h : hints) all = all && (h >= n || sat(in[(size_t)h], m));
      if (all && !sat(cl, m)) return failed("accepted a clause its hints do not imply");
    }
  }
  if (accepted < 1000 || rejected < 1000) return failed("the random cases are one-sided");

  RupChecker c;
  c.add_input(1, {1, 2});
  c.add_input(2, {-1, 2});
  c.add_input(3, {-2, 3});
  if (!c.add_derived(4, {2}, {1, 2})) return failed("resolvent rejected");
  if (!c.add_derived(5, {3}, {4, 3})) return failed("use of a derived clause rejected");
  c.del(4);
  if (c.add_derived(6, {3}, {4, 3})) return failed("deleted hint accepted");
  if (c.add_derived(7, {3}, {1, 2, 3})) return failed("accepted a step after a failed one");
  std::cout << "accepted " << accepted << " rejected " << rejected << "\n";
  return 0;
}
