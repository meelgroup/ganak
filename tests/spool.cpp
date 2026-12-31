// SPDX-License-Identifier: MIT

// Unit test of proof/spool.hpp: records come back in both orders, from memory and from a file.

#include <cstdint>
#include <iostream>
#include <vector>

#include "proof/spool.hpp"

using GanakInt::Spool;

namespace {
int failures = 0;

std::vector<int> lits_of(const uint64_t i) {
  std::vector<int> r;
  for (uint64_t k = 0; k < i % 7; k++) r.push_back((int)(i * 1000003 + k) * (k % 2 ? 1 : -1));
  return r;
}

void test(const uint64_t n, const size_t block) {
  Spool s("spool_test.out", block);
  for (uint64_t i = 0; i < n; i++) {
    s.num(i << 40);
    s.literals(lits_of(i));
    s.end_record();
  }
  auto fail = [&](const char* m) {
    failures++;
    std::cerr << "FAILED: " << n << " records, block " << block << ": " << m << std::endl;
  };
  uint64_t bad = 0;
  std::vector<int> ls;
  auto check = [&](const uint64_t i, Spool::Record r) {
    bad += r.num() != i << 40;
    r.literals(ls);
    bad += ls != lits_of(i);
  };
  uint64_t at = n;
  s.backward([&](const uint64_t i, const Spool::Record& r) { bad += i != --at; check(i, r); });
  if (at != 0) fail("not all backward");
  s.forward([&](const uint64_t i, const Spool::Record& r) { bad += i != at++; check(i, r); });
  if (at != n || s.size() != n) fail("not all forward");
  if (bad != 0) fail("another record");
  if (s.failed) fail("the file does not work");
}
}

int main() {
  for (const size_t block : {1, 100, 4096, 1 << 26}) for (const uint64_t n : {0, 1, 2, 1000}) test(n, block);
  return failures == 0 ? 0 : 1;
}
