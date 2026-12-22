// The sweep of src/sweep_proof.hpp against exhaustive counts on tiny CNFs.
#include "../src/sweep_proof.hpp"
#include <iostream>
#include <random>
#include <sstream>

using namespace GanakInt;
using Clauses = std::vector<std::vector<int>>;

static uint64_t brute(int n, const Clauses& cls) {
  uint64_t count = 0;
  for (unsigned a = 0; a < 1u << n; ++a)
    count += std::all_of(cls.begin(), cls.end(), [&](const auto& c) {
      return std::any_of(c.begin(), c.end(), [&](int l) { return (a >> (std::abs(l) - 1) & 1) == (l > 0); });
    });
  return count;
}

static bool check(bool ok, const char* what) {
  if (!ok) std::cerr << "FAILED: " << what << '\n';
  return ok;
}

int main() {
  bool ok = true;
  std::mt19937 rng(1);
  for (int t = 0; t < 5000 && ok; ++t) {
    const int n = 1 + rng() % 10;
    Clauses cls(rng() % 20);
    std::vector<char> used(n + 1, 0);
    for (auto& c : cls)
      for (int k = 1 + rng() % 4; k > 0; --k) {
        const int v = 1 + rng() % n;
        used[v] = 1;
        c.push_back(rng() % 2 ? v : -v);
      }
    const auto r = sweep_proof::find(n, cls);
    ok &= check(r.has_value(), "no order for a tiny CNF");
    if (!r) break;
    ok &= check(r->count_low == brute(n, cls), "wrong count");
    for (int v : r->order) ok &= check(used[v]-- == 1, "not each used variable once");
    ok &= check(std::none_of(used.begin(), used.end(), [](char u) { return u; }), "variable left out");
  }

  Clauses chain;
  for (int v = 1; v < 300; ++v) chain.push_back({-v, v + 1});
  const auto r = sweep_proof::find(300, chain);
  ok &= check(r && r->peak == 2 && r->count_low == 301, "chain");
  ok &= check(!sweep_proof::find(300, chain, {.peak = 1, .work = 1000}), "limit on the states");
  ok &= check(!sweep_proof::find(2, {{1}, {}}), "empty clause");

  std::ostringstream out;
  sweep_proof::write(out, {.order = {3, 1, 2}});
  ok &= check(out.str() == "y 3 1 2 0\n", "text");
  return ok ? 0 : 1;
}
