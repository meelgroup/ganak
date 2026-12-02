#include "src/frontier_tables.hpp"
#include "src/grouped_sweep.hpp"
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

using namespace GanakInt::frontier;

static void check(std::optional<Mask> result, Mask expected, const char* method,
                  unsigned trial, bool required = true) {
  if ((!result && required) || (result && *result != expected))
    throw std::runtime_error(std::string(method) + " mismatch on trial " + std::to_string(trial));
}

static Mask brute(unsigned n, const std::vector<Clause>& clauses) {
  Mask total = 0;
  for (Mask assignment = 0; assignment < bit(n); ++assignment) {
    bool valid = true;
    for (auto c : clauses) {
      if (!(assignment & c.pos) && !(~assignment & c.neg)) { valid = false; break; }
    }
    total += valid;
  }
  return total;
}

// Small integer weights, zeros included, so the weighted kernels stay exact in uint64_t
struct TestRing : IntRing {
  static constexpr bool weighted = true;
  std::array<V, 2*62> w{};
  V lit(unsigned v, bool value) const { return w[2*v + value]; }
};

static Mask brute_weighted(unsigned n, const std::vector<Clause>& clauses, const TestRing& ring) {
  Mask total = 0;
  for (Mask assignment = 0; assignment < bit(n); ++assignment) {
    bool valid = true;
    for (auto c : clauses) {
      if (!(assignment & c.pos) && !(~assignment & c.neg)) { valid = false; break; }
    }
    if (!valid) continue;
    Mask prod = 1;
    for (unsigned v = 0; v < n; ++v) prod *= ring.lit(v, assignment >> v & 1);
    total += prod;
  }
  return total;
}

static std::optional<Mask> grouped_count(unsigned n, const std::vector<Clause>& clauses, const TestRing& ring) {
  GanakInt::grouped::Factors groups;
  for (auto c : clauses) {
    std::vector<int> lits;
    for (unsigned v = 0; v < n; ++v) {
      if (c.pos & bit(v)) lits.push_back(int(v + 1));
      if (c.neg & bit(v)) lits.push_back(-int(v + 1));
    }
    if (lits.empty()) return 0;
    if (!groups.add(lits)) return {};
  }
  auto order = GanakInt::grouped::plan(groups.factors, n);
  if (!order) return {};
  return GanakInt::grouped::execute_ring(groups.factors, *order, n, ring);
}

int main() {
  std::mt19937_64 rng(20261118);
  for (unsigned trial = 0; trial < 2000; ++trial) {
    // Up to 256 clauses: the sparse sweep uses 64-, 128- and 256-bit clause masks
    unsigned n = 1 + rng()%(trial < 1000 ? 12 : 16), m = rng()%257;
    std::vector<Clause> clauses(m);
    for (auto& c : clauses) {
      unsigned arity = 1 + rng()%6;
      for (unsigned j = 0; j < arity; ++j)
        (rng()%2 ? c.pos : c.neg) |= bit(rng()%n);
    }
    Mask expected = brute(n, clauses);
    // Above 12 variables the word table and buckets may decline (work caps)
    check(word_count(n, clauses, 8192), expected, "word", trial, n <= 12);
    check(bucket_count(n, clauses, 8192), expected, "bucket", trial, n <= 12);
    check(bucket_count(n, clauses, 2), expected, "bounded bucket", trial, false);
    for (bool variable_bound : {false, true}) {
      uint64_t peak = 0;
      check(sweep(n, clauses, 1u << 20, peak, variable_bound), expected, "sparse", trial);
      check(sweep(n, clauses, 2, peak, variable_bound), expected, "bounded sparse", trial, false);
    }
    TestRing ring;
    for (unsigned v = 0; v < n; ++v)
      for (unsigned value = 0; value < 2; ++value) ring.w[2*v + value] = rng()%4;
    Mask weighted = brute_weighted(n, clauses, ring);
    check(word_count(n, clauses, 8192, ring), weighted, "weighted word", trial, n <= 12);
    check(bucket_count(n, clauses, 8192, ring), weighted, "weighted bucket", trial, n <= 12);
    check(grouped_count(n, clauses, ring), weighted, "weighted grouped", trial, false);
    for (bool variable_bound : {false, true}) {
      uint64_t peak = 0;
      check(sweep(n, clauses, 1u << 20, peak, variable_bound, ring), weighted, "weighted sparse", trial);
    }
  }

  // Nonconsecutive original variable numbers exercise message projection
  // when the elimination order is different from variable-number order.
  std::vector<Clause> path;
  for (unsigned i = 1; i < 62; ++i)
    path.push_back({bit((17*i)%62) | bit((17*(i-1))%62), 0});
  Mask prev = 1, curr = 2;
  for (unsigned i = 2; i <= 62; ++i) { Mask next = prev+curr; prev=curr; curr=next; }
  check(bucket_count(62, path, 8192), curr, "path", 0);
  check(bucket_count(62, {}, 8192), bit(62), "free", 0);
  check(bucket_count(62, {Clause{}}, 8192), 0, "empty clause", 0);
  check(word_count(16, {{bit(15), 0}, {0, bit(0)}}, 8192), bit(14), "word blocks", 0);
  if (bucket_count(30, {{bit(30)-1, 0}}, 8192))
    throw std::runtime_error("wide clique exceeded the table limit");
  uint64_t peak = 0;
  if (sweep(4, std::vector<Clause>(257, Clause{bit(0), 0}), 8192, peak))
    throw std::runtime_error("sweep accepted more than 256 clauses");
  std::cout << "Frontier count checks passed\n";
}
